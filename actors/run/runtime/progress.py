from datetime import datetime, timedelta, timezone
import json
import os
from pathlib import Path
import re
import signal

class RunLog:
    def __init__(self, path):
        self.file = path.open('x', buffering=1)

    def write(self, message, stamp=None):
        stamp = stamp or datetime.now(timezone.utc)
        line = f'[{stamp.isoformat(timespec="milliseconds")}] {message}'
        self.file.write(line+'\n')
        print(line, flush=True)

    def close(self):
        self.file.close()


class Progress:
    def __init__(self, pool, plan, mapping, log):
        self.pool, self.plan, self.log = pool, plan, log
        self.mapping = {plan.get('first_gru',1)+i:row for i,row in enumerate(mapping)}
        self.jobs = {j['group_id']: j for j in plan['jobs']}
        self.assigned, self.finished, self.success, self.failed = {}, set(), set(), set()
        self.offsets, self.pending, self.steps = {}, {}, {}
        self.events_offset, self.events_pending = 0, ''
        self.seen_actors = set()

    def tail(self, path):
        if not path.exists():
            return []
        with path.open(errors='replace') as stream:
            stream.seek(self.offsets.get(path,0))
            text = self.pending.get(path,'')+stream.read()
            self.offsets[path] = stream.tell()
        lines = text.split('\n')
        self.pending[path] = lines.pop()
        return lines

    def model_log(self, group):
        job = self.jobs[group]
        case = Path(job['case'])
        identity = self.assigned.get(group,{})
        for line in self.tail(case/'run.log'):
            match = re.fullmatch(r'ACTOR (\d+) device=(\d+) (initialize|advance|finish) completed=(\d+)/(\d+)',line.strip())
            if match:
                actor,logical,phase,step,total = match.groups()
                step,total = int(step),int(total)
                prefix = f'Group={group} WorkerActor={identity.get("worker_actor_id","?")} GPU={identity.get("gpu","?")} ModelActor={actor}'
                if (group,actor) not in self.seen_actors:
                    manifest = json.loads((case/'case_manifest.json').read_text())
                    self.log.write(f'{prefix} ModelPID={manifest.get("model_pid","?")} CUDA logical device={logical}')
                    self.seen_actors.add((group,actor))
                if phase == 'initialize':
                    self.log.write(f'{prefix} Initialized; timesteps={total}')
                elif phase == 'advance' and step > self.steps.get(group,0):
                    manager = (case/'fileManager.txt').read_text()
                    start = re.search(r"(?m)^simStartTime\s+'([^']+)'",manager)
                    model_time = datetime.strptime(start.group(1),'%Y-%m-%d %H:%M')+timedelta(hours=step-1)
                    self.log.write(f'{prefix} Timestep={step}/{total} ModelTime={model_time:%Y-%m-%d %H:%M} UTC completed')
                    self.steps[group] = step
                elif phase == 'finish':
                    self.log.write(f'{prefix} Model finished; output closed')
            elif 'FATAL ERROR' in line or 'ACTOR ERROR' in line or 'FAILED:' in line:
                clean = ''.join(c if c.isprintable() else '?' for c in line)[:400]
                self.log.write(f'Group={group} MODEL ERROR: {clean}; full details: {case / "run.log"}')
            elif self.plan['backend']=='standalone' and re.fullmatch(r'\s*\d{4}\s+\d+\s+\d+\s+\d+\s+\d+\s*',line):
                parts=[int(x) for x in line.split()]
                stamp=datetime(*parts)
                self.log.write(f'Group={group} GPU={identity.get("gpu","?")} Standalone model timestamp={stamp:%Y-%m-%d %H:%M} (step beginning)')

    def event(self, event):
        group = event['group']
        job = self.jobs[group]
        stamp = datetime.fromtimestamp(event['unix_ms']/1000,timezone.utc)
        start,end = job['start_gru'],job['start_gru']+job['grus']-1
        if event['event'] == 'assigned':
            if group in self.assigned:
                raise RuntimeError('Duplicate group assignment in event log')
            self.assigned[group] = event
            self.log.write(f'ASSIGNED Group={group} WorkerActor={event["worker_actor_id"]} GPU={event["gpu"]} GRUIndices={start}-{end} Count={job["grus"]}',stamp)
        elif event['event'] == 'finished':
            if group not in self.assigned or group in self.finished:
                raise RuntimeError('Unexpected group completion in event log')
            self.model_log(group)
            self.finished.add(group)
            if event['exit_status'] == 0:
                for compact in range(start,end+1):
                    info = self.mapping[compact]
                    self.success.add(compact)
                    self.log.write(f'GRU Finished: {len(self.success)}/{self.plan["total_grus"]} -- GRUIndex={compact} -- SourceGRU={info["source_gru"]} -- GRU_ID={info["gru_id"]} -- Group={group} -- WorkerActor={event["worker_actor_id"]} -- GPU={event["gpu"]}',stamp)
                self.log.write(f'GROUP FINISHED Group={group} GRUs={job["grus"]} AssignmentDuration={event["wall_seconds"]:.6f} seconds Output={Path(job["case"]) / "output"}',stamp)
            else:
                self.failed.add(group)
                self.log.write(f'GROUP FAILED Group={group} GRUIndices={start}-{end} ExitStatus={event["exit_status"]} -- these GRUs are unverified; details: {job["case"]}/run.log',stamp)

    def poll(self):
        path = self.pool/'events.jsonl'
        if path.exists():
            with path.open() as stream:
                stream.seek(self.events_offset)
                text = self.events_pending+stream.read()
                self.events_offset = stream.tell()
            lines = text.split('\n')
            self.events_pending = lines.pop()
            for line in lines:
                if line:
                    self.event(json.loads(line))
        for group in self.assigned.keys()-self.finished:
            self.model_log(group)


def stop_own_jobs(pool, plan):
    """Stop only model/runner PIDs whose live command still names this case."""
    for job in plan['jobs']:
        case = Path(job['case'])
        path = case/'case_manifest.json'
        if not path.exists():
            continue
        manifest = json.loads(path.read_text())
        for key in ('model_pid','job_runner_pid'):
            pid = manifest.get(key)
            if not pid:
                continue
            proc = Path(f'/proc/{pid}')
            try:
                if proc.stat().st_uid != os.getuid():
                    continue
                command = (proc/'cmdline').read_bytes().replace(b'\0',b' ').decode(errors='replace')
                if str(case) in command:
                    os.kill(pid,signal.SIGTERM)
            except (FileNotFoundError,ProcessLookupError):
                pass
