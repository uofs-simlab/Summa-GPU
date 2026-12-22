#!/usr/bin/env python3
"""Fault-injection tests of CAF dispatch/process handling; no GPU physics is mocked as validation."""
import argparse
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import time


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('--job-kind', choices=('gru', 'group'), default='gru')
    args = parser.parse_args()
    executable = args.executable.resolve()
    with tempfile.TemporaryDirectory(prefix='summa-pool-scheduler-') as temporary:
        root = Path(temporary)
        fixture = root / 'fixture.py'
        fixture.write_text('''import json, os, sys, time
from pathlib import Path
case = Path(sys.argv[1])
config = json.loads((case / 'fixture.json').read_text())
(case / 'fixture_pid').write_text(str(os.getpid()))
time.sleep(config.get('sleep', 0.05))
raise SystemExit(config.get('exit', 0))
''')

        def run_case(name, configs, timeout=5, cancel=False):
            directory = root / name
            directory.mkdir()
            jobs = []
            for gru, config in enumerate(configs, 1):
                case = directory / str(gru)
                case.mkdir()
                (case / 'fixture.json').write_text(json.dumps(config))
                jobs.append(f'{gru}\t{case}\n')
            (directory / 'jobs.tsv').write_text(''.join(jobs))
            command = [str(executable), str(directory / 'jobs.tsv'), '2,3', sys.executable,
                       str(fixture), str(timeout), str(directory / 'events.jsonl')]
            with (directory / 'console.log').open('w') as log:
                process = subprocess.Popen(command, stdout=log, stderr=subprocess.STDOUT)
                if cancel:
                    deadline = time.monotonic() + 10
                    while not all((directory / str(g) / 'fixture_pid').exists() for g in (1, 2)):
                        if process.poll() is not None or time.monotonic() > deadline:
                            raise RuntimeError('Fixture did not start')
                        time.sleep(0.02)
                    process.send_signal(signal.SIGTERM)
                try:
                    status = process.wait(timeout=20)
                except subprocess.TimeoutExpired:
                    process.kill()
                    process.wait()
                    raise
            events = [json.loads(line) for line in (directory / 'events.jsonl').read_text().splitlines()]
            return status, events, directory

        status, events, directory = run_case('dynamic', [dict(sleep=0.1), dict(sleep=0.8), {}, {}])
        assigned = [e for e in events if e['event'] == 'assigned']
        finished = [e for e in events if e['event'] == 'finished']
        assert status == 0 and sorted(e[args.job_kind] for e in assigned) == [1, 2, 3, 4]
        assert sorted(e[args.job_kind] for e in finished) == [1, 2, 3, 4]
        assert len({e['worker_actor_id'] for e in assigned}) == 2
        assert assigned[0]['worker_actor_id'] == assigned[2]['worker_actor_id'] == assigned[3]['worker_actor_id']
        assert next(i for i, e in enumerate(events) if e['event'] == 'assigned' and e[args.job_kind] == 3) < next(
            i for i, e in enumerate(events) if e['event'] == 'finished' and e[args.job_kind] == 2)
        print('PASS: unique GRUs, persistent workers and immediate refill without a batch barrier')

        status, events, _ = run_case('failure', [{}, dict(exit=7), {}, {}])
        finished = {e[args.job_kind]: e['exit_status'] for e in events if e['event'] == 'finished'}
        assert status == 1 and len(finished) == 4 and finished[2] == 7
        print('PASS: failed child is reported; remaining unique GRUs still run')

        status, events, directory = run_case('timeout', [dict(sleep=120), {}, {}], timeout=1)
        finished = {e[args.job_kind]: e['exit_status'] for e in events if e['event'] == 'finished'}
        assert status == 1 and finished == {1: 124, 2: 0, 3: 0}
        timed_out_pid = int((directory / '1/fixture_pid').read_text())
        try:
            os.kill(timed_out_pid, 0)
        except ProcessLookupError:
            pass
        else:
            raise RuntimeError('Timed-out child remains alive')
        print('PASS: timeout terminates and reaps the isolated child')

        status, events, directory = run_case('cancel', [dict(sleep=120), dict(sleep=120), {}], cancel=True)
        assert status == 143 and len([e for e in events if e['event'] == 'assigned']) == 2
        for gru in (1, 2):
            try:
                os.kill(int((directory / str(gru) / 'fixture_pid').read_text()), 0)
            except ProcessLookupError:
                continue
            raise RuntimeError('Cancelled child remains alive')
        print('PASS: cancellation stops active children and leaves queued work unassigned')

        invalid = root / 'invalid'
        invalid.mkdir()
        fresh_case = invalid / 'case'
        fresh_case.mkdir()
        (invalid / 'jobs.tsv').write_text(f'1\t{fresh_case}\n')
        command = [str(executable), str(invalid / 'jobs.tsv'), '2,2', sys.executable,
                   str(fixture), '5', str(invalid / 'events.jsonl')]
        result = subprocess.run(command, capture_output=True, text=True, timeout=10)
        assert result.returncode != 0 and 'Duplicate GPU' in result.stderr
        print('PASS: duplicate GPUs are rejected before dispatch')
    print('PASS: CAF scheduler/process tests (separate from real GPU physics validation)')


if __name__ == '__main__':
    main()
