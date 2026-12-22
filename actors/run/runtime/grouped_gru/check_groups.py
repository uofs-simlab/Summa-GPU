import json
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'multi_gru'))
from north_america_inputs import sha256_file, NetCDF


def check_groups(pool):
    plan=json.loads((pool/'plan.json').read_text())
    dataset=json.loads((Path(plan['dataset'])/'dataset.json').read_text())
    events=[json.loads(line) for line in (pool/'events.jsonl').read_text().splitlines()]
    jobs={j['group_id']:j for j in plan['jobs']}
    seen,finished,active=set(),set(),{}
    active_gpus=set()
    rows=[]
    for event in events:
        group,worker,device=event['group'],event['worker_actor_id'],event['gpu']
        if group not in jobs or event['case']!=jobs[group]['case'] or device not in plan['devices']:
            raise RuntimeError('Unexpected group, case or GPU assignment')
        if event['event']=='assigned':
            if group in seen or worker in active or device in active_gpus:
                raise RuntimeError('Duplicate/overlapping group assignment')
            seen.add(group);active[worker]=group;active_gpus.add(device)
        elif event['event']=='finished':
            if active.get(worker)!=group or group in finished:
                raise RuntimeError('Unexpected group completion')
            del active[worker];active_gpus.remove(device);finished.add(group)
            if event['exit_status']!=0: raise RuntimeError(f'Group {group} failed; see {event["case"]}')
            case=Path(event['case'])
            result=json.loads((case/'job_result.json').read_text())
            checked=json.loads((case/'output_check.json').read_text())
            job=jobs[group]
            if (result['result']!='PASS' or result['group_id']!=group or result['grus']!=job['grus']
                    or result['gru']!=job['start_gru'] or result['worker_actor_id']!=worker
                    or result['gpu_device']!=device or checked['result']!='PASS'
                    or checked['gru_count_checked']!=job['grus'] or checked['steps']!=plan['steps']):
                raise RuntimeError('Group identity or output coverage differs')
            if sha256_file(checked['output'])!=checked['output_sha256']:
                raise RuntimeError('Group output changed after checking')
            offset=job['start_gru']-dataset.get('first_gru',1)
            expected=dataset['mapping'][offset:offset+job['grus']]
            if job['source_grus']!=[row['source_gru'] for row in expected]:
                raise RuntimeError('Group does not cover the expected original GRU indices')
            with NetCDF(checked['output']) as output:
                if (output.vector('hruId',integer=True)!=[row['hru_id'] for row in expected]
                        or output.vector('gruId',integer=True)!=[row['gru_id'] for row in expected]):
                    raise RuntimeError('Saved GRU/HRU identifiers differ from the selected inputs')
            rows.append(dict(group_id=group,grus=job['grus'],gpu=device,worker_actor_id=worker,
                             case=str(case),wall_seconds=result['wall_seconds']))
        else: raise RuntimeError('Unknown group event')
    if active or finished!=set(jobs) or (pool/'pool_exit_status.txt').read_text().strip()!='0':
        raise RuntimeError('Some groups did not complete')
    covered=[index for job in plan['jobs'] for index in range(job['start_gru'],job['start_gru']+job['grus'])]
    if covered!=list(range(plan.get('first_gru',1),plan.get('first_gru',1)+plan['total_grus'])):
        raise RuntimeError('Grouped GRU ranges overlap or omit selected GRUs')
    return dict(result='PASS',backend=plan['backend'],total_grus=plan['total_grus'],steps=plan['steps'],
                group_size=plan['group_size'],groups=len(jobs),worker_actors=len({r['worker_actor_id'] for r in rows}),
                devices=plan['devices'],memcheck=plan['memcheck'],assignments=rows,
                scope='Grouped GPU execution/output completeness; no CPU accuracy or speedup acceptance')
