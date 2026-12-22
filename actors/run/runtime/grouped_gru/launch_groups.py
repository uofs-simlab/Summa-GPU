#!/usr/bin/env python3
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time
from check_groups import check_groups
from gpu_lease import acquire_gpus

pool=Path(sys.argv[1]).resolve()
plan=json.loads((pool/'plan.json').read_text())
try:
    leases=acquire_gpus(plan['devices'])
except Exception as error:
    report=dict(result='BLOCKED',reason=str(error),pool=str(pool),model_started=False)
    (pool/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
    print('RUN BLOCKED:',str(error),flush=True)
    raise SystemExit(2)
binary=Path(os.environ['POOL_EXECUTABLE'])
command=[str(binary),str(pool/'jobs.tsv'),','.join(map(str,plan['devices'])),sys.executable,
         str(Path(__file__).resolve().with_name('run_group_job.py')),str(plan['timeout_seconds']),str(pool/'events.jsonl')]
start=time.monotonic()
with (pool/'pool.log').open('x') as log:
    process=subprocess.Popen(command,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,bufsize=1,start_new_session=True)
    def cancel(signum,frame): process.send_signal(signum)
    signal.signal(signal.SIGINT,cancel);signal.signal(signal.SIGTERM,cancel)
    for line in process.stdout:
        print(line,end='',flush=True);log.write(line);log.flush()
    status=process.wait()
(pool/'pool_exit_status.txt').write_text(str(status)+'\n')
(pool/'timing.json').write_text(json.dumps(dict(wall_seconds=time.monotonic()-start,exit_status=status),indent=2)+'\n')
try: report=check_groups(pool)
except Exception as error: report=dict(result='FAIL',reason=str(error),pool=str(pool))
(pool/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2));print('Pool:',pool,flush=True)
for lease in leases:lease.close()
raise SystemExit(status if status>0 else (0 if report['result']=='PASS' else 1))
