"""Hold per-user GPU leases and refuse to start over existing compute jobs."""
import fcntl
import json
import os
from pathlib import Path
import subprocess


def acquire_gpus(devices):
    directory=Path(os.environ['EXPERIMENT_ROOT'])/'gpu_worker_locks'
    directory.mkdir(exist_ok=True)
    handles=[]
    try:
        for device in sorted(devices):
            handle=(directory/f'gpu_{device}.lock').open('a+')
            try:
                fcntl.flock(handle,fcntl.LOCK_EX|fcntl.LOCK_NB)
            except BlockingIOError:
                handle.close()
                raise RuntimeError(f'GPU {device} is already reserved by another grouped run')
            handles.append(handle)
        inventory=subprocess.check_output(['nvidia-smi','--query-gpu=index,uuid','--format=csv,noheader'],text=True)
        uuids={row.split(',')[1].strip():int(row.split(',')[0]) for row in inventory.splitlines() if row.strip()}
        processes=subprocess.check_output(['nvidia-smi','--query-compute-apps=gpu_uuid,pid','--format=csv,noheader'],text=True)
        busy=[]
        for row in processes.splitlines():
            if not row.strip():continue
            uuid,pid=map(str.strip,row.split(','))
            if uuids.get(uuid) in devices:busy.append(dict(gpu=uuids[uuid],pid=pid))
        if busy:
            raise RuntimeError(f'Requested GPUs already have compute jobs: {busy}. Use free GPUs or stop those runs explicitly.')
        for device,handle in zip(sorted(devices),handles):
            handle.seek(0);handle.truncate()
            handle.write(json.dumps(dict(owner_pid=os.getpid(),gpu=device))+'\n');handle.flush()
        return handles  # Keep these open until the coordinator and its children exit.
    except Exception:
        for handle in handles:handle.close()
        raise
