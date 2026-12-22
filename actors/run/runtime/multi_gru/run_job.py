#!/usr/bin/env python3
"""Run one assignment; this fresh process never hosts a second SUMMA model."""
from datetime import datetime, timezone
import argparse
import hashlib
import json
import os
from pathlib import Path
import resource
import re
import subprocess
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from check_gru_output import main as check_output


def run(case, device, worker, backend='actor', allow_groups=False):
    start = time.monotonic()
    manifest_path = case / 'case_manifest.json'
    manifest = json.loads(manifest_path.read_text())
    if (manifest.get('grus', 0) < 1 or (not allow_groups and manifest['grus'] != 1)
            or manifest.get('backend') != backend):
        raise RuntimeError('Expected an isolated one-GRU case for this backend')
    if (case / 'run.log').exists() or (case / 'job_result.json').exists():
        raise RuntimeError('Case has already started; refusing to overwrite output')
    executable = Path(manifest['executable'])
    if hashlib.sha256(executable.read_bytes()).hexdigest() != manifest['executable_sha256']:
        raise RuntimeError('Executable changed after planning')
    command = manifest['command']
    gru, steps, n_grus = manifest['start_gru'], manifest['steps'], manifest['grus']
    expected = [str(executable), '--master', str(case / 'fileManager.txt'),
                '--gru', str(gru), str(n_grus), '--progress', 'hour']
    if command != expected:
        raise RuntimeError('Unexpected model command')
    if manifest.get('memcheck'):
        prefix = [manifest['sanitizer'], '--tool', 'memcheck', '--target-processes', 'all',
                   '--show-backtrace', 'yes', '--force-blocking-launches',
                   '--error-exitcode', '86', '--log-file', str(case / 'memcheck.log')]
        if manifest.get('memcheck_kernel'):
            prefix += ['--kernel-name', manifest['memcheck_kernel']]
        command = prefix + command
    manifest.update(gpu_device=device, worker_actor_id=worker,
                    job_runner_pid=os.getpid(), started_utc=datetime.now(timezone.utc).isoformat())
    manifest['diagnostic_environment'] = {
        name: os.environ[name] for name in
        ('CUDA_LAUNCH_BLOCKING', 'LD_PRELOAD', 'NVCOMPILER_ACC_SYNCHRONOUS',
         'SUMMA_REDUCTION_GRID', 'CUBLAS_WORKSPACE_CONFIG', 'SUMMA_DUMP_INITIAL_STATES',
         'SUMMA_NORM_TRACE_LIMIT', 'SUMMA_DIAG_NGRUS')
        if name in os.environ
    }
    manifest_path.write_text(json.dumps(manifest, indent=2) + '\n')
    status, reason = 1, None
    child = None
    try:
        with (case / 'run.log').open('x') as log:
            child = subprocess.Popen(command, cwd=case, stdout=log, stderr=subprocess.STDOUT,
                                     stdin=subprocess.DEVNULL,
                                     env=dict(os.environ, CUDA_VISIBLE_DEVICES=str(device), OMP_NUM_THREADS='1'))
            manifest['model_pid'] = child.pid
            manifest_path.write_text(json.dumps(manifest, indent=2) + '\n')
            status = child.wait()
        (case / 'exit_status.txt').write_text(str(status) + '\n')
        if status != 0:
            raise RuntimeError(f'Model exited with {status}; see run.log')
        if manifest.get('memcheck') and 'ERROR SUMMARY: 0 errors' not in (case / 'memcheck.log').read_text():
            raise RuntimeError('GPU memory checker did not report zero errors')
        if allow_groups and backend == 'actor':
            counts = re.findall(r'GPU_GROUP local_grus=\s*(\d+)', (case / 'run.log').read_text())
            if counts != [str(n_grus)]:
                raise RuntimeError('GPU model did not initialize the requested group size')
        outputs = list((case / 'output').glob('*timestep.nc'))
        extent = re.search(r'_G(\d+)-(\d+)_timestep\.nc$', outputs[0].name) if len(outputs) == 1 else None
        if extent is None or tuple(map(int, extent.groups())) != (gru, gru+n_grus-1):
            raise RuntimeError(f'Output file does not identify requested GRU {gru}: {outputs}')
        original_argv = sys.argv
        try:
            sys.argv = ['check_gru_output.py', str(case), '--steps', str(steps), '--backend', backend,
                        '--grus', str(n_grus)]
            check_output()
        finally:
            sys.argv = original_argv
        status = 0
    except Exception as error:
        status = status if status != 0 else 1
        reason = str(error)
        print('JOB ERROR:', reason, file=sys.stderr, flush=True)
    finally:
        if child is not None and child.poll() is None:
            child.kill()
            child.wait()
        usage = resource.getrusage(resource.RUSAGE_CHILDREN)
        result = dict(result='PASS' if status == 0 else 'FAIL', gru=gru, grus=n_grus,
                      group_id=manifest.get('group_id'), steps=steps,
                      backend=backend, worker_actor_id=worker, gpu_device=device,
                      job_runner_pid=os.getpid(), model_pid=child.pid if child else None,
                      wall_seconds=time.monotonic() - start, exit_status=status, reason=reason,
                      user_cpu_seconds=usage.ru_utime, system_cpu_seconds=usage.ru_stime,
                      max_rss_native_units=usage.ru_maxrss,
                      memcheck_kernel=manifest.get('memcheck_kernel'),
                      finished_utc=datetime.now(timezone.utc).isoformat())
        (case / 'job_result.json').write_text(json.dumps(result, indent=2) + '\n')
        print(json.dumps(result), flush=True)
    return status if status >= 0 else 128 - status


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', type=Path)
    parser.add_argument('device', type=int)
    parser.add_argument('worker', type=int)
    parser.add_argument('--backend', choices=('actor', 'standalone'), default='actor')
    args = parser.parse_args()
    raise SystemExit(run(args.case, args.device, args.worker, args.backend))
