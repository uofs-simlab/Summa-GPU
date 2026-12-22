#!/usr/bin/env python3
"""Prepare/run either model against one immutable five-year input selection."""
import argparse
import csv
from datetime import datetime, timedelta, timezone
import json
import os
from pathlib import Path
import signal
import socket
import subprocess
import sys
import time

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'multi_gru'))
from north_america_inputs import sha256_file
from progress import RunLog, Progress, stop_own_jobs
from time_window import window, parse_time


def save(path,value):path.write_text(json.dumps(value,indent=2)+'\n')


def write_timing(run,summary,plan):
    """Keep overall timing and every planned group, including failed jobs."""
    row={key:summary[key] for key in ('mode','kind','grus','steps','simulation_start','simulation_end','verified_grus','unverified_grus','model_pool_wall_seconds','exit_status')}
    row['n_gpus']=len(plan['devices'])
    row['first_gru']=summary.get('first_gru',plan.get('first_gru',1))
    row['last_gru']=summary.get('last_gru',row['first_gru']+summary['grus']-1)
    with (run/'timing.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(row));writer.writeheader();writer.writerow(row)
    fields=['group_id','start_gru','grus','worker_actor_id','gpu_device','result','wall_seconds','exit_status','user_cpu_seconds','system_cpu_seconds','max_rss_native_units']
    with (run/'group_timing.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=fields);writer.writeheader()
        for job in plan['jobs']:
            path=Path(job['case'])/'job_result.json'
            value=json.loads(path.read_text()) if path.exists() else {'result':'UNVERIFIED'}
            value.update(group_id=job['group_id'],start_gru=job['start_gru'],grus=job['grus'])
            writer.writerow({key:value.get(key,'') for key in fields})


def git_record(path,strict=False):
    if not path:
        if strict:raise RuntimeError('Set BASE_SOURCE_DIR to the untouched repository checkout')
        return None
    path=Path(path)
    commit=subprocess.check_output(['git','-C',str(path),'rev-parse','HEAD'],text=True).strip()
    diff=subprocess.check_output(['git','-C',str(path),'diff','--binary','HEAD','--'])
    if strict:
        if commit!=os.environ['BASE_REF']:raise RuntimeError('Baseline checkout does not match BASE_REF')
        if diff:raise RuntimeError('Baseline has tracked source changes; no baseline run started')
    return dict(directory=str(path.resolve()),commit=commit,tracked_clean=not bool(diff),
                diff=diff.decode(errors='replace'))


def preflight(mode):
    root=Path(os.environ['EXPERIMENT_ROOT'])
    root.mkdir(parents=True,exist_ok=True);(root/'preflight').mkdir(exist_ok=True)
    first,last,steps=window(os.environ['START_TIME'],os.environ['END_TIME'])
    if (first,last)!=(datetime(2015,1,1),datetime(2019,12,31,23)):
        raise RuntimeError('Expected the requested 2015-2019 experiment period')
    value=os.environ.get('ACTOR_EXECUTABLE' if mode=='actor' else 'BASE_EXECUTABLE','')
    if not value:raise RuntimeError('Set '+('ACTOR_EXECUTABLE' if mode=='actor' else 'BASE_EXECUTABLE')+' in experiment.env')
    executable=Path(value).resolve()
    if not os.access(executable,os.X_OK):raise RuntimeError('Model executable is missing/not executable: '+str(executable))
    for name in ('POOL_EXECUTABLE','SUBSET_EXECUTABLE'):
        if not os.access(os.environ.get(name,''),os.X_OK):raise RuntimeError('Missing helper; run 01_build_tools.sh: '+name)
    source=git_record(os.environ.get('ACTOR_SOURCE_DIR','') if mode=='actor' else os.environ.get('BASE_SOURCE_DIR',''),mode=='base')
    if mode=='base' and os.environ.get('LD_PRELOAD'):raise RuntimeError('Baseline must run without LD_PRELOAD interposers')
    links=subprocess.check_output(['ldd',str(executable)],text=True)
    if 'not found' in links:raise RuntimeError('Model has unresolved dynamic libraries:\n'+links)
    if mode=='base' and 'libcaf' in links:raise RuntimeError('Baseline unexpectedly links the actor framework')
    direct=os.environ.get('INPUT_LAYOUT')=='direct'
    dataset=root/('data/direct' if direct else 'data/packed_1pct');manifest=dataset/'dataset.json'
    if not manifest.exists():raise RuntimeError('Prepare the common five-year inputs with 02_prepare_inputs.sh first')
    data=json.loads(manifest.read_text())
    expected_grus=int(os.environ.get('GRU_COUNT','5174')) if direct else 5174
    if (data.get('result')!='PASS' or data.get('grus')!=expected_grus or data.get('steps')!=steps
        or (direct and data.get('first_gru')!=int(os.environ.get('START_GRU','1')))
        or parse_time(data['simulation_start'])!=first or parse_time(data['simulation_end'])!=last):
        raise RuntimeError('Input manifest does not cover the same saved 1% selection and five years')
    for item in data['files'].values():
        if sha256_file(Path(item['destination']))!=item['sha256']:raise RuntimeError('Audited input changed: '+item['destination'])
    for item in data.get('forcing_intervals',[]):
        if 'source' in item:
            stat=Path(item['source']).stat()
            if (stat.st_size,stat.st_mtime_ns)!=(item['source_bytes'],item['source_mtime_ns']):
                raise RuntimeError('Original forcing changed since direct-input validation: '+item['source'])
    inventory=subprocess.check_output(['nvidia-smi','--query-gpu=index,uuid,name','--format=csv,noheader'],text=True)
    stat=os.statvfs(root)
    report=dict(result='PREFLIGHT_ONLY_MODEL_NOT_RUN',mode=mode,hostname=socket.gethostname(),
                recorded_utc=datetime.now(timezone.utc).isoformat(),source=source,
                executable=str(executable),executable_sha256=sha256_file(executable),dependencies=links,
                simulation_start=first.isoformat(),simulation_end=last.isoformat(),steps=steps,
                dataset=str(dataset),dataset_manifest_sha256=sha256_file(manifest),gpu_inventory=inventory,
                inherited_cuda_visible_devices=os.environ.get('CUDA_VISIBLE_DEVICES'),
                free_bytes=stat.f_bavail*stat.f_frsize,
                LD_PRELOAD=os.environ.get('LD_PRELOAD'),
                note='User-supplied compiled executable; source checkout/hash are recorded, not a rebuild attestation. Different source versions/fixes confound an actor-overhead-only claim.')
    if os.environ.get('LD_PRELOAD'):
        report['preload_sha256']=sha256_file(Path(os.environ['LD_PRELOAD']))
    save(root/'preflight'/f'{mode}.json',report)
    return report,data


def create_case(case,job,data,executable,backend,first,last,steps,dataset):
    case.mkdir(parents=True,exist_ok=False);(case/'output').mkdir()
    (case/'settings').symlink_to(dataset/'settings',target_is_directory=True)
    items=dict(controlVersion='SUMMA_FILE_MANAGER_V3.0.0',simStartTime=first.strftime('%Y-%m-%d %H:%M'),
        simEndTime=last.strftime('%Y-%m-%d %H:%M'),tmZoneInfo='utcTime',settingsPath=str(case/'settings')+'/',
        forcingPath=str(dataset/'forcing')+'/',outputPath=str(case/'output')+'/',decisionsFile='modelDecisions.txt',
        outputControlFile='outputControl.txt',globalHruParamFile='localParamInfo1.txt',globalGruParamFile='basinParamInfo.txt',
        attributeFile='attributes.nc',trialParamFile='trialParams.nc',forcingListFile='forcingFileList.txt',
        initConditionFile='coldState.nc',outFilePrefix='north_america_1pct',vegTableFile='TBL_VEGPARM.TBL',
        soilTableFile='TBL_SOILPARM.TBL',generalTableFile='TBL_GENPARM.TBL',noahmpTableFile='TBL_MPTABLE.TBL')
    (case/'fileManager.txt').write_text(''.join(f"{k:<22} '{v}'\n" for k,v in items.items()))
    manifest=dict(group_id=job['group_id'],start_gru=job['start_gru'],grus=job['grus'],steps=steps,
        backend=backend,executable=executable,executable_sha256=sha256_file(Path(executable)),
        command=[executable,'--master',str(case/'fileManager.txt'),'--gru',str(job['start_gru']),str(job['grus']),'--progress','hour'],
        simulation_start=first.isoformat(),simulation_end=last.isoformat(),
        decisions_sha256=sha256_file(case/'settings/modelDecisions.txt'),memcheck=False)
    save(case/'case_manifest.json',manifest)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=('preflight','run'))
    p.add_argument('--mode',required=True,choices=('actor','base'))
    p.add_argument('--limit','--grus',dest='limit',type=int,help='Number of GRUs from the prepared range')
    p.add_argument('--start-gru',type=int,help='Start index within the prepared range')
    p.add_argument('--smoke-hours',type=int,help='Short pilot, explicitly marked as NOT a five-year run')
    p.add_argument('--smoke-start',help='Optional pilot start, e.g. 2015-12-31T00:00:00 for a year boundary')
    p.add_argument('--gpus',help='Physical GPU IDs; must belong to your allocation')
    args=p.parse_args()
    report,data=preflight(args.mode)
    if args.action=='preflight':print(json.dumps(report,indent=2));return 0
    root=Path(os.environ['EXPERIMENT_ROOT']);dataset=Path(report['dataset'])
    first,last,steps=window(os.environ['START_TIME'],os.environ['END_TIME'])
    if args.smoke_start and not args.smoke_hours:p.error('--smoke-start requires --smoke-hours')
    if args.smoke_hours is not None:
        if args.smoke_hours<1:p.error('Smoke hours must be positive')
        start=parse_time(args.smoke_start) if args.smoke_start else first
        end=start+timedelta(hours=args.smoke_hours-1)
        if start<first or end>last:p.error('Pilot is outside prepared forcing coverage')
        first,last,steps=window(start.isoformat(),end.isoformat())
    prepared_first=data.get('first_gru',1)
    first_gru=args.start_gru if args.start_gru is not None else prepared_first
    selection_offset=first_gru-prepared_first
    count=args.limit if args.limit is not None else data['grus']-selection_offset
    group_size=int(os.environ['GROUP_SIZE']);timeout=int(os.environ['GROUP_TIMEOUT_SECONDS'])
    devices=[int(x) for x in (args.gpus or os.environ['GPU_IDS']).split(',')]
    if selection_offset<0 or not 1<=count or selection_offset+count>data['grus'] or group_size<1 or timeout<1 or len(devices)!=len(set(devices)) or not devices:
        p.error('Invalid GRU, group, GPU or timeout configuration')
    if len(devices)>(count+group_size-1)//group_size:p.error('Use no more GPUs than groups; choose --gpus 0 for a small pilot')
    inventory={int(row.split(',')[0]):row.split(',')[1].strip() for row in report['gpu_inventory'].splitlines()}
    if not set(devices)<=set(inventory):raise RuntimeError('A requested physical GPU is unavailable')
    inherited=os.environ.get('CUDA_VISIBLE_DEVICES')
    if inherited is not None:
        allowed=set(x.strip() for x in inherited.split(','))
        if any(str(i) not in allowed and inventory[i] not in allowed for i in devices):
            raise RuntimeError('Requested GPUs are outside inherited CUDA_VISIBLE_DEVICES; respect the allocation')
    tag='smoke' if args.smoke_hours is not None else ('subset' if count!=data['grus'] or selection_offset else 'five_year')
    (root/'output').mkdir(exist_ok=True);(root/'runs').mkdir(exist_ok=True)
    run=root/'output'/f'startgru-{first_gru}_endgru-{first_gru+count-1}_{args.mode}_{tag}_{datetime.now():%Y%m%dT%H%M%S}_{os.getpid()}'
    run.mkdir(parents=True,exist_ok=False);pool=run/'detailed';pool.mkdir()
    backend='actor' if args.mode=='actor' else 'standalone';jobs=[]
    selected_mapping=data['mapping'][selection_offset:selection_offset+count]
    for group,offset in enumerate(range(0,count,group_size),1):
        start=first_gru+offset;n=min(group_size,count-offset);case=pool/'groups'/f'group_{group:06d}'
        job=dict(group_id=group,start_gru=start,grus=n,case=str(case),source_grus=[r['source_gru'] for r in selected_mapping[offset:offset+n]])
        create_case(case,job,data,report['executable'],backend,first,last,steps,dataset);jobs.append(job)
    plan=dict(backend=backend,total_grus=count,first_gru=first_gru,steps=steps,group_size=group_size,jobs=jobs,devices=devices,
        timeout_seconds=timeout,dataset=str(dataset),dataset_manifest_sha256=report['dataset_manifest_sha256'],
        memcheck=False,simulation_start=first.isoformat(),simulation_end=last.isoformat())
    save(pool/'plan.json',plan);save(run/'provenance.json',report)
    (pool/'jobs.tsv').write_text(''.join(f"{j['group_id']}\t{j['case']}\n" for j in jobs))
    (root/'runs'/f'latest_{args.mode}.txt').write_text(str(run)+'\n')
    (root/'output'/f'latest_{args.mode}.txt').write_text(str(run)+'\n')
    (run/'gru_mapping.csv').write_text('input_gru_index,source_gru,gru_id,hru_id\n'+''.join(f"{i},{x['source_gru']},{x['gru_id']},{x['hru_id']}\n" for i,x in enumerate(selected_mapping,first_gru)))
    log=RunLog(run/f'summa_{args.mode}.log');progress=Progress(pool,plan,selected_mapping,log)
    began=time.monotonic();status=1;cancelled=[];process=None
    def cancel(sig,frame):cancelled.append(sig)
    signal.signal(signal.SIGINT,cancel);signal.signal(signal.SIGTERM,cancel)
    try:
        log.write(f'RUN mode={args.mode} kind={tag} GRUs={count} Steps={steps} GPUs={devices}')
        log.write(f'Period={first.isoformat()} through {last.isoformat()} inclusive; output={run}')
        log.write('Baseline source stays untouched. Source versions/fixes differ; timings do not isolate actor overhead.')
        with (run/'launcher.log').open('x') as raw:
            process=subprocess.Popen([sys.executable,str(HERE/'grouped_gru/launch_groups.py'),str(pool)],stdout=raw,stderr=subprocess.STDOUT)
            while process.poll() is None:
                progress.poll()
                if cancelled:
                    stop_own_jobs(pool,plan);process.terminate()
                    try:process.wait(timeout=10)
                    except subprocess.TimeoutExpired:process.kill();process.wait()
                    break
                time.sleep(0.25)
            progress.poll();status=130 if cancelled else process.returncode
        if not (pool/'summary.json').exists() or json.loads((pool/'summary.json').read_text()).get('result')!='PASS':status=status or 1
        if len(progress.success)!=count:status=status or 1
    except Exception as error:
        log.write('ERROR: '+str(error));status=1
        if process is not None and process.poll() is None:
            stop_own_jobs(pool,plan);process.terminate()
            try:process.wait(timeout=10)
            except subprocess.TimeoutExpired:process.kill();process.wait()
    finally:
        elapsed=time.monotonic()-began
        pool_report=json.loads((pool/'summary.json').read_text()) if (pool/'summary.json').exists() else {}
        outcome='PASS' if status==0 else ('BLOCKED' if pool_report.get('result')=='BLOCKED' else 'FAIL')
        summary=dict(result=outcome,mode=args.mode,kind=tag,grus=count,steps=steps,
            first_gru=first_gru,last_gru=first_gru+count-1,
            simulation_start=first.isoformat(),simulation_end=last.isoformat(),verified_grus=len(progress.success),
            unverified_grus=count-len(progress.success),failed_groups=sorted(progress.failed),
            model_pool_wall_seconds=elapsed,exit_status=status,
            scope='Execution/ID/time/output completeness only; numerical comparison is separate')
        if pool_report.get('reason'):
            summary['reason']=pool_report['reason']
            log.write(f'{outcome}: '+pool_report['reason'])
        save(run/'run_summary.json',summary)
        write_timing(run,summary,plan)
        log.write('________________SUMMA INFO________________')
        log.write(f'Run status={summary["result"]}; GRUs Finished={len(progress.success)}/{count}; Failed Groups={len(progress.failed)}')
        log.write(f'Total Duration = {elapsed:.6f} Seconds = {elapsed/60:.6f} Minutes = {elapsed/3600:.6f} Hours')
        log.write('FinishTime='+datetime.now(timezone.utc).isoformat());log.close()
    return status if status>=0 else 128-status


if __name__=='__main__':raise SystemExit(main())
