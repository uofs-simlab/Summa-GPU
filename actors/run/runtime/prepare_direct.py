#!/usr/bin/env python3
"""Validate a contiguous GRU range and reference existing NetCDF inputs in place.

Reads only settings and forcing headers/ID/time vectors; no forcing/state values
are copied, no subsetting helper is run, and no simulation is started.
"""
from collections import Counter
from datetime import datetime,timedelta
import json
import os
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent/'multi_gru'))
from north_america_inputs import NetCDF,sha256_file
from time_window import window,assert_hourly


def select_rows(gids,hids,links,start,count):
    if start<1 or count<1 or start+count-1>len(gids):raise RuntimeError('GRU range outside the original attributes')
    if len(set(gids))!=len(gids) or len(set(hids))!=len(hids):raise RuntimeError('Duplicate original GRU/HRU IDs')
    selected=gids[start-1:start-1+count];wanted=set(selected)
    rows={g:[] for g in selected}
    for i,g in enumerate(links):
        if g in wanted:rows[g].append(i)
    if any(len(rows[g])!=1 for g in selected):
        raise RuntimeError('This output checker currently requires one HRU per selected GRU; no GRUs were silently skipped')
    hru_rows=[rows[g][0] for g in selected]
    if hru_rows!=list(range(hru_rows[0],hru_rows[0]+count)):
        raise RuntimeError('Selected HRUs are not contiguous in the attributes; cannot use the GPU simultaneous-read path safely')
    return [dict(local_gru=start+i,source_gru=start+i,gru_id=g,hru_id=hids[h]) for i,(g,h) in enumerate(zip(selected,hru_rows))],hru_rows[0]


def main():
    root=Path(os.environ['EXPERIMENT_ROOT']);settings=Path(os.environ['COMMON_SETTINGS_DIR']).resolve()
    if not settings.is_relative_to(root.resolve()):raise RuntimeError('Use an experiment-local settings folder; original settings will not be modified')
    forcing=Path(os.environ['FORCING_SOURCE_DIR']).resolve()
    start,count=int(os.environ.get('START_GRU','1')),int(os.environ.get('GRU_COUNT','5174'))
    first,last,steps=window(os.environ['START_TIME'],os.environ['END_TIME'])
    dataset=root/'data/direct';dataset.mkdir(parents=True,exist_ok=True)
    for name,source in [('settings',settings),('forcing',forcing)]:
        target=dataset/name
        if target.is_symlink():
            if target.resolve()!=source:raise RuntimeError('Existing direct input link differs: '+str(target))
        elif target.exists():raise RuntimeError('Unexpected existing path: '+str(target))
        else:target.symlink_to(source,target_is_directory=True)
    with NetCDF(settings/'attributes.nc') as nc:
        gids=nc.vector('gruId',True);hids=nc.vector('hruId',True);links=nc.vector('hru2gruId',True)
    mapping,hru_start=select_rows(gids,hids,links,start,count)
    selected_hids=[r['hru_id'] for r in mapping]
    names=[];intervals=[];expected=first
    month=datetime(first.year,first.month,1)
    if month!=first:raise RuntimeError('Prepare the full five-year period before launching shortened pilots')
    while month<=last:
        next_month=datetime(month.year+1,1,1) if month.month==12 else datetime(month.year,month.month+1,1)
        name=f'NorthAmerica_remapped_{month:%Y-%m}-01-00-00-00-chunked.nc';source=forcing/name
        before=source.stat()
        print('Checking original forcing header:',name,flush=True)
        with NetCDF(source) as nc:
            times=nc.vector('time');units=nc.text_attribute('time','units')
            try:calendar=nc.text_attribute('time','calendar')
            except RuntimeError as error:
                if 'Attribute not found' not in str(error):raise
                calendar='standard'
            actual_start,actual_end=assert_hourly(times,units,calendar)
            ids=nc.vector('hruId',True)
            if ids[hru_start:hru_start+count]!=selected_hids:
                raise RuntimeError('Original forcing HRU order differs from attributes for the requested range: '+name)
            if nc.vector('data_step',True)!=[3600]:raise RuntimeError('Expected hourly forcing data_step')
            for variable in ('airpres','LWRadAtm','SWRadAtm','pptrate','airtemp','spechum','windspd'):
                if nc.shape(variable)!=[len(times),len(ids)]:raise RuntimeError('Unexpected forcing dimensions: '+name+':'+variable)
        after=source.stat()
        if (before.st_size,before.st_mtime_ns)!=(after.st_size,after.st_mtime_ns):raise RuntimeError('Forcing changed during header check')
        if abs((actual_start-expected).total_seconds())>1e-3 or abs((actual_end-(next_month-timedelta(hours=1))).total_seconds())>1e-3:
            raise RuntimeError('Forcing coverage gap or incomplete month: '+name)
        intervals.append(dict(file=name,source=str(source),source_bytes=after.st_size,source_mtime_ns=after.st_mtime_ns,start=actual_start.isoformat(),end=actual_end.isoformat(),records=len(times)))
        names.append(name);expected=next_month;month=next_month
    if expected!=last+timedelta(hours=1) or sum(r['records'] for r in intervals)!=steps:raise RuntimeError('Forcing does not cover requested dates')
    # Only this small text list is written; source NetCDF files remain in place.
    (settings/'forcingFileList.txt').write_text('\n'.join(names)+'\n')
    filenames=['attributes.nc','trialParams.nc','coldState.nc','modelDecisions.txt','outputControl.txt','localParamInfo1.txt','basinParamInfo.txt','TBL_VEGPARM.TBL','TBL_SOILPARM.TBL','TBL_GENPARM.TBL','TBL_MPTABLE.TBL','forcingFileList.txt']
    files={name:dict(destination=str(settings/name),sha256=sha256_file(settings/name)) for name in filenames}
    manifest=dict(result='PASS',input_layout='direct',first_gru=start,grus=count,steps=steps,mapping=mapping,
                  source_grus=[r['source_gru'] for r in mapping],files=files,forcing_intervals=intervals,
                  simulation_start=first.isoformat(),simulation_end=last.isoformat(),
                  scope='Contiguous original GRU range; original NetCDF inputs referenced directly; no random selection or packing; no numerical acceptance')
    (dataset/'dataset.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(f'PASS: original GRUs {start}-{start+count-1}; {steps} hours. No NetCDF data copied and no model run.',flush=True)


if __name__=='__main__':main()
