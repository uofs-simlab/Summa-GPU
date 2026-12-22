#!/usr/bin/env python3
"""Pack the SAME saved 1% IDs from all 60 monthly forcing files, with readback audits."""
import csv
from collections import Counter
from datetime import datetime, timedelta, timezone
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent/'multi_gru'))
from north_america_inputs import NetCDF, sha256_file
from time_window import window, assert_hourly


def save(path,value):
    path.write_text(json.dumps(value,indent=2)+'\n')


def main():
    root=Path(os.environ['EXPERIMENT_ROOT'])
    bundle=Path(os.environ['EXPERIMENT_BUNDLE'])
    settings=Path(os.environ.get('COMMON_SETTINGS_DIR',''))
    if not os.environ.get('COMMON_SETTINGS_DIR'):raise RuntimeError('Set COMMON_SETTINGS_DIR in experiment.env')
    forcing=Path(os.environ['FORCING_SOURCE_DIR'])
    tool=Path(os.environ['SUBSET_EXECUTABLE'])
    if not os.access(tool,os.X_OK):raise RuntimeError('Build the row-copy tool with 01_build_tools.sh first')
    first,last,steps=window(os.environ['START_TIME'],os.environ['END_TIME'])
    if first!=datetime(2015,1,1) or last!=datetime(2019,12,31,23):
        raise RuntimeError('This experiment is pinned to the requested complete calendar years 2015-2019')
    selected=list(csv.DictReader((bundle/'selection/selection.csv').open()))
    gids=[int(x['gru_id']) for x in selected];hids=[int(x['hru_id']) for x in selected]
    if len(selected)!=5174 or len(set(gids))!=len(gids) or len(set(hids))!=len(hids):
        raise RuntimeError('Expected the saved 5,174 unique GRU/HRU IDs')
    destination=root/'data/packed_1pct'
    for sub in ('settings','forcing','audits','rows'):(destination/sub).mkdir(parents=True,exist_ok=True)
    source_attributes=settings/'attributes.nc'
    with NetCDF(source_attributes) as nc:
        all_gids=nc.vector('gruId',True);all_hids=nc.vector('hruId',True)
        links=nc.vector('hru2gruId',True);veg=nc.vector('vegTypeIndex',True);down=nc.vector('downHRUindex',True)
    if len(set(all_gids))!=len(all_gids) or len(set(all_hids))!=len(all_hids):raise RuntimeError('Duplicate source IDs')
    gru_lookup={v:i for i,v in enumerate(all_gids)};hru_lookup={v:i for i,v in enumerate(all_hids)}
    hru_counts=Counter(links)
    if any(g not in gru_lookup for g in gids) or any(h not in hru_lookup for h in hids):
        raise RuntimeError('The settings do not contain the saved GRU/HRU selection')
    gr=[gru_lookup[g] for g in gids];hr=[hru_lookup[h] for h in hids]
    for g,h in zip(gids,hr):
        if links[h]!=g or veg[h]==17 or down[h]!=0 or hru_counts[g]!=1:
            raise RuntimeError(f'Expected an independent, single-HRU land GRU: {g}')
    mapping=[dict(local_gru=i,source_gru=grow+1,gru_id=g,hru_id=h) for i,(grow,g,h) in enumerate(zip(gr,gids,hids),1)]
    gru_rows=destination/'rows/grus.txt';gru_rows.write_text(''.join(f'{i}\n' for i in gr))
    records={}

    def pack(source,target,attribute=False):
        before=source.stat()
        with NetCDF(source) as nc:ids=nc.vector('hruId',True)
        lookup={v:i for i,v in enumerate(ids)}
        if len(lookup)!=len(ids) or any(h not in lookup for h in hids):raise RuntimeError(f'{source}: missing/duplicate HRU IDs')
        rows=destination/'rows'/(target.name+'.txt')
        rows.write_text(''.join(f'{lookup[h]}\n' for h in hids))
        audit_file=destination/'audits'/(target.name+'.json')
        if target.exists():
            if not audit_file.exists():raise RuntimeError(f'Existing subset has no audit: {target}')
            old=json.loads(audit_file.read_text())
            if (old['source']!=str(source.resolve()) or old['source_bytes']!=before.st_size
                    or old['source_mtime_ns']!=before.st_mtime_ns or sha256_file(target)!=old['sha256']):
                raise RuntimeError(f'Inputs/subset changed; use a fresh experiment directory: {target}')
            with NetCDF(target) as nc:
                if nc.vector('hruId',True)!=hids:raise RuntimeError('Cached subset IDs differ')
            print('Reusing checked subset:',target.name,flush=True)
            return old
        partial=target.with_name(target.name+f'.partial_{os.getpid()}')
        command=[str(tool),str(source),str(partial),'hru',str(rows)]
        if attribute:command+=['gru',str(gru_rows)]
        print('Packing:',source.name,flush=True)
        result=subprocess.run(command,capture_output=True,text=True)
        if result.returncode:raise RuntimeError(result.stderr or result.stdout)
        audit=json.loads(result.stdout)
        if audit.get('result')!='PASS':raise RuntimeError('Native-value readback failed')
        after=source.stat()
        if (after.st_size,after.st_mtime_ns)!=(before.st_size,before.st_mtime_ns):raise RuntimeError('Source changed during copy')
        with NetCDF(partial) as nc:
            if nc.vector('hruId',True)!=hids:raise RuntimeError('Copied HRU IDs differ')
            if attribute and (nc.vector('gruId',True)!=gids or nc.vector('hru2gruId',True)!=gids):
                raise RuntimeError('Copied GRU mapping differs')
        partial.replace(target)
        report=dict(source=str(source.resolve()),source_bytes=before.st_size,source_mtime_ns=before.st_mtime_ns,
                    destination=str(target.resolve()),bytes=target.stat().st_size,sha256=sha256_file(target),audit=audit)
        save(audit_file,report)
        return report

    for name in ('attributes.nc','trialParams.nc','coldState.nc'):
        records['settings/'+name]=pack(settings/name,destination/'settings'/name,name=='attributes.nc')
    names=[];intervals=[];expected=first
    for year in range(2015,2020):
        for month in range(1,13):
            name=f'NorthAmerica_remapped_{year:04d}-{month:02d}-01-00-00-00-chunked.nc'
            source=forcing/name
            if not source.is_file():raise RuntimeError('Missing required monthly forcing: '+str(source))
            with NetCDF(source) as nc:
                times=nc.vector('time');units=nc.text_attribute('time','units')
                try:calendar=nc.text_attribute('time','calendar')
                except RuntimeError as error:
                    if 'Attribute not found' not in str(error):raise
                    calendar='standard'
                start,end=assert_hourly(times,units,calendar)
                if nc.vector('data_step',True)!=[3600]:raise RuntimeError('Expected data_step=3600')
                n=nc.dimension('hru')
                for variable in ('airpres','LWRadAtm','SWRadAtm','pptrate','airtemp','spechum','windspd'):
                    if nc.shape(variable)!=[len(times),n]:raise RuntimeError(f'{name}: unexpected dimensions for {variable}')
            next_month=datetime(year+1,1,1) if month==12 else datetime(year,month+1,1)
            if abs((start-expected).total_seconds())>1e-3 or abs((end-(next_month-timedelta(hours=1))).total_seconds())>1e-3:
                raise RuntimeError('Forcing gap/overlap or incomplete month: '+name)
            expected=next_month
            records['forcing/'+name]=pack(source,destination/'forcing'/name)
            names.append(name);intervals.append(dict(file=name,start=start.isoformat(),end=end.isoformat(),records=len(times)))
    if expected!=last+timedelta(hours=1) or sum(x['records'] for x in intervals)!=steps:
        raise RuntimeError('Five-year forcing coverage failed')
    copied=('localParamInfo1.txt','basinParamInfo.txt','outputControl.txt','modelDecisions.txt',
            'TBL_VEGPARM.TBL','TBL_SOILPARM.TBL','TBL_GENPARM.TBL','TBL_MPTABLE.TBL')
    for name in copied:
        source=settings/name;target=destination/'settings'/name
        if not source.is_file():raise RuntimeError('Missing settings/table file: '+str(source))
        # Settings and tolerances are copied as supplied, identically for both variants.
        if target.exists() and sha256_file(target)!=sha256_file(source):raise RuntimeError('Previously copied setting changed: '+name)
        shutil.copy2(source,target)
        records['settings/'+name]=dict(source=str(source.resolve()),destination=str(target.resolve()),sha256=sha256_file(target))
    decisions=(destination/'settings/modelDecisions.txt').read_text()
    for key,value in [('num_method','ida'),('nrgConserv','enthalpyFormLU')]:
        if not re.search(rf'(?m)^\s*{key}\s+{value}\b',decisions):
            raise RuntimeError(f'The supplied common settings must explicitly select {key}={value}; no settings were silently changed')
    listing=destination/'settings/forcingFileList.txt';listing.write_text('\n'.join(names)+'\n')
    records['settings/forcingFileList.txt']=dict(destination=str(listing.resolve()),sha256=sha256_file(listing))
    with (destination/'mapping.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(mapping[0]));writer.writeheader();writer.writerows(mapping)
    manifest=dict(result='PASS',created_utc=datetime.now(timezone.utc).isoformat(),grus=len(mapping),
                  source_grus=[x['source_gru'] for x in mapping],mapping=mapping,files=records,
                  simulation_start=first.isoformat(),simulation_end=last.isoformat(),steps=steps,
                  forcing_intervals=intervals,selection_sha256=sha256_file(bundle/'selection/selection.csv'),
                  scope='Same selected native data for both versions; coldState copied unchanged; no extra spin-up or tolerance changes')
    save(destination/'dataset.json',manifest)
    print('PASS: shared inputs ready:',destination,'hourly records:',steps,flush=True)


if __name__=='__main__':main()
