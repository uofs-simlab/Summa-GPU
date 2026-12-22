"""Offline checks only: no server, CUDA, compilation or model execution."""
from datetime import datetime
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
from unittest.mock import Mock

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'runtime'))
from time_window import window, assert_hourly
from experiment import git_record, create_case, write_timing
import csv
from progress import RunLog, Progress
from prepare_direct import select_rows
import experiment


class BundleTests(unittest.TestCase):
    def test_direct_range_mapping(self):
        mapping,first=select_rows([10,20,30],[100,200,300],[10,20,30],2,2)
        self.assertEqual(first,1)
        self.assertEqual([r['source_gru'] for r in mapping],[2,3])
        self.assertEqual([r['hru_id'] for r in mapping],[200,300])
        with self.assertRaises(RuntimeError):select_rows([10,20,30],[100,300,200],[10,30,20],2,2)
        with self.assertRaises(RuntimeError):select_rows([10,20],[100,101,200],[10,10,20],1,2)

    def test_non_one_start_plans_original_indices_without_launch(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);dataset=root/'data/direct';(dataset/'settings').mkdir(parents=True)
            (dataset/'settings/modelDecisions.txt').write_text('num_method ida\n')
            exe=root/'model_fixture';exe.write_text('not executable; never launched')
            data=dict(first_gru=501,grus=3,mapping=[dict(source_gru=i,gru_id=1000+i,hru_id=2000+i) for i in range(501,504)])
            report=dict(dataset=str(dataset),executable=str(exe),gpu_inventory='0, GPU-fixture, fixture',dataset_manifest_sha256='fixture')
            environment=dict(EXPERIMENT_ROOT=str(root),START_TIME='2015-01-01',END_TIME='2019-12-31T23:00:00',GROUP_SIZE='250',GROUP_TIMEOUT_SECONDS='100',GPU_IDS='0',CUDA_VISIBLE_DEVICES='0')
            process=Mock();process.poll.return_value=0;process.returncode=0
            with patch.dict(os.environ,environment),patch.object(sys,'argv',['experiment.py','run','--mode','actor','--start-gru','502','--grus','2','--smoke-hours','2']),patch.object(experiment,'preflight',return_value=(report,data)),patch.object(experiment.subprocess,'Popen',return_value=process),patch.object(experiment.signal,'signal'):
                self.assertEqual(experiment.main(),1) # No model/output completion was faked.
            run=Path((root/'output/latest_actor.txt').read_text().strip())
            plan=json.loads((run/'detailed/plan.json').read_text())
            self.assertEqual(plan['first_gru'],502)
            self.assertEqual(plan['jobs'][0]['source_grus'],[502,503])
            manifest=json.loads((Path(plan['jobs'][0]['case'])/'case_manifest.json').read_text())
            self.assertEqual(manifest['command'][-5:],['--gru','502','2','--progress','hour'])

    def test_timing_keeps_failed_and_unfinished_jobs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);case=root/'case';case.mkdir()
            (case/'job_result.json').write_text(json.dumps(dict(result='FAIL',wall_seconds=3,exit_status=1,worker_actor_id=6,gpu_device=0)))
            plan=dict(devices=[0],jobs=[dict(group_id=1,start_gru=1,grus=250,case=str(case)),dict(group_id=2,start_gru=251,grus=250,case=str(root/'not_started'))])
            summary=dict(mode='actor',kind='five_year',grus=500,steps=43824,simulation_start='2015-01-01',simulation_end='2019-12-31T23:00:00',verified_grus=0,unverified_grus=500,model_pool_wall_seconds=4,exit_status=1)
            write_timing(root,summary,plan)
            with (root/'group_timing.csv').open() as stream:rows=list(csv.DictReader(stream))
            self.assertEqual([r['result'] for r in rows],['FAIL','UNVERIFIED'])
            self.assertEqual(rows[1]['start_gru'],'251')
            with (root/'timing.csv').open() as stream:self.assertEqual(list(csv.DictReader(stream))[0]['verified_grus'],'0')

    def test_five_year_inclusive(self):
        self.assertEqual(window('2015-01-01T00:00:00','2019-12-31T23:00:00')[2],43824)
        self.assertEqual(window('2016-02-28T00:00:00','2016-03-01T23:00:00')[2],72)

    def test_time_axis_gaps_and_year_boundary(self):
        first,last=assert_hourly([0,1,2],'hours since 2015-12-31 23:00:00')
        self.assertEqual(last,datetime(2016,1,1,1))
        for values in ([0,2],[0,0]):
            with self.assertRaises(ValueError):assert_hourly(values,'hours since 2015-01-01')
        with self.assertRaises(ValueError):assert_hourly([0],'hours since 2015-01-01','360_day')

    def test_baseline_modified_source_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            def git(*args):
                return subprocess.check_output(['git','-C',tmp,*args],stderr=subprocess.DEVNULL,text=True).strip()
            git('init');path=Path(tmp)/'source.f90';path.write_text('original\n')
            git('add','source.f90');git('-c','user.name=Test','-c','user.email=test@example.invalid','commit','-m','fixture')
            with patch.dict(os.environ,BASE_REF=git('rev-parse','HEAD')):
                self.assertTrue(git_record(tmp,True)['tracked_clean'])
                path.write_text('changed\n')
                with self.assertRaises(RuntimeError):git_record(tmp,True)

    def test_case_dates_and_progress(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);dataset=root/'dataset';(dataset/'settings').mkdir(parents=True)
            (dataset/'settings/modelDecisions.txt').write_text('num_method ida\n')
            executable=root/'model';executable.write_text('fixture only')
            case=root/'groups/group_000001'
            job=dict(group_id=1,start_gru=251,grus=2,case=str(case))
            first,last,steps=window('2015-01-01','2019-12-31T23:00:00')
            create_case(case,job,{},str(executable),'actor',first,last,steps,dataset)
            manager=(case/'fileManager.txt').read_text()
            self.assertIn("simEndTime             '2019-12-31 23:00'",manager)
            manifest=json.loads((case/'case_manifest.json').read_text())
            self.assertEqual(manifest['command'][-5:],['--gru','251','2','--progress','hour'])
            log=RunLog(root/'test.log')
            plan=dict(jobs=[job],total_grus=252,backend='actor')
            progress=Progress(root,plan,[dict(source_gru=i,gru_id=i) for i in range(1,253)],log)
            event=dict(group=1,worker_actor_id=6,gpu=0,unix_ms=0,event='assigned')
            progress.event(event)
            (case/'run.log').write_text('ACTOR 4 device=0 advance completed=43824/43824\n')
            progress.model_log(1)
            progress.event(dict(event,event='finished',exit_status=0,wall_seconds=10))
            log.close()
            self.assertEqual(progress.success,{251,252})
            self.assertIn('2019-12-31 23:00 UTC completed',(root/'test.log').read_text())


if __name__=='__main__':unittest.main()
