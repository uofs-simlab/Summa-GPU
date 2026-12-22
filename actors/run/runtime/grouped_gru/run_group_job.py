#!/usr/bin/env python3
import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'multi_gru'))
from run_job import run

parser = argparse.ArgumentParser(description='Execute one multi-GRU GPU actor assignment')
parser.add_argument('case', type=Path)
parser.add_argument('device', type=int)
parser.add_argument('worker', type=int)
args = parser.parse_args()
raise SystemExit(run(args.case, args.device, args.worker,
                     backend=json.loads((args.case/'case_manifest.json').read_text())['backend'],
                     allow_groups=True))
