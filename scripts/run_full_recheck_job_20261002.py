#!/usr/bin/env python3
"""Run a tracked local validation job independent of a tool connection."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
F=ROOT/'LipidExplorer/docs/validation/library_full_recheck_20261002'

def main():
    p=argparse.ArgumentParser();p.add_argument('name');p.add_argument('command',nargs=argparse.REMAINDER)
    a=p.parse_args();assert a.name.replace('_','').isalnum()
    jobs=F/'jobs';jobs.mkdir(exist_ok=True)
    command=a.command
    if command and command[0]=='--':command=command[1:]
    assert command
    record=dict(name=a.name,pid=os.getpid(),command=command,start_time=time.time(),status='running')
    path=jobs/(a.name+'.json');path.write_text(json.dumps(record,indent=2))
    try:
        result=subprocess.run(command,cwd=ROOT)
        record.update(status='complete' if result.returncode==0 else 'failed',exit_code=result.returncode)
    except BaseException as error:
        record.update(status='failed',error=repr(error),exit_code=1)
    record['end_time']=time.time();path.write_text(json.dumps(record,indent=2))
    raise SystemExit(record['exit_code'])

if __name__=='__main__':main()
