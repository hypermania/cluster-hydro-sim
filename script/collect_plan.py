#!/usr/bin/env python3
"""Index split plan campaigns without copying data or treating attempts as success.

This verifies manifest coverage and terminal process records, not the numerical
validity of the histories. Scientific/configuration auditing remains separate.
"""
import argparse
from collections import Counter
import json
import math
from pathlib import Path
from run_plan import cases


def process_matches(pid,executable,directory):
    try:
        args=Path(f'/proc/{int(pid)}/cmdline').read_bytes().split(b'\0')
    except (OSError,ValueError,TypeError):
        return False
    return len(args)>2 and args[0].decode()==executable and args[1].decode()==directory


def collect(roots,live=process_matches):
    expected={c['name']:c for c in cases()}
    attempts={name:[] for name in expected};hashes=set()
    for root in roots:
        root=Path(root).resolve()
        manifest=json.loads((root/'manifest.json').read_text())
        if (manifest['zones'],manifest['final_trh'],manifest['tolerance'],manifest['stellar_number'])!=(500,170,.001,1e6):
            raise ValueError(f'{root}: not the prescribed primary campaign settings')
        hashes.add(manifest['executable_sha256'])
        seen=set()
        for case in manifest['cases']:
            name=case['name']
            if expected.get(name)!=case or name in seen:
                raise ValueError(f'{root}: unexpected or repeated case {name}')
            seen.add(name)
            path=root/(name+'.json')
            if not path.exists():continue
            record=json.loads(path.read_text());cmd=record['command']
            directory=str(root/name)
            if record['case']!=case or len(cmd)<2 or cmd[1]!=directory:
                raise ValueError(f'{path}: process record does not match manifest')
            running=live(record['pid'],cmd[0],directory)
            entry=dict(directory=directory,revision=manifest['revision'],pid=record['pid'])
            if 'returncode' in record:
                if running:raise ValueError(f'{path}: terminal record has a live process')
                status=(root/name/'status.txt').read_text()
                if status!=record['status']:raise ValueError(f'{path}: status mismatch')
                label=status.splitlines()[0]
                fields=dict(line.split('=',1) for line in status.splitlines()[1:] if '=' in line)
                time=float(fields['time_trh'])
                if not math.isfinite(time) or time<0:raise ValueError(f'{path}: invalid terminal time')
                reached=label=='final_time' and record['returncode']==0 and time>=170
                if label=='final_time' and not reached:raise ValueError(f'{path}: false horizon claim')
                entry.update(state='terminal',status=label,time_trh=time,reached_horizon=reached)
            else:
                entry.update(state='running' if running else 'interrupted')
            attempts[name].append(entry)
    if len(hashes)!=1:raise ValueError('campaigns must use the identical numerical executable')
    indexed={}
    for name,records in attempts.items():
        states={r['state'] for r in records}
        # Preserve every attempt and expose duplicates; never hide a live retry.
        state=next((s for s in ('running','terminal','interrupted') if s in states),'unstarted')
        indexed[name]=dict(state=state,attempts=records,
                           reached_horizon=any(r.get('reached_horizon',False) for r in records))
    return dict(cases=indexed,counts=dict(Counter(v['state'] for v in indexed.values())),
                horizon_cases=sum(v['reached_horizon'] for v in indexed.values()),
                executable_sha256=next(iter(hashes)),
                scientific_completion_verified=False)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('campaigns',type=Path,nargs='+');p.add_argument('--output',type=Path,required=True)
    args=p.parse_args();result=collect(args.campaigns)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='cases'},indent=2))


if __name__=='__main__':main()
