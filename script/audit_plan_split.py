#!/usr/bin/env python3
"""Audit terminal settings and histories across immutable plan campaigns.

Live and interrupted attempts remain explicitly unaudited. No data are copied
and no successful attempt hides an earlier failure or unresolved history.
"""
import argparse
import json
from pathlib import Path
from audit_plan import audit_records
from collect_plan import collect


def audit_split(roots):
    coverage=collect(roots)
    audits={}
    for name,item in coverage['cases'].items():
        for attempt in item['attempts']:
            if attempt['state']!='terminal':continue
            path=Path(attempt['directory'])
            record=json.loads((path.parent/(name+'.json')).read_text())
            manifest=json.loads((path.parent/'manifest.json').read_text())
            audits[str(path)]=audit_records(path.parent,[record],manifest)['cases'][name]
    return dict(coverage=coverage,terminal_attempts=audits,
                audited_terminal_attempts=len(audits),
                scientific_completion_verified=False)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('campaigns',type=Path,nargs='+')
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args();result=audit_split(args.campaigns)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(dict(audited_terminal_attempts=result['audited_terminal_attempts'],
                         coverage=result['coverage']['counts'],
                         scientific_completion_verified=False),indent=2))


if __name__=='__main__':main()
