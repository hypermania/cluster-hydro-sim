"""Audit actual serialized December parameters and initial component counts."""
import argparse
import json
from pathlib import Path
import numpy as np
from plot_output import read_parameters


def audit_case(path, case):
    p=read_parameters(path);ini=read_parameters(path/'initialization')
    obs=read_parameters(path/'observer')
    first=np.fromfile(path/'components.dat',dtype='<f8',count=17)
    if len(first)!=17:
        return dict(state='awaiting flushed initial record')
    def close(actual, expected):
        if not np.isclose(actual,expected,rtol=2e-12,atol=0):
            raise ValueError(f'{path.name}: {actual} != {expected}')
    close(ini['single_number'],case['single_number'])
    close(first[1]/p['ms'],case['single_number'])
    close(p['maxSteps'],1000000)
    close(p['N'],500)
    close(p['binary_formation'],(0,0,4,2)[case['model']])
    close(p['tidal_cutoff'],2 if case['rt'] else 0)
    if case['rt']:close(p['tidal_radius'],case['rt'])
    if case['dm_ratio']:
        close(first[3]/p['md'],1e7)
        close(first[3],first[1])
        close(p['md']/p['ms'],.1)
    if case['model']==1:
        ns=first[1]/p['ms'];nb=first[2]/p['mb']
        close(nb/(ns+nb),case['primordial_number_fraction'])
    close(p['maxTime']*obs['time_unit_over_trh'],case['final_trh'])
    status=path/'status.txt'
    return dict(state=status.read_text().splitlines()[0] if status.exists() else 'running',
        initial_single_number=float(first[1]/p['ms']),
        initial_binary_number=float(first[2]/p['mb']),
        initial_dm_number=float(first[3]/p['md']),
        final_trh=case['final_trh'],trh_gyr=case['units']['trh_gyr'])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('campaign',type=Path);args=parser.parse_args()
    manifest=json.loads((args.campaign/'manifest.json').read_text())
    report={}
    for case in manifest['cases']:
        path=args.campaign/case['name']
        report[case['name']]=audit_case(path,case) if (path/'components.dat').exists() else dict(state='not started')
    (args.campaign/'parameter_audit.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
