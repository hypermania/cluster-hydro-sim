#!/usr/bin/env python3
"""Audit all plan cases against serialized effective settings and terminal data."""
import argparse
from collections import Counter
import json
import math
from pathlib import Path
import numpy as np
from plot_output import read_parameters
from plot_plan import load_case, summary
from run_plan import cases


def expected_dm_to_stars(case,ini):
    if case['dm']:return case['dm']
    fb=ini['primordial_number_fraction']
    binary_ratio=2*fb/(1-fb) if case['model']==1 else ini['binary_density_floor']
    return 1e-16/(1+binary_ratio)


def audit(root):
    manifest=json.loads((root/'manifest.json').read_text())
    expected={c['name']:c for c in cases()}
    actual={c['name']:c for c in manifest['cases']}
    if actual!=expected or len(manifest['cases'])!=58:
        raise ValueError('campaign does not cover the complete 58-case plan')
    records=json.loads((root/'results.json').read_text())
    if len(records)!=58 or {r['case']['name'] for r in records}!=set(expected):
        raise ValueError('missing or duplicated terminal case records')
    return audit_records(root,records,manifest)


def audit_records(root,records,manifest):
    """Audit terminal attempts in one directory, including partial campaigns.

    Coverage and live-process checks are the responsibility of collect_plan.
    This function does not infer scientific completion from terminal status.
    """
    expected={c['name']:c for c in cases()}
    results={}
    alpha=2*math.erf(math.sqrt(1.5))-2*math.exp(-1.5)*math.sqrt(6/math.pi)
    c2base=math.sqrt(2)/9*alpha*.45
    def close(a,b):
        np.testing.assert_allclose(a,b,rtol=2e-12,atol=0)
    for record in records:
        case=expected[record['case']['name']];path=root/case['name']
        p=read_parameters(path);ini=read_parameters(path/'initialization')
        obs=read_parameters(path/'observer')
        h,c,_,status=load_case(path)
        if status!=record['status']:
            raise ValueError(f'{path}: terminal record disagrees with status file')
        if ini['stellar_number']!=1e6 or ini['gamma']!=case['gamma'] or ini['dm_ratio']!=case['dm']:
            raise ValueError(f'{path}: physical initialization mismatch')
        if p['binary_formation']!=(0,0,4,2)[case['model']]:
            raise ValueError(f'{path}: wrong formation prescription')
        if p['tidal_cutoff']!=(2 if case['rt'] else 0):
            raise ValueError(f'{path}: wrong tidal prescription')
        if case['rt']:
            close(p['tidal_radius'],case['rt']);close(p['tidal_cutoff_factor'],50)
        close(p['ms'],obs['initial_stellar_mass']/1e6)
        close(p['mb']/p['ms'],2)
        close(p['md']/p['ms'],1e-10 if case['dm'] else 1)
        close(p['maxTime']*obs['time_unit_over_trh'],170)
        close(p['u_change_tolerance'],.001)
        number=obs['initial_mass']/p['ms'];ratios=np.array([1.,2.,p['md']/p['ms']])
        reference_log=math.log(.4*2*number/(1+ratios[2]))
        close(obs['reference_log'],reference_log)
        close(p['c2'],2*c2base*ratios*np.log(case['gamma']*number/ratios)/reference_log)
        if case['model']==0:
            np.testing.assert_array_equal(p['c4'],0)
        else:
            close(p['c4'][1],.123679/reference_log/3)
        nb=c[0,2]/p['mb'];ns=c[0,1]/p['ms']
        if case['model']==1:close(nb/(ns+nb),1e-6)
        else:close(c[0,2]/c[0,1],1e-10)
        close(c[0,3]/(c[0,1]+c[0,2]),expected_dm_to_stars(case,ini))
        if status.startswith('final_time') and h[-1,1]<170:
            raise ValueError(f'{path}: falsely claimed time-horizon completion')
        result=summary(path,h,c,status)
        result['accepted_terminal_time_trh']=float(dict(l.split('=',1) for l in status.splitlines()[1:])['time_trh'])
        result['configuration_verified']=True
        results[case['name']]=result
    counts=Counter(r['status'] for r in results.values())
    return dict(cases=results,status_counts=dict(counts),case_count=len(results),
                time_horizon_reached=counts['final_time'],
                all_requested_settings_verified=True,
                goal_complete=False,
                executable_sha256=manifest['executable_sha256'],revision=manifest['revision'])


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('campaign',type=Path)
    args=ap.parse_args();result=audit(args.campaign)
    (args.campaign/'audit.json').write_text(json.dumps(result,indent=2)+'\n')
    codes={'density_limit':'D','failed: nonfinite simulation state':'N',
           'failed: relaxation would cross shells':'X','failed: relaxation solve failed':'S',
           'failed: invalid conduction energy change':'C','final_time':'T','step_limit':'L'}
    def cell(case):
        value=result['cases'][case['name']]
        return f"${value['accepted_terminal_time_trh']:.5g}^{{\\mathrm{{{codes[value['status']]}}}}}$"
    rows=[r'\begin{center}\begin{tabular}{lrrrr}',r'\toprule',
          r'DM & $r_{J,0}/a$ & No binaries & Primordial & Three-body / both \\',r'\midrule']
    allcases=cases()
    for dm in (0,1):
        for rt in (0,2,5,10,20,50,100):
            selected=[next(c for c in allcases if c['dm']==dm and c['rt']==rt and c['model']==m and c['gamma']==.01)
                      for m in range(4)]
            rows.append(('Yes' if dm else 'No')+' & '+(str(rt) if rt else 'Off')+' & '+
                        cell(selected[0])+' & '+cell(selected[1])+' & '+
                        cell(selected[2])+' / '+cell(selected[3])+r' \\')
    rows.extend([r'\bottomrule',r'\end{tabular}\end{center}'])
    out=args.campaign/'plots';out.mkdir(exist_ok=True)
    (out/'campaign_results.tex').write_text('\n'.join(rows)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='cases'},indent=2))


if __name__=='__main__':main()
