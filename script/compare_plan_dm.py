#!/usr/bin/env python3
"""Compare otherwise identical plan cases with absent/equal-mass dark matter."""
import argparse
import json
from pathlib import Path
from plot_plan import load_case, summary, group_figure
import matplotlib.pyplot as plt
from plot_output import read_parameters


def validate_match(no_dm, dm):
    if no_dm.get('dm_ratio') != 0 or dm.get('dm_ratio') != 1:
        raise ValueError('expected no DM and equal initial DM/stellar mass')
    if {k:v for k,v in no_dm.items() if k != 'dm_ratio'} != {
            k:v for k,v in dm.items() if k != 'dm_ratio'}:
        raise ValueError('initial settings differ beyond DM mass ratio')


def comparison_figure(items,horizon):
    fig=group_figure(items,'Same stellar number and binary prescription; varying DM',horizon)
    # Show conservation on the physical mass scale, not a 1e-11 offset axis.
    fig.axes[2].set_ylim(0,max(1.05,*(1.05*max(item[1][:,2]/item[1][0,2]) for item in items)))
    fig.axes[1].set_ylim(bottom=0)
    return fig


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('no_dm',type=Path);ap.add_argument('dm',type=Path)
    ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args()
    validate_match(*(read_parameters(p/'initialization') for p in (args.no_dm,args.dm)))
    items=[];results={}
    for label,path in [('No DM',args.no_dm),('Equal-mass DM',args.dm)]:
        h,c,_,status=load_case(path)
        items.append((label,h,c,status));results[label]=summary(path,h,c,status)
    horizon=min(170.,*(item[1][-1,1] for item in items))
    args.output.mkdir(parents=True,exist_ok=True)
    fig=comparison_figure(items,horizon)
    fig.savefig(args.output/'comparison.pdf');plt.close(fig)
    results['shared_horizon_trh']=horizon
    results['normalization']='Each run uses its initial stellar relaxation time and central stellar density; no fitted shifts.'
    (args.output/'comparison.json').write_text(json.dumps(results,indent=2)+'\n')


if __name__=='__main__':main()
