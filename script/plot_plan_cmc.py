#!/usr/bin/env python3
"""Compare plan 1a/1c to published CMC Fig.2, explicitly retaining N mismatch."""
import argparse
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from plot_plan import load_case, FRACTIONS
from rodriguez_reference import extract_reference


def figure(cases,reference,horizon):
    fig,axes=plt.subplots(2,1,figsize=(9,7),sharex=True,
                          gridspec_kw={'height_ratios':[3,1]})
    for kind,color in [('no_binary','#d13d22'),('formation','#067bbd')]:
        h,status=cases[kind]
        for k in range(7):
            axes[0].plot(h[:,1],h[:,13+k],color=color,lw=1,
                         label=f'HydroSim {kind.replace("_"," ")}' if k==0 else None)
            ref=reference[f'{kind}_r{k}']
            axes[0].plot(ref[:,0],ref[:,1],color=color,ls='--',alpha=.6,lw=1,
                         label=f'CMC {kind.replace("_"," ")}' if k==0 else None)
        axes[1].plot(h[:,1],h[:,3],color=color,lw=1)
        ref=reference[kind+'_binaries']
        axes[1].plot(ref[:,0],ref[:,1],color=color,ls='--',alpha=.6,lw=1)
    axes[0].set(yscale='log',ylabel=r'$r/r_{v,0}$')
    axes[1].set_yscale('symlog',linthresh=2)
    axes[1].set(ylabel='Retained binaries',xlabel=r'$t/t_{\rm rh,0}$')
    axes[0].legend(fontsize=8,ncol=2)
    for ax in axes:
        ax.set_xlim(0,horizon);ax.grid(alpha=.2,which='both')
    fig.suptitle(r'HydroSim $N_\star=10^6$; published CMC $N_\star=10^8$'
                 '\nNo fitted time/radius/count scaling; initial stellar-mass fractions')
    description='; '.join(f'{kind}: {status.splitlines()[0]}, last t/trh={h[-1,1]:.5g}'
                          for kind,(h,status) in cases.items())
    fig.text(.5,.015,description,ha='center',fontsize=8)
    fig.tight_layout(rect=(0,.04,1,.95))
    return fig


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('campaign',type=Path)
    ap.add_argument('--paper',required=True,type=Path)
    args=ap.parse_args()
    out=args.campaign/'cmc_comparison';out.mkdir(exist_ok=True)
    reference=extract_reference(args.paper,out)
    cases={}
    for kind,name in [('no_binary','1a_none_rt0'),('formation','1c_threebody_rt0')]:
        h,_,_,status=load_case(args.campaign/name)
        cases[kind]=(h,status)
    for name,horizon in [('fig2_early',17.5),('fig2_full',170)]:
        fig=figure(cases,reference,horizon)
        fig.savefig(out/(name+'.pdf'));plt.close(fig)
    meta=dict(hydro_stellar_number=1000000,reference_stellar_number=100000000,
              reference='Rodriguez et al. 2022, ApJS 258, 22, Fig.2, PDF page 14',
              caveat='N differs by explicit user choice; raw binary counts are not a matched-N test.',
              fractions=list(FRACTIONS),cases={k:dict(status=s.splitlines()[0],last_time_trh=float(h[-1,1]))
                                               for k,(h,s) in cases.items()})
    (out/'comparison.json').write_text(json.dumps(meta,indent=2)+'\n')


if __name__=='__main__':
    main()
