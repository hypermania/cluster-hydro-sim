#!/usr/bin/env python3
"""Compare accepted histories at two resolutions; never extrapolate a live run."""
import argparse
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from plot_plan import load_case
from plot_output import read_parameters


def metrics(coarse,fine):
    end=min(coarse[-1,1],fine[-1,1])
    # A fixed pre-collapse window avoids calling phase-shifted nonlinear
    # oscillations a pointwise convergence test.
    pre_end=min(14.,end)
    t=np.linspace(0,pre_end,1001)
    def relative(column,times=t):
        a=np.interp(times,coarse[:,1],coarse[:,column])
        b=np.interp(times,fine[:,1],fine[:,column])
        return float(np.max(np.abs(a/b-1)))
    result=dict(shared_end_trh=float(end),precollapse_end_trh=float(pre_end),
                precollapse_max_density_relative_difference=relative(4),
                precollapse_max_U_relative_difference=relative(5),
                precollapse_max_halfmass_radius_relative_difference=relative(17),
                coarse_end_trh=float(coarse[-1,1]),fine_end_trh=float(fine[-1,1]))
    # Include every saved timestamp in the overlap, not an extrapolated tail.
    # For oscillatory runs these are pointwise differences, not proof of convergence.
    shared=np.unique(np.concatenate([h[h[:,1]<=end,1] for h in (coarse,fine)]))
    for label,column in [('density',4),('U',5),('halfmass_radius',17),('binaries',3)]:
        result['shared_max_'+label+'_relative_difference']=relative(column,shared)
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('coarse',type=Path);parser.add_argument('fine',type=Path)
    parser.add_argument('--output',required=True,type=Path)
    args=parser.parse_args()
    p=[read_parameters(x/'initialization') for x in (args.coarse,args.fine)]
    for key in p[0]:
        if key!='zones' and p[0][key]!=p[1][key]:
            raise ValueError(f'not a matched-physics resolution comparison: {key}')
    h0,c0,_,s0=load_case(args.coarse);h1,c1,_,s1=load_case(args.fine)
    result=metrics(h0,h1)
    result.update(coarse_zones=p[0]['zones'],fine_zones=p[1]['zones'],
                  coarse_status=s0.splitlines()[0],fine_status=s1.splitlines()[0])
    args.output.mkdir(parents=True,exist_ok=True)
    (args.output/'resolution.json').write_text(json.dumps(result,indent=2)+'\n')
    for name,end in [('shared',result['shared_end_trh']),('precollapse',result['precollapse_end_trh'])]:
        fig,ax=plt.subplots(2,2,figsize=(10,7),sharex=True)
        for h,c,zones,style in [(h0,c0,p[0]['zones'],'-'),(h1,c1,p[1]['zones'],'--')]:
            label=f'{zones} zones'
            ax[0,0].plot(h[:,1],h[:,4],style,label=label)
            ax[0,1].plot(h[:,1],2*h[:,5]/3,style,label=label)
            ax[1,0].plot(h[:,1],h[:,3],style,label=label)
            ax[1,1].plot(h[:,1],h[:,17],style,label=label)
        for a in ax.flat:
            a.set_xlim(0,max(end,1e-6));a.grid(alpha=.2);a.set_xlabel(r'$t/t_{\rm rh,0}$')
            a.legend(fontsize=8)
        ax[0,0].set(yscale='log',ylabel=r'$\hat\rho_{s,c}$')
        ax[0,1].set(yscale='log',ylabel=r'$\hat\sigma_{s,c}^2$')
        ax[1,0].set(yscale='log',ylabel='Retained binaries')
        ax[1,1].set(yscale='log',ylabel=r'$r_{50\%,\mathrm{initial}}/r_{v,0}$')
        fig.suptitle('Same physics, shared accepted-time interval only\n'
                     f'{s0.splitlines()[0]} / {s1.splitlines()[0]}')
        fig.tight_layout();fig.savefig(args.output/(name+'.pdf'));plt.close(fig)


if __name__=='__main__':main()
