"""Matched-N December comparisons with published Rodriguez Figs.2 and 3."""
import argparse
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from plot_plan import load_case
from plot_december import retained_prefix, add_gyr_axis
from rodriguez_reference import extract_reference, extract_density_reference


def gamma_figure(items, reference, trh_gyr):
    fig,axes=plt.subplots(1,3,figsize=(12,4),sharex=True,sharey=True)
    for ax,(gamma,h) in zip(axes,items):
        for k in range(7):
            a=reference[f'no_binary_r{k}']
            ax.plot(a[:,0],a[:,1],color='.65',lw=1,label='CMC' if k==0 else None)
            ax.plot(h[:,1],h[:,13+k],color='black',lw=1,ls='--',
                    label='HydroSim' if k==0 else None)
        ax.set(yscale='log',xlim=(0,17.5),ylim=(1e-5,1e2),
               xlabel=r'$t/t_{\rm rh,0}$',title=rf'$\gamma={gamma}$')
        ax.legend(loc='lower left',fontsize=8);ax.grid(alpha=.15)
        add_gyr_axis(ax, trh_gyr)
    axes[0].set_ylabel(r'$r/r_{v,0}$')
    fig.tight_layout()
    return fig


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('campaign',type=Path)
    parser.add_argument('--paper',required=True,type=Path)
    args=parser.parse_args()
    out=args.campaign/'cmc_comparison';out.mkdir(exist_ok=True)
    ref=extract_reference(args.paper,out)
    manifest=json.loads((args.campaign/'manifest.json').read_text())
    trh_gyr=next(c['units']['trh_gyr'] for c in manifest['cases'] if c['name']=='1a_none_rt0')
    scans=[]
    for gamma,name in [(.01,'1a_none_rt0'),(.1,'1a_none_gamma0.1'),(.4,'1a_none_gamma0.4')]:
        h,c,r,_=load_case(args.campaign/name)
        h,_,_,_=retained_prefix(h,c,r)
        scans.append((gamma,h))
    fig=gamma_figure(scans,ref,trh_gyr)
    fig.savefig(out/'gamma_scan.pdf');plt.close(fig)
    fig,axes=plt.subplots(2,1,figsize=(8,7),sharex=True,
                          gridspec_kw={'height_ratios':[3,1]})
    histories={}
    for kind,name,color in [('no_binary','1a_none_rt0','#d13d22'),
                            ('formation','1c_threebody_rt0','#067bbd')]:
        h,c,r,status=load_case(args.campaign/name)
        h,c,r,info=retained_prefix(h,c,r);histories[name]=h
        for k in range(7):
            axes[0].plot(h[:,1],h[:,13+k],color=color,lw=1,
                label=f'HydroSim {kind}' if k==0 else None)
            a=ref[f'{kind}_r{k}']
            axes[0].plot(a[:,0],a[:,1],color=color,ls='--',alpha=.6,
                label=f'CMC {kind}' if k==0 else None)
        axes[1].plot(h[:,1],h[:,3],color=color)
        a=ref[kind+'_binaries'];axes[1].plot(a[:,0],a[:,1],color=color,ls='--')
    axes[0].set(yscale='log',ylim=(1e-5,1e2),ylabel=r'$r/r_{v,0}$')
    axes[0].legend(fontsize=8)
    axes[1].set_yscale('symlog',linthresh=2)
    axes[1].set(ylabel='Retained binaries',xlabel=r'$t/t_{\rm rh,0}$')
    for ax in axes:ax.set_xlim(0,17.5);ax.grid(alpha=.2)
    for ax in axes:add_gyr_axis(ax,trh_gyr)
    fig.suptitle(r'Initial $N_s=10^8$: no fitted time or radius shift')
    fig.tight_layout();fig.savefig(out/'fig2_overlay.pdf');plt.close(fig)

    density=extract_density_reference(args.paper,out)
    path=args.campaign/'1a_none_rt0'
    meta=np.fromfile(path/'density_profile_times.dat',dtype='<f8').reshape(-1,4)
    meta=meta[meta[:,2]<=histories['1a_none_rt0'][-1,1]]
    rv=16/(3*np.pi);rho_vir=(1+rv*rv)**(-1.5)
    fig,ax=plt.subplots(figsize=(7,5.5));matches=[]
    for i,color in enumerate(['#388ccc','#ff530f','#4eb9a7']):
        a=density[f'density{i}'];target=np.max(a[:,1])
        j=np.argmin(abs(np.log(meta[:,3]/rho_vir/target)))
        p=np.fromfile(path/f'density_profile{int(meta[j,0])}.dat',dtype='<f8').reshape(-1,9)
        ax.loglog(a[:,0],a[:,1],color=color,label=f'CMC snapshot {i+1}')
        ax.loglog(p[:,0]/rv,p[:,1]/rho_vir,'--',color=color,
            label=f'HydroSim t={meta[j,2]:.7f} t_rh ({meta[j,2]*trh_gyr:.5f} Gyr)')
        matches.append(dict(reference_central_density=float(target),
            hydro_central_density=float(meta[j,3]/rho_vir),time_trh=float(meta[j,2]),
            profile_index=int(meta[j,0])))
    ax.set(xlim=(1e-7,30),ylim=(1e-4,1e15),xlabel=r'$r/r_{v,0}$',
        ylabel=r'$\rho_s/\bar\rho_0(<r_{v,0})$',
        title='Nearest available central-density stages; no density/radius rescaling')
    ax.legend(fontsize=8);ax.grid(alpha=.2)
    fig.tight_layout();fig.savefig(out/'fig3_overlay.pdf');plt.close(fig)
    (out/'density_matches.json').write_text(json.dumps(matches,indent=2)+'\n')


if __name__=='__main__':main()
