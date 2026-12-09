#!/usr/bin/env python3
"""Plot the complete plan campaign, retaining incomplete/failing histories.

No fitted time or density shifts. All figures use actual accepted timestamps.
Run while a campaign is live to inspect its verified common output prefix.
"""
import argparse
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
from plot_output import read_parameters

FRACTIONS = (.0001,.001,.01,.1,.5,.9,.99)
COMPONENTS = ('single','binary','DM')
STYLES = ('-', '--', ':')


def load_case(path):
    status_path = path/'status.txt'
    status = status_path.read_text() if status_path.exists() else 'unfinished\n'
    arrays = []
    for name, width in [('history',27),('components',17),('rates',3)]:
        raw = np.fromfile(path/(name+'.dat'),dtype='<f8')
        if status_path.exists() and raw.size%width:
            raise ValueError(f'{path}: incomplete {name} row in terminal history')
        arrays.append(raw[:raw.size//width*width].reshape(-1,width))
    lengths = [len(a) for a in arrays]
    if status_path.exists() and len(set(lengths))!=1:
        raise ValueError(f'{path}: terminal streams have unequal lengths {lengths}')
    n = min(lengths)
    if not n:
        raise ValueError(f'{path}: no flushed common records yet')
    h,c,r = [a[:n] for a in arrays]
    if not (np.array_equal(h[:,0],c[:,0]) and np.array_equal(h[:,0],r[:,0])):
        raise ValueError(f'{path}: output timestamps disagree')
    if not np.all(np.isfinite(h[:,:13])) or not np.all(np.isfinite(c)):
        raise ValueError(f'{path}: nonfinite accepted scalars')
    if np.any(np.diff(h[:,0])<0):
        raise ValueError(f'{path}: backward time')
    return h,c,r,status


def nonadvancing_state(h,c):
    # Exact duplicate observer records are harmless. Changing masses, densities
    # or energies at the same stored code time is not resolved time evolution.
    changed=np.any(c[1:,1:10]!=c[:-1,1:10],axis=1)
    indices=np.flatnonzero((np.diff(h[:,0])==0)&changed)+1
    return dict(nonadvancing_state_records=len(indices),
                first_nonadvancing_state_time_trh=float(h[indices[0],1]) if len(indices) else None)


def summary(path,h,c,status):
    energy=h[:,9]+h[:,10]
    peak=int(np.argmax(h[:,4]))
    core=np.flatnonzero(h[:,7]<1000)
    return dict(status=status.splitlines()[0],last_time_trh=float(h[-1,1]),
        saved_rows=len(h),repeated_times=int(np.count_nonzero(np.diff(h[:,0])==0)),
        peak_density_time_trh=float(h[peak,1]),peak_density=float(h[peak,4]),
        final_density=float(h[-1,4]),final_retained_mass=float(h[-1,2]/h[0,2]),
        retained_binaries=float(h[-1,3]),formed_binaries=float(c[-1,13]),
        escaped_component_mass=c[-1,10:13].tolist(),
        total_mass_budget_relative_error=float(np.max(np.abs(c[:,15]))/h[0,2]),
        final_energy_relative_change=float((energy[-1]-energy[0])/abs(energy[0])),
        first_sample_below_1000_core_objects=float(h[core[0],1]) if len(core) else None,
        final_next_timestep_code=float(h[-1,11]),
        initialization=read_parameters(path/'initialization'),**nonadvancing_state(h,c))


def case_figure(name,h,c,status,horizon):
    fig,ax=plt.subplots(2,3,figsize=(12,7),sharex=True)
    t=h[:,1]
    for k,color in enumerate(plt.cm.rainbow(np.linspace(0,1,7))):
        ax[0,0].plot(t,h[:,13+k],color=color,lw=.9,label=f'{100*FRACTIONS[k]:g}%')
    ax[0,0].set(yscale='log',ylabel=r'$r/r_{v,0}$',title='Fixed initial stellar-mass radii')
    ax[0,0].legend(fontsize=6,ncol=2)
    for f,(label,style) in enumerate(zip(COMPONENTS,STYLES)):
        ax[0,1].plot(t,c[:,4+f],style,label=label)
        ax[0,2].plot(t,2*c[:,7+f]/3,style,label=label)
        ax[1,0].plot(t,c[:,1+f]/h[0,2],style,label=label)
    ax[0,1].set(yscale='log',ylabel=r'$\hat\rho_c$',title='Central density')
    ax[0,2].set(yscale='log',ylabel=r'$\hat\sigma_c^2=2\hat U_c/3$',title='1D dispersion')
    ax[0,1].legend(fontsize=7)
    ax[1,0].plot(t,h[:,2]/h[0,2],color='black',lw=1,label='total retained')
    ax[1,0].set(ylabel=r'$M/M_{\mathrm{tot},0}$',title='Retained mass')
    ax[1,0].legend(fontsize=7)
    ax[1,1].plot(t,h[:,3],label='retained')
    ax[1,1].plot(t,c[:,13],'--',label='formed (mass budget)')
    ax[1,1].set(yscale='symlog',ylabel='Binary number',title='Binary population')
    ax[1,1].legend(fontsize=7)
    e=h[:,9]+h[:,10]
    ax[1,2].plot(t,(e-e[0])/abs(e[0]),label=r'$(E-E_0)/|E_0|$')
    ax[1,2].plot(t,c[:,15]/h[0,2],'--',label='mass budget residual')
    ax[1,2].set(ylabel='Relative change / residual',title='Conservation diagnostics')
    ax[1,2].legend(fontsize=7)
    for a in ax.flat:
        a.set_xlim(0,horizon);a.grid(alpha=.2)
    for a in ax[1]:a.set_xlabel(r'$t/t_{\rm rh,0}$')
    warning=nonadvancing_state(h,c)
    title=f'{name}: {status.splitlines()[0]}; last accepted t/trh={t[-1]:.5g}'
    if warning['nonadvancing_state_records']:
        title+='\nWARNING: state changes at identical stored times; unresolved evolution'
    fig.suptitle(title)
    fig.tight_layout()
    return fig


def group_figure(items,title,horizon):
    fig,axs=plt.subplots(2,2,figsize=(10,7),sharex=True)
    for (name,h,c,status),color in zip(items,plt.cm.rainbow(np.linspace(0,1,len(items)))):
        label=f'{name} [{status.splitlines()[0]}]'
        if nonadvancing_state(h,c)['nonadvancing_state_records']:
            label+=' [unresolved time increments]'
        axs[0,0].plot(h[:,1],h[:,4]/h[0,4],color=color,label=label)
        axs[0,1].plot(h[:,1],h[:,3],color=color)
        axs[1,0].plot(h[:,1],h[:,2]/h[0,2],color=color)
        axs[1,1].plot(h[:,1],h[:,17],color=color)
    axs[0,0].set(yscale='log',ylabel=r'$\rho_{s,c}/\rho_{s,c,0}$')
    axs[0,1].set(yscale='symlog',ylabel='Retained binary number')
    axs[1,0].set(ylabel=r'$M/M_0$')
    axs[1,1].set(yscale='log',ylabel=r'$r_{50\%,\mathrm{initial}}/r_{v,0}$')
    for ax in axs.flat:
        ax.set_xlim(0,horizon);ax.grid(alpha=.2);ax.set_xlabel(r'$t/t_{\rm rh,0}$')
    axs[0,0].legend(fontsize=6)
    fig.suptitle(title);fig.tight_layout()
    return fig


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('campaign',type=Path)
    args=parser.parse_args()
    root=args.campaign
    manifest=json.loads((root/'manifest.json').read_text())
    out=root/'plots';out.mkdir(exist_ok=True)
    summaries={};loaded={};pending=[]
    with PdfPages(out/'all_cases.pdf') as atlas:
        for case in manifest['cases']:
            name=case['name'];path=root/name
            if not (path/'history.dat').exists():
                pending.append(name);continue
            try:h,c,r,status=load_case(path)
            except ValueError as exc:
                if 'no flushed common records' not in str(exc):raise
                pending.append(name);continue
            summaries[name]=summary(path,h,c,status)
            loaded[name]=(name,h,c,status)
            fig=case_figure(name,h,c,status,manifest['final_trh'])
            fig.savefig(out/(name+'.pdf'));atlas.savefig(fig);plt.close(fig)
            if h[-1,1]<.9*manifest['final_trh']:
                # Keep the common-horizon view, but make early failures and
                # partial histories readable rather than a vertical sliver.
                fig=case_figure(name+' (accepted-time zoom)',h,c,status,
                                min(manifest['final_trh'],max(.01,1.05*h[-1,1])))
                fig.savefig(out/(name+'_zoom.pdf'));atlas.savefig(fig);plt.close(fig)
        for group in ('isolated','dark_matter','3a','3b','3c','3d','5a','5b','5c','5d'):
            selected=[c for c in manifest['cases'] if
                      (c['dm']==0 and c['rt']==0 if group=='isolated' else
                       c['dm']==1 and c['rt']==0 if group=='dark_matter' else c['point']==group)]
            items=[loaded[c['name']] for c in selected if c['name'] in loaded]
            if not items:continue
            fig=group_figure(items,group,manifest['final_trh'])
            fig.savefig(out/(group+'.pdf'));atlas.savefig(fig);plt.close(fig)
    (out/'summary.json').write_text(json.dumps(dict(cases=summaries,pending=pending),indent=2)+'\n')
    print(f'{len(loaded)} case histories plotted; {len(pending)} pending')


if __name__=='__main__':
    main()
