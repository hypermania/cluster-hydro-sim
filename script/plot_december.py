"""December campaign plots: retain advancing prefixes of every available run.

A late operator failure does not invalidate preceding accepted records.
Frozen-clock state changes are excluded from the first offending record.
Raw files are never modified. This test is not a convergence guarantee.
"""
import argparse
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from plot_plan import load_case, summary, case_figure, FRACTIONS


def add_gyr_axis(ax, trh_gyr, label='Time [Gyr]'):
    """Convert the dimensionless bottom time axis using the initial clock."""
    if not np.isfinite(trh_gyr) or trh_gyr <= 0:
        raise ValueError('initial relaxation time must be positive and finite')
    top = ax.secondary_xaxis('top', functions=(lambda t: t*trh_gyr,
                                               lambda t: t/trh_gyr))
    top.set_xlabel(label)
    if ax.get_title():
        ax.set_title(ax.get_title(), pad=42)
    return top


def retained_prefix(h, c, r):
    changed = np.any(c[1:, 1:10] != c[:-1, 1:10], axis=1)
    bad = np.flatnonzero((np.diff(h[:, 0]) <= 0) & changed) + 1
    stop = int(bad[0]) if len(bad) else len(h)
    return h[:stop], c[:stop], r[:stop], dict(
        raw_rows=len(h), retained_rows=stop, excluded_rows=len(h)-stop,
        reason='nonadvancing state' if len(bad) else 'all accepted records retained')


def comparison(items, horizon):
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    clocks = [item[0]['units']['trh_gyr'] for item in items]
    if not np.allclose(clocks, clocks[0], rtol=1e-12, atol=0):
        raise ValueError('comparison curves require the same physical time conversion')
    colors = ['black', '#2878b5', '#d95319']
    for (case, h, c), color, style in zip(items, colors, ['-', '--', '-.']):
        label = 'isolated' if not case['rt'] else rf'$r_{{t,0}}/a={case["rt"]}$'
        for k in range(7):
            axes[0].plot(h[:, 1], h[:, 13+k], color=color, ls=style,
                         lw=1, label=label if k==0 else None)
        if case['rt']:
            axes[0].plot(h[:, 1], c[:, 14]/(16/(3*np.pi)), ':', color=color, lw=.8)
        axes[1].plot(h[:, 1], h[:, 2]/h[0, 2], color=color, ls=style, label=label)
    axes[0].set(yscale='log', ylim=(1e-5, 1e2), ylabel=r'$r/r_{v,0}$')
    axes[1].set(ylim=(0, 1.02), ylabel=r'$M(t)/M(0)$')
    for ax in axes:
        ax.set(xlim=(0, horizon), xlabel=r'$t/t_{\rm rh,0}$')
        ax.legend(fontsize=8);ax.grid(alpha=.15)
        add_gyr_axis(ax, clocks[0])
    fig.tight_layout()
    return fig


def main():
    # Avoid repeated searches across million-step histories during PDF rendering.
    plt.rcParams['legend.loc'] = 'upper right'
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('campaign', type=Path)
    args = parser.parse_args()
    manifest = json.loads((args.campaign/'manifest.json').read_text())
    out = args.campaign/'plots';out.mkdir(exist_ok=True)
    summaries, loaded = {}, []
    with PdfPages(out/'all_cases.pdf') as atlas:
        for case in manifest['cases']:
            path = args.campaign/case['name']
            if not (path/'history.dat').exists():
                continue
            try:
                h, c, r, status = load_case(path)
            except ValueError as exc:
                if 'no flushed common records' in str(exc):
                    continue
                raise
            h, c, r, retained = retained_prefix(h, c, r)
            result = summary(path, h, c, status)
            result.update(retained)
            result['last_time_gyr'] = float(h[-1, 1]*case['units']['trh_gyr'])
            summaries[case['name']] = result
            loaded.append((case, h, c))
            fig = case_figure(case['name'], h, c, status, case['final_trh'])
            for ax in fig.axes:
                add_gyr_axis(ax, case['units']['trh_gyr'])
            fig.set_size_inches(12, 8.5)
            fig.tight_layout()
            fig.savefig(out/(case['name']+'.pdf'));atlas.savefig(fig);plt.close(fig)
    for dm, tasks in [(0, (1, 2)), (1, (3, 4))]:
        for model in range(4):
            items = [item for item in loaded if item[0]['task'] in tasks
                     and item[0]['model']==model and item[0]['gamma']==.01]
            if not items:
                continue
            items.sort(key=lambda item:item[0]['rt'])
            # Use a common axis for isolated and tidal cases, without extrapolation.
            fig = comparison(items, 17)
            fig.savefig(out/f'radii_mass_dm{dm}_model{model}.pdf');plt.close(fig)
    (out/'summary.json').write_text(json.dumps(summaries, indent=2)+'\n')


if __name__ == '__main__':
    main()
