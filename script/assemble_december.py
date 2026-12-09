"""Assemble existing December PDFs in task order, with explanations; no runs."""
import argparse
import json
from pathlib import Path
import fitz

MODELS = ('No binary formation or binary heating', 'Primordial binaries; formation off',
          'Three-body binary formation only', 'Three-body plus tidal capture formation')


def entries(root, manifest, summaries):
    result = []
    for task in range(1, 5):
        for model in range(4):
            label = f'{task}{"abcd"[model]}'
            cases = sorted((c for c in manifest['cases'] if c['task'] == task and c['model'] == model),
                           key=lambda c: (c['rt'], c['gamma']))
            for case in cases:
                s = summaries[case['name']]
                tide = f"initial r_t/a={case['rt']}" if case['rt'] else 'isolated'
                text = (f"{MODELS[model]}. Initial singles={case['single_number']:.0e}; "
                        f"DM/single mass ratio={case['dm_ratio']}; {tide}; gamma={case['gamma']}. "
                        f"Stop: {s['status']}; retained endpoint={s['last_time_trh']:.6g} initial t_rh "
                        f"({s['last_time_gyr']:.6g} Gyr). "
                        f"Excluded nonadvancing-tail rows: {s['excluded_rows']}.")
                result.append((label, case['name'], text, root/'plots'/(case['name']+'.pdf')))
            if label == '1a':
                result.append((label, 'Gamma scan against CMC',
                    'All seven fixed-initial stellar-mass radii. Gamma changes encounter relaxation, '
                    'not the initial plotting clock. CMC curves are extracted from Rodriguez Fig.2.',
                    root/'cmc_comparison/gamma_scan.pdf'))
            if label == '1c':
                for name, title, explanation in (
                    ('fig2_overlay', 'Rodriguez Fig.2 overlay',
                     'Isolated no-formation and three-body-only runs versus the published CMC radii; '
                     'initial single-star count is matched. This is not a tidal-capture comparison.'),
                    ('fig3_overlay', 'Rodriguez Fig.3 density overlay',
                     'Profiles are selected at matched central-density stages, not equal absolute times. '
                     'No density or radius normalization is fitted. See density_matches.json for selections.')):
                    result.append((label, title, explanation, root/'cmc_comparison'/(name+'.pdf')))
            if task in (2, 4):
                dm = int(task == 4)
                result.append((label, 'Isolated versus tidal comparison',
                    f'{MODELS[model]}. Black: isolated; blue: initial r_t/a=5; orange: 10. '
                    'Left: seven fixed-initial stellar-mass radii; dotted curves: moving tidal radius. '
                    'Right: retained total mass. Time limits are shared; curves are not extrapolated.',
                    root/'plots'/f'radii_mass_dm{dm}_model{model}.pdf'))
    return result


def assemble(root, output):
    manifest = json.loads((root/'manifest.json').read_text())
    summaries = json.loads((root/'plots/summary.json').read_text())
    pages = entries(root, manifest, summaries)
    # Validate the complete inventory before creating an incomplete atlas.
    for _, _, _, path in pages:
        if not path.is_file():
            raise FileNotFoundError(path)
    doc = fitz.open()
    page = doc.new_page(width=900, height=650)
    page.insert_text((30, 40), 'December campaign: plots 1a-4d', fontsize=22)
    intro = (
        '26 runs, eight isolated/tidal comparisons, and three CMC comparisons. '
        'Existing vector PDFs are embedded without rerunning simulations or stretching their aspect ratios.\n\n'
        'Tasks 1/2: 1e8 initial single stars, negligible DM; tasks 3/4: 1e6 singles and '
        '1e7 DM particles with m_d/m_s=0.1 and M_d=M_s. Tasks 1/3 are isolated; '
        'tasks 2/4 use initial tidal radii 5 and 10 Plummer scales.\n\n'
        'a: no binaries (positive numerical tracer only); b: primordial binaries, formation off; '
        'c: three-body only; d: three-body plus tidal capture. Primordial number fractions '
        'are 1e-6 without DM and 1e-4 with DM. Canonical Plummer initialization, 500 zones.\n\n'
        'Time is in initial total-cluster half-mass relaxation times, including DM. '
        'Physical scaling: single-star mass 1 solar mass, initial virial radius 2 pc. '
        'Tasks 1-3 target 17 t_rh; task 4 targets 12 Gyr.\n\n'
        'Each case page contains radii, central density, 1D velocity dispersion, retained mass, '
        'binary population, and conservation diagnostics. Radii enclose fixed fractions of '
        'INITIAL stellar mass. K+W omits binary binding and escaped energy: its change is '
        'not a closed total-energy conservation error.\n\n'
        'Baseline stops: 3 time horizons, 7 density ceilings, 14 step caps, 2 relaxation failures. '
        'Only retained advancing prefixes are shown. Step-limited tails, nearly empty clusters, '
        'and post-collapse oscillations are not validated physical predictions. Stopping status '
        'describes the full run; the retained plotted endpoint can precede its terminal state.\n\n'
        'Use PDF bookmarks to navigate 1a through 4d. Within each label, radius and gamma variants '
        'precede comparison plots. The existing all_cases.pdf duplicates the individual pages '
        'and is not appended a second time. Full methods: docs/plan-20261203.tex.'
    )
    if page.insert_textbox(fitz.Rect(30, 65, 870, 605), intro, fontsize=12) < 0:
        raise ValueError('intro text overflow')
    toc = [[1, 'Guide to plots', 1]]
    previous = None
    for label, title, explanation, path in pages:
        with fitz.open(path) as source:
            for index in range(len(source)):
                page = doc.new_page(width=900, height=650)
                page.insert_text((25, 27), f'{label} | {title}', fontsize=15)
                if page.insert_textbox(fitz.Rect(25, 38, 875, 105), explanation, fontsize=10) < 0:
                    raise ValueError(f'caption overflow: {title}')
                page.show_pdf_page(fitz.Rect(20, 110, 880, 620), source, index, keep_proportion=True)
                page.insert_text((25, 639), f'{len(doc)} | {path.relative_to(root)}', fontsize=8)
                if label != previous:
                    toc.append([1, label + ': ' + MODELS['abcd'.index(label[1])], len(doc)])
                    previous = label
                toc.append([2, title, len(doc)])
    doc.set_toc(toc)
    output.parent.mkdir(parents=True, exist_ok=True)
    doc.save(output, garbage=4, deflate=True)
    doc.close()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('campaign', type=Path)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    assemble(args.campaign, args.output or args.campaign/'plots/campaign_1a_4d.pdf')
