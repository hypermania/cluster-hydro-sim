#!/usr/bin/env python3
"""Run all cases of the 20 November plan with the mass-conserving solver.

Each case has an immutable configuration and a per-case process/result record.
Never reuse an existing case directory or silently restart a failed run.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time

RADII = (2, 5, 10, 20, 50, 100)
MODELS = ('none', 'primordial', 'threebody', 'both')


def cases():
    result = []
    for dm in (0, 1):
        for rt in (0, *RADII):
            for model, label in enumerate(MODELS):
                point = ('1a', '1b', '1c', '2')[model] if not dm and not rt else (
                    str(5 if dm and rt else 4 if dm else 3) + 'abcd'[model])
                result.append(dict(name=f'{point}_{label}_rt{rt}', point=point,
                                   model=model, gamma=.01, dm=dm, rt=rt))
    for gamma in (.1, .4):
        result.append(dict(name=f'1a_none_gamma{gamma}', point='1a',
                           model=0, gamma=gamma, dm=0, rt=0))
    return result


def command(executable, root, case, zones, final_time, tolerance):
    return [str(executable), str(root / case['name']), str(case['model']),
            str(case['gamma']), str(case['dm']), str(case['rt']),
            str(zones), str(final_time), str(tolerance)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--zones', type=int, default=500)
    parser.add_argument('--final-trh', type=float, default=170)
    parser.add_argument('--tolerance', type=float, default=1e-3)
    parser.add_argument('--workers', type=int, default=4, choices=range(1, 7))
    parser.add_argument('--only', nargs='*', help='Exact case names; omitted means all 58 cases')
    args = parser.parse_args()
    chosen = cases()
    if args.only:
        unknown = set(args.only) - {c['name'] for c in chosen}
        if unknown:
            parser.error(f'unknown cases: {sorted(unknown)}')
        chosen = [c for c in chosen if c['name'] in args.only]
    root = args.output.resolve()
    executable = Path('output/run_plan').resolve()
    if root.exists():
        parser.error('choose a fresh campaign output directory')
    if not executable.is_file():
        parser.error('build make output/run_plan first')
    revision = subprocess.check_output(['git', 'rev-parse', 'HEAD'], text=True).strip()
    dirty = subprocess.check_output(['git', 'status', '--porcelain'], text=True)
    if dirty:
        parser.error('commit runner and tests before producing campaign results')
    root.mkdir(parents=True)
    manifest = dict(revision=revision, executable_sha256=hashlib.sha256(executable.read_bytes()).hexdigest(),
                    build='O3 march=native, strict IEEE; BLAS/OMP threads=1',
                    zones=args.zones, final_trh=args.final_trh, tolerance=args.tolerance,
                    stellar_number=1e6, tidal_radii=list(RADII), cases=chosen,
                    controller_pid=os.getpid(), started_unix=time.time())
    (root / 'manifest.json').write_text(json.dumps(manifest, indent=2)+'\n')
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')

    def run(case):
        cmd = command(executable, root, case, args.zones, args.final_trh, args.tolerance)
        started = time.time()
        with (root / (case['name']+'.log')).open('w') as log:
            process = subprocess.Popen(cmd, env=env, stdout=log, stderr=subprocess.STDOUT)
            record = dict(case=case, command=cmd, pid=process.pid, started_unix=started)
            record_path = root / (case['name']+'.json')
            record_path.write_text(json.dumps(record, indent=2)+'\n')
            returncode = process.wait()
        status_path = root / case['name'] / 'status.txt'
        status = status_path.read_text() if status_path.exists() else 'missing status'
        record.update(returncode=returncode, elapsed_seconds=time.time()-started, status=status)
        record_path.write_text(json.dumps(record, indent=2)+'\n')
        print(case['name'], returncode, status.splitlines()[0], flush=True)
        return record

    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        results = list(pool.map(run, chosen))
    (root / 'results.json').write_text(json.dumps(results, indent=2)+'\n')
    if any(r['returncode'] or not r['status'].startswith('final_time\n') for r in results):
        raise SystemExit('Some cases did not reach the time horizon; inspect recorded stopping reasons.')


if __name__ == '__main__':
    main()
