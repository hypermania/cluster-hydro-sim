"""Run the December plan once, preserving partial outputs on numerical failure."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time
from plan_december import cases


def command(executable, root, case, zones=500, tolerance=.001):
    # A positive seed fraction is required by the initializer even when unused.
    fraction = case['primordial_number_fraction'] or 1e-6
    return list(map(str, [executable, root/case['name'], case['model'],
        case['gamma'], case['dm_ratio'], case['rt'], zones, case['final_trh'],
        tolerance, case['single_number'], fraction, case['max_steps']]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--workers', type=int, default=4, choices=range(1, 7))
    args = parser.parse_args()
    root = args.output.resolve()
    executable = Path('output/run_december').resolve()
    if root.exists() or not executable.is_file():
        parser.error('build output/run_december and choose a fresh output directory')
    if subprocess.check_output(['git', 'status', '--porcelain'], text=True):
        parser.error('commit and test before launching a scientific campaign')
    revision = subprocess.check_output(['git', 'rev-parse', 'HEAD'], text=True).strip()
    chosen = cases()
    root.mkdir(parents=True)
    manifest = dict(revision=revision, cases=chosen, zones=500, tolerance=.001,
        controller_pid=os.getpid(), started_unix=time.time(),
        executable_sha256=hashlib.sha256(executable.read_bytes()).hexdigest(),
        build='O3 march=native; no fast-math; OPENBLAS_NUM_THREADS=OMP_NUM_THREADS=1',
        clock='initial total-cluster t_rh, ln(0.01 N_objects)',
        virial_radius_pc=2., tidal_drain_rate=50.)
    (root/'manifest.json').write_text(json.dumps(manifest, indent=2)+'\n')
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')

    def run(case):
        cmd = command(executable, root, case)
        start = time.time()
        with (root/(case['name']+'.log')).open('w') as log:
            process = subprocess.Popen(cmd, env=env, stdout=log, stderr=subprocess.STDOUT)
            record = dict(case=case, command=cmd, pid=process.pid, started_unix=start)
            path = root/(case['name']+'.json')
            path.write_text(json.dumps(record, indent=2)+'\n')
            code = process.wait()
        status_path = root/case['name']/'status.txt'
        record.update(returncode=code, elapsed_seconds=time.time()-start,
            status=status_path.read_text() if status_path.exists() else 'missing status')
        path.write_text(json.dumps(record, indent=2)+'\n')
        print(case['name'], code, record['status'].splitlines()[0], flush=True)
        return record

    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        results = list(pool.map(run, chosen))
    (root/'results.json').write_text(json.dumps(results, indent=2)+'\n')


if __name__ == '__main__':
    main()
