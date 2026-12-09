import sys
import unittest
import os
import subprocess
import tempfile
import numpy as np
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'script'))
from plan_december import cases, physical_units
from run_december import command
from plot_output import read_parameters
from audit_december import audit_case
from unittest.mock import patch


class DecemberPlanTests(unittest.TestCase):
    def test_audit_rejects_wrong_single_count(self):
        case=cases()[0]
        first=np.ones(17);first[1]=1e6
        def params(path):
            if path.name=='initialization':return {'single_number':1e8}
            return {'ms':1}
        with patch('audit_december.read_parameters',side_effect=params), patch('audit_december.np.fromfile',return_value=first):
            with self.assertRaises(ValueError):
                audit_case(Path('wrong_count'),case)

    def test_runner_serialization_and_step_cap(self):
        root = Path(__file__).resolve().parents[1]
        env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
        with tempfile.TemporaryDirectory(dir=root/'output', prefix='december-test-') as tmp:
            for task in range(1, 5):
                c = dict(next(c for c in cases() if c['task']==task and c['model']==1))
                c['max_steps'] = 2
                result = subprocess.run(command(root/'output/run_december', Path(tmp), c, zones=32),
                    env=env, capture_output=True, text=True, timeout=30)
                self.assertEqual(result.returncode, 0, result.stderr)
                target = Path(tmp)/c['name']
                initial = read_parameters(target/'initialization')
                param = read_parameters(target)
                self.assertEqual(initial['single_number'], c['single_number'])
                self.assertEqual(initial['dm_particle_ratio'], .1)
                self.assertEqual(param['maxSteps'], 2)
                snapshots=np.fromfile(target/'density_profile_times.dat',dtype='<f8').reshape(-1,4)
                self.assertEqual(snapshots[0,2],0)
                profile=np.fromfile(target/'density_profile0.dat',dtype='<f8').reshape(-1,9)
                self.assertEqual(profile.shape,(32,9))
                self.assertEqual(profile[0,1],snapshots[0,3])
                self.assertTrue((target/'status.txt').read_text().startswith('step_limit\n'))

    def test_coverage(self):
        configs = cases()
        self.assertEqual(len(configs), 26)
        self.assertEqual(len({c['name'] for c in configs}), 26)
        self.assertEqual([sum(c['task'] == t for c in configs)
                          for t in range(1, 5)], [6, 8, 4, 8])
        for c in configs:
            self.assertEqual(c['max_steps'], 1000000)
            self.assertEqual(c['single_number'], 1e8 if c['task'] < 3 else 1e6)
            if c['task'] == 4:
                self.assertAlmostEqual(c['final_trh'] * c['units']['trh_gyr'], 12)
            else:
                self.assertEqual(c['final_trh'], 17)

    def test_counts_and_clock(self):
        u = physical_units(1e6, 1e-4, 1)
        self.assertEqual(u['dm_number'], 1e7)
        self.assertAlmostEqual(u['binary_number'] / (1e6 + u['binary_number']), 1e-4)
        self.assertAlmostEqual(u['total_mass_msun'], 2e6 + 2*u['binary_number'])
        # Independent rounded values quoted in Yiming's report.
        self.assertAlmostEqual(u['trh_gyr'], 2.63, delta=.01)
        self.assertAlmostEqual(u['single_only_trh_gyr'], .426, delta=.002)


if __name__ == '__main__':
    unittest.main()
