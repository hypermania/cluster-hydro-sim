"""Campaign coverage, serialized parameters and accepted-step mass budgets."""
from pathlib import Path
import os
import subprocess
import sys
import tempfile
import unittest
import json
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'script'))
import run_plan
import plot_plan
from plot_output import read_parameters


class PlanTest(unittest.TestCase):
    def test_nonadvancing_state_is_not_duplicate_observer(self):
        h=np.ones((3,27));h[:,0]=[0,1,1];h[:,1]=[0,2,2]
        c=np.ones((3,17))
        self.assertEqual(plot_plan.nonadvancing_state(h,c)['nonadvancing_state_records'],0)
        c[2,7]=2
        result=plot_plan.nonadvancing_state(h,c)
        self.assertEqual(result['nonadvancing_state_records'],1)
        self.assertEqual(result['first_nonadvancing_state_time_trh'],2)

    def test_outer_shell_roundoff_replays_complete(self):
        # These failed at 0.676 and 0.498 trh when adjacent masses rounded equal.
        env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
        with tempfile.TemporaryDirectory(dir=ROOT/'output',prefix='plan-failure-') as tmp:
            for model,rt in [('0','10'),('3','0')]:
                with self.subTest(model=model,rt=rt):
                    path=Path(tmp)/('case'+model)
                    result=subprocess.run([str(ROOT/'output/diagnose_plan'),str(path),
                                           model,'0',rt,'.001','1'],env=env,
                                          capture_output=True,text=True,timeout=120)
                    self.assertEqual(result.returncode,0,result.stdout+result.stderr)
                    accepted=np.fromfile(path/'last_accepted.dat').reshape(-1,3,5)
                    self.assertTrue(np.all(np.isfinite(accepted)))
                    self.assertTrue(np.all(accepted>0))
                    self.assertTrue(np.all(np.diff(accepted[:,:,4],axis=0)>0))

    def test_coverage(self):
        cases = run_plan.cases()
        self.assertEqual(len(cases), 58)
        self.assertEqual(len({c['name'] for c in cases}), 58)
        for point in ['3'+x for x in 'abcd'] + ['5'+x for x in 'abcd']:
            self.assertEqual({c['rt'] for c in cases if c['point']==point}, set(run_plan.RADII))
        self.assertEqual({c['gamma'] for c in cases if c['point']=='1a'}, {.01,.1,.4})
        for point in ('1a','1b','1c','2','4a','4b','4c','4d'):
            self.assertTrue(any(c['point']==point for c in cases))

    def test_short_evolution_budgets(self):
        executable = ROOT / 'output/run_plan'
        self.assertTrue(executable.exists(), 'make output/run_plan first')
        env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
        with tempfile.TemporaryDirectory(dir=ROOT/'output', prefix='plan-test-') as tmp:
            for model in range(4):
                for dm in (0,1):
                    for rt in (0,2):
                        target = Path(tmp)/f'm{model}d{dm}r{rt}'
                        cmd = [str(executable),str(target),str(model),'.01',str(dm),str(rt),'32','.001','.001']
                        result = subprocess.run(cmd,env=env,capture_output=True,text=True,timeout=30)
                        self.assertEqual(result.returncode,0,result.stdout+result.stderr)
                        self.assertTrue((target/'status.txt').read_text().startswith('final_time\n'))
                        initial = read_parameters(target/'initialization')
                        param = read_parameters(target)
                        self.assertEqual(initial['stellar_number'],1e6)
                        self.assertEqual(param['binary_formation'],(0,0,4,2)[model])
                        h = np.fromfile(target/'history.dat',dtype='<f8').reshape(-1,27)
                        c = np.fromfile(target/'components.dat',dtype='<f8').reshape(-1,17)
                        r = np.fromfile(target/'rates.dat',dtype='<f8').reshape(-1,3)
                        np.testing.assert_array_equal(h[:,0],c[:,0])
                        np.testing.assert_array_equal(h[:,0],r[:,0])
                        self.assertGreaterEqual(h[-1,1],.001)
                        self.assertTrue(np.all(np.diff(h[:,0])>0))
                        self.assertLess(np.max(np.abs(c[:,15]))/h[0,2],2e-12)
                        self.assertLess(np.max(np.abs(c[:,16]))/h[0,2],2e-12)
                        if model<2:
                            np.testing.assert_array_equal(c[:,13],0)
                            np.testing.assert_allclose(c[-1,1:4]+c[-1,10:13],c[0,1:4],rtol=2e-12)
                        else:
                            self.assertGreater(c[-1,13],0)
                        if rt:
                            self.assertLess(h[-1,2],h[0,2])
                        else:
                            np.testing.assert_array_equal(c[:,10:13],0)
                        if model==2 and dm==1 and rt==2:
                            hh,cc,rr,status=plot_plan.load_case(target)
                            json.dumps(plot_plan.summary(target,hh,cc,status))
                            fig=plot_plan.case_figure('smoke',hh,cc,status,170)
                            fig.savefig(Path(tmp)/'smoke.pdf')
                            plot_plan.plt.close(fig)
                            self.assertGreater((Path(tmp)/'smoke.pdf').stat().st_size,1000)
                            # A terminal stream mismatch is corruption, not an
                            # excuse to silently truncate the scientific history.
                            with (target/'rates.dat').open('ab') as stream:
                                np.zeros(3,dtype='<f8').tofile(stream)
                            with self.assertRaisesRegex(ValueError,'unequal lengths'):
                                plot_plan.load_case(target)


if __name__=='__main__':
    unittest.main()
