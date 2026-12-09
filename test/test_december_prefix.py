import sys
from pathlib import Path
import unittest
import tempfile
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'script'))
from plot_december import retained_prefix, add_gyr_axis
from rodriguez_reference import extract_density_reference
from summarize_december import table_row
from plot_december_cmc import gamma_figure
import matplotlib.pyplot as plt


class PrefixTests(unittest.TestCase):
    def test_gamma_scan_has_shared_axes_and_all_radii(self):
        h=np.ones((3,27));h[:,1]=[0,1,2]
        reference={f'no_binary_r{k}':np.array([[0,1],[2,2]]) for k in range(7)}
        fig=gamma_figure([(g,h) for g in (.01,.1,.4)],reference,2.)
        self.assertEqual(len(fig.axes),3)
        for ax in fig.axes:
            self.assertEqual(len(ax.lines),14)
            self.assertEqual(ax.get_xlim(),(0,17.5))
            self.assertEqual(ax.get_yscale(),'log')
        plt.close(fig)

    def test_gyr_axis_tracks_bottom_limits(self):
        fig,ax=plt.subplots()
        top=add_gyr_axis(ax,2.5)
        ax.set_xlim(0,4)
        fig.canvas.draw()
        np.testing.assert_allclose(top.get_xlim(),(0,10))
        ax.set_xlim(1,8)
        fig.canvas.draw()
        np.testing.assert_allclose(top.get_xlim(),(2.5,20))
        self.assertEqual(top.get_xlabel(),'Time [Gyr]')
        for value in (0,-1,float('nan')):
            with self.assertRaises(ValueError):add_gyr_axis(ax,value)
        plt.close(fig)

    def test_table_reports_retained_endpoint(self):
        case={'name':'4b_primordial_rt5','units':{'trh_gyr':2}}
        result={'status':'failed: relaxation','last_time_trh':3,
                'final_retained_mass':.5,'formed_binaries':0}
        row=table_row(case,result)
        self.assertIn('failed & 3 & 6 & 0.5 & 0',row)
        self.assertIn(r'4b\_primordial\_rt5',row)

    def test_published_density_extraction(self):
        root=Path(__file__).resolve().parents[1]
        paper=root.parents[1]/'References/Rodriguez_2022_ApJS_258_22.pdf'
        if not paper.exists():
            self.skipTest('optional published PDF not distributed in repository')
        with tempfile.TemporaryDirectory(dir=root/'output') as tmp:
            curves=extract_density_reference(paper,Path(tmp))
            self.assertEqual(len(curves),3)
            for curve in curves.values():
                self.assertGreater(len(curve),30)
                self.assertTrue(np.all(np.isfinite(curve)))
                self.assertTrue(np.all(curve>0))
                self.assertTrue(np.all(np.diff(curve[:,0])>0))

    def test_preserve_successful_initial_part(self):
        h=np.ones((5,27));h[:,0]=[0,1,2,2,2]
        c=np.ones((5,17));c[3:,4]=9
        r=np.ones((5,3))
        hh,cc,rr,meta=retained_prefix(h,c,r)
        self.assertEqual(len(hh),3)
        self.assertEqual(meta['excluded_rows'],2)
        self.assertEqual(len(h),5)
        np.testing.assert_array_equal(cc,c[:3])

    def test_unchanged_duplicate_not_catastrophe(self):
        h=np.ones((3,27));h[:,0]=[0,1,1]
        c=np.ones((3,17));r=np.ones((3,3))
        self.assertEqual(len(retained_prefix(h,c,r)[0]),3)


if __name__=='__main__':
    unittest.main()
