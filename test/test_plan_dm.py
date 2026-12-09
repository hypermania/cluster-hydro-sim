from pathlib import Path
import sys
import unittest
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'script'))
from compare_plan_dm import validate_match, comparison_figure, plt


class DarkMatterComparisonTest(unittest.TestCase):
    def test_mass_axis_does_not_magnify_roundoff(self):
        h=np.ones((2,27));h[:,1]=[0,170];h[-1,2]+=1e-11
        fig=comparison_figure([('case',h,np.ones((2,17)),'final_time')],170)
        self.addCleanup(plt.close,fig)
        self.assertEqual(fig.axes[2].get_ylim()[0],0)
        self.assertGreaterEqual(fig.axes[2].get_ylim()[1],1.05)
        self.assertEqual(fig.axes[1].get_ylim()[0],0)

    def test_only_dm_may_change(self):
        baseline=dict(dm_ratio=0,zones=500,stellar_number=1e6,model=3)
        halo=dict(baseline,dm_ratio=1)
        validate_match(baseline,halo)
        for key,value in [('dm_ratio',.5),('zones',1000),('model',2),('stellar_number',1e8)]:
            with self.subTest(key=key),self.assertRaises(ValueError):
                validate_match(baseline,dict(halo,**{key:value}))


if __name__=='__main__':unittest.main()
