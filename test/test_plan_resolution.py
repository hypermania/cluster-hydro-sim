from pathlib import Path
import sys
import unittest
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'script'))
from compare_plan_resolution import metrics


class ResolutionTest(unittest.TestCase):
    def test_overlap_not_extrapolated(self):
        coarse=np.ones((3,27));fine=np.ones((3,27))
        coarse[:,1]=[0,10,170];fine[:,1]=[0,5,12]
        coarse[:,4]=2
        result=metrics(coarse,fine)
        self.assertEqual(result['shared_end_trh'],12)
        self.assertEqual(result['precollapse_end_trh'],12)
        self.assertEqual(result['precollapse_max_density_relative_difference'],1)
        self.assertEqual(result['shared_max_density_relative_difference'],1)
        self.assertEqual(result['shared_max_binaries_relative_difference'],0)
        # A late discrepancy outside the fine run must not enter the metrics.
        coarse[:,4]=[1,1,100]
        fine[:,1]=[0,5,10]
        self.assertEqual(metrics(coarse,fine)['shared_max_density_relative_difference'],0)
        fine[:,1]=[0,20,170]
        self.assertEqual(metrics(coarse,fine)['precollapse_end_trh'],14)
        self.assertEqual(metrics(coarse,fine)['shared_max_density_relative_difference'],99)


if __name__=='__main__':unittest.main()
