"""The published overlay retains raw coordinates and exposes the N mismatch."""
from pathlib import Path
import sys
import unittest
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'script'))
import plot_plan_cmc


class CMCOverlayTest(unittest.TestCase):
    def test_raw_coordinates_and_labels(self):
        h=np.ones((3,27));h[:,1]=[0,16,171];h[:,3]=[0,1,20]
        refs={}
        for kind in ('no_binary','formation'):
            for k in range(7):refs[f'{kind}_r{k}']=np.array([[0,1+k],[17,.5+k]])
            refs[kind+'_binaries']=np.array([[0,0],[17,300]])
        cases={k:(h,'unfinished\n') for k in ('no_binary','formation')}
        fig=plot_plan_cmc.figure(cases,refs,170)
        self.assertIn('10^6',fig._suptitle.get_text())
        self.assertIn('10^8',fig._suptitle.get_text())
        np.testing.assert_array_equal(fig.axes[0].lines[0].get_xdata(),h[:,1])
        np.testing.assert_array_equal(fig.axes[0].lines[1].get_xdata(),[0,17])
        np.testing.assert_array_equal(fig.axes[1].lines[1].get_ydata(),[0,300])
        self.assertEqual(fig.axes[0].get_xlim(),(0,170))
        plot_plan_cmc.plt.close(fig)


if __name__=='__main__':unittest.main()
