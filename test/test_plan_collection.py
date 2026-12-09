import json
from pathlib import Path
import sys
import tempfile
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'script'))
from collect_plan import collect,process_matches
from run_plan import cases


class CollectionTest(unittest.TestCase):
    def test_interrupted_is_not_a_terminal_result(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);case=cases()[0];name=case['name']
            manifest=dict(zones=500,final_trh=170,tolerance=.001,stellar_number=1e6,
                          executable_sha256='test',revision='test',cases=[case])
            (root/'manifest.json').write_text(json.dumps(manifest))
            record=dict(case=case,pid=123,command=['solver',str(root/name)])
            (root/(name+'.json')).write_text(json.dumps(record))
            self.assertEqual(collect([root],live=lambda *a:False)['counts']['interrupted'],1)
            self.assertEqual(collect([root],live=lambda *a:True)['counts']['running'],1)
            status='final_time\ntime_trh=170\n'
            (root/name).mkdir();(root/name/'status.txt').write_text(status)
            record.update(returncode=0,status=status)
            (root/(name+'.json')).write_text(json.dumps(record))
            result=collect([root],live=lambda *a:False)
            self.assertEqual(result['counts'],{'terminal':1,'unstarted':57})
            self.assertEqual(result['horizon_cases'],1)
            self.assertFalse(result['scientific_completion_verified'])
            with self.assertRaises(ValueError):collect([root],live=lambda *a:True)
            for time in ('16','nan','inf'):
                status=f'final_time\ntime_trh={time}\n'
                (root/name/'status.txt').write_text(status);record['status']=status
                (root/(name+'.json')).write_text(json.dumps(record))
                with self.subTest(time=time),self.assertRaises(ValueError):
                    collect([root],live=lambda *a:False)

    def test_missing_pid_is_not_running(self):
        self.assertFalse(process_matches(999999999,'solver','case'))


if __name__=='__main__':unittest.main()
