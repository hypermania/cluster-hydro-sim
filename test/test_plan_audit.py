from pathlib import Path
import json
import sys
import tempfile
import unittest
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'script'))
from audit_plan import audit, expected_dm_to_stars
from audit_plan_split import audit_split


class AuditTest(unittest.TestCase):
    def test_split_audit_keeps_live_attempt_unaudited(self):
        root=Path(__file__).resolve().parents[1]/'output'
        with tempfile.TemporaryDirectory(dir=root,prefix='audit-split-') as tmp:
            path=Path(tmp)
            (path/'case.json').write_text('{}')
            (path/'manifest.json').write_text('{}')
            coverage=dict(cases={'case':dict(attempts=[
                dict(state='terminal',directory=str(path/'case')),
                dict(state='running',directory=str(path/'live'))])})
            result=dict(cases={'case':dict(configuration_verified=True)})
            with patch('audit_plan_split.collect',return_value=coverage), \
                 patch('audit_plan_split.audit_records',return_value=result) as check:
                output=audit_split([path])
                check.assert_called_once_with(path,[{}],{})
                self.assertEqual(output['audited_terminal_attempts'],1)
                self.assertFalse(output['scientific_completion_verified'])
                self.assertEqual(output['coverage'],coverage)

    def test_split_audit_propagates_configuration_failure(self):
        root=Path(__file__).resolve().parents[1]/'output'
        with tempfile.TemporaryDirectory(dir=root,prefix='audit-split-') as tmp:
            path=Path(tmp)
            (path/'case.json').write_text('{}')
            (path/'manifest.json').write_text('{}')
            coverage=dict(cases={'case':dict(attempts=[
                dict(state='terminal',directory=str(path/'case'))])})
            with patch('audit_plan_split.collect',return_value=coverage), \
                 patch('audit_plan_split.audit_records',side_effect=ValueError('bad settings')):
                with self.assertRaisesRegex(ValueError,'bad settings'):
                    audit_split([path])

    def test_primordial_trace_normalization(self):
        ini=dict(primordial_number_fraction=1e-6,binary_density_floor=1e-10)
        self.assertAlmostEqual(expected_dm_to_stars(dict(dm=0,model=1),ini)/1e-16,
                               (1-1e-6)/(1+1e-6),places=15)
        self.assertEqual(expected_dm_to_stars(dict(dm=1,model=1),ini),1)

    def test_incomplete_plan_is_not_accepted(self):
        root=Path(__file__).resolve().parents[1]/'output'
        with tempfile.TemporaryDirectory(dir=root,prefix='audit-test-') as tmp:
            path=Path(tmp)
            (path/'manifest.json').write_text(json.dumps(dict(cases=[])))
            with self.assertRaisesRegex(ValueError,'complete 58-case'):
                audit(path)


if __name__=='__main__':unittest.main()
