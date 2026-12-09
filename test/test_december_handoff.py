"""Keep the public campaign handoff independent of the original VPS layout."""
from pathlib import Path
import re
import unittest


class DecemberHandoff(unittest.TestCase):
    def test_report_inputs_are_reproducible_output_paths(self):
        root = Path(__file__).resolve().parents[1]
        report = (root / 'docs/plan-20261203.tex').read_text()
        paths = re.findall(r'\\(?:input|includegraphics)(?:\[[^]]*\])?\{([^}]+)\}', report)
        self.assertEqual(len(paths), 12)
        for path in paths:
            self.assertTrue(path.startswith('output/december500/'), path)
            self.assertNotIn('..', Path(path).parts)
        self.assertNotIn('/root/', report)
        self.assertNotIn('Experiments/', report)

    def test_readme_links_handoff_and_report(self):
        root = Path(__file__).resolve().parents[1]
        readme = (root / 'README.md').read_text()
        for name in ('docs/campaign-20261203.md', 'docs/plan-20261203.tex'):
            self.assertIn(name, readme)
            self.assertTrue((root / name).is_file())
