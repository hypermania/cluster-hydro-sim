import json
from pathlib import Path
import sys
import tempfile
import unittest
import fitz

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'script'))
from assemble_december import entries, assemble
from plan_december import cases


class AtlasTest(unittest.TestCase):
    def test_inventory_order_and_pdf_bookmarks(self):
        manifest = {'cases': cases()}
        summaries = {c['name']: dict(status='step_limit', last_time_trh=1.,
                     last_time_gyr=2., excluded_rows=3) for c in cases()}
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            pages = entries(root, manifest, summaries)
            self.assertEqual(len(pages), 37)
            self.assertEqual(len({p[3] for p in pages}), 37)
            labels = list(dict.fromkeys(p[0] for p in pages))
            self.assertEqual(labels, [f'{t}{m}' for t in range(1, 5) for m in 'abcd'])
            self.assertEqual(sum(p[0] == '1a' for p in pages), 4)
            for _, _, _, path in pages:
                path.parent.mkdir(exist_ok=True)
                with fitz.open() as pdf:
                    pdf.new_page(width=200, height=100).insert_text((10, 30), 'test plot')
                    pdf.save(path)
            (root/'manifest.json').write_text(json.dumps(manifest))
            (root/'plots/summary.json').write_text(json.dumps(summaries))
            output = root/'atlas.pdf'
            assemble(root, output)
            with fitz.open(output) as pdf:
                self.assertEqual(len(pdf), 38)
                headings = [row[1].split(':')[0] for row in pdf.get_toc() if row[0] == 1]
                self.assertEqual(headings[1:], labels)
                self.assertIn('Excluded nonadvancing-tail rows: 3', ' '.join(pdf[1].get_text().split()))
                self.assertIn('test plot', pdf[1].get_text())
            pages[-1][3].unlink()
            with self.assertRaises(FileNotFoundError):
                assemble(root, root/'incomplete.pdf')
            self.assertFalse((root/'incomplete.pdf').exists())
