import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'pipeline' / 'scripts'))
from sample_names import safe


class SampleNameTests(unittest.TestCase):
    def test_custom_characters_use_canonical_sanitizer(self):
        self.assertEqual(safe('CD4+ T cells'), 'CD4_T_cells')

    def test_collapsed_and_trimmed_underscores(self):
        self.assertEqual(safe(' /Treatment/ '), 'Treatment')


if __name__ == '__main__':
    unittest.main()
