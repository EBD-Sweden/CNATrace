import importlib.util
import tempfile
import unittest
from pathlib import Path
from unittest import mock


MODULE_PATH = Path(__file__).resolve().parents[1] / "scripts" / "extract_counts.py"
spec = importlib.util.spec_from_file_location("extract_counts", MODULE_PATH)
extract_counts = importlib.util.module_from_spec(spec)
spec.loader.exec_module(extract_counts)


class ExtractCountsTests(unittest.TestCase):
    def test_detect_format(self):
        self.assertEqual(extract_counts.detect_format("a.bam"), "bam")
        self.assertEqual(extract_counts.detect_format("a.cool"), "cool")
        self.assertEqual(extract_counts.detect_format("a.mcool"), "cool")
        self.assertEqual(extract_counts.detect_format("a.hic"), "hic")

    def test_extract_hic_is_disabled_in_python(self):
        with self.assertRaises(SystemExit) as ctx:
            extract_counts.extract_hic("sample.hic", 50000, "counts.tsv")
        self.assertIn("Rust cnunify binary", str(ctx.exception))


if __name__ == "__main__":
    unittest.main()
