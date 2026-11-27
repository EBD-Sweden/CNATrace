#!/usr/bin/env python3
"""The two genome resolutions must agree.

`cnatrace report` computes a render model in Rust and hands it to
generate_report.py. The script also keeps its own resolution, used when it is run
standalone with no `--model`. That is two implementations of the same decisions —
assembly, which sequences are chromosomes, their order, which are sex chromosomes —
and the whole point of the render model is that they cannot drift apart.

Nothing else enforces it, so this does: render the same profile both ways and
require the reports to match.

Skipped when the release binary or Plotly is missing, since it needs both.
"""
import json
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
# CI runs `cargo test`, which builds the debug binary; a local release build is
# preferred when present. Without either the test skips rather than passing hollowly.
BINARY = next(
    (p for p in (ROOT / "target" / "release" / "cnatrace",
                 ROOT / "target" / "debug" / "cnatrace") if p.exists()),
    ROOT / "target" / "release" / "cnatrace",
)
SCRIPT = ROOT / "viewer" / "generate_report.py"

# mm10, enough of it to exercise ordering, a sex chromosome and a scaffold.
CHROM_LENGTHS = {
    "chr1": 195471971, "chr2": 182113224, "chr19": 61431566,
    "chrX": 171031299, "chrY": 91744698, "chrM": 16299,
    "chrGL456210.1": 169725,
}

SEGMENTS = [
    ("chr1", 0, 100_000_000, 0.0, 2),
    ("chr1", 100_000_000, 195471971, 1.0, 4),
    ("chr2", 0, 182113224, 0.0, 2),
    ("chr19", 0, 61431566, -1.0, 1),
    ("chrX", 0, 171031299, -1.0, 1),
    ("chrY", 0, 91744698, -5.0, 0),
]


def comparable(html):
    """The report with the parts that legitimately differ by invocation removed.

    Two of them: the bundled plotly.js (15 MB, identical either way), and the
    cnatrace version row — `cnatrace report` passes CNATRACE_VERSION so the report can
    name the build that rendered it, and a standalone run has no build to name. That
    is metadata about how the script was called, not a genome decision.
    """
    html = re.sub(r"<script.*?</script>", "<!--script-->", html, flags=re.S)
    return re.sub(r'<tr><td class="ml">CNATrace version</td>.*?</tr>', "", html, flags=re.S)


class ModelAndFallbackAgree(unittest.TestCase):
    def setUp(self):
        if not BINARY.exists():
            self.skipTest(f"{BINARY} not built")
        try:
            import plotly  # noqa: F401
        except ImportError:
            self.skipTest("plotly not importable")
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)

        rows = ["chrom\tstart\tend\tlog2_ratio\tcn_state"]
        rows += [f"{c}\t{s}\t{e}\t{l}\t{cn}" for c, s, e, l, cn in SEGMENTS]
        (self.tmp / "S.cn_profile.tsv").write_text("\n".join(rows) + "\n")
        (self.tmp / "S.run_summary.json").write_text(json.dumps({
            "sample_id": "S", "reference": "mm10", "assay": "WGS",
            "bin_size": 50000, "method": "none", "n_segments": len(SEGMENTS),
            "chrom_lengths": CHROM_LENGTHS,
        }))

    def _render_via_binary(self):
        out = self.tmp / "via_binary.html"
        subprocess.run(
            [str(BINARY), "report", "--profile", str(self.tmp / "S.cn_profile.tsv"),
             "--output", str(out)],
            check=True, capture_output=True,
        )
        return out.read_text(errors="replace")

    def _render_standalone(self):
        out = self.tmp / "standalone.html"
        subprocess.run(
            [sys.executable, str(SCRIPT), str(self.tmp / "S.cn_profile.tsv"), str(out)],
            check=True, capture_output=True,
        )
        return out.read_text(errors="replace")

    def test_reports_are_identical(self):
        a, b = self._render_via_binary(), self._render_standalone()
        self.assertEqual(
            comparable(a), comparable(b),
            "the Rust render model and the Python fallback disagree — the two "
            "implementations of the genome logic have drifted apart",
        )

    def test_a_missing_bin_file_is_stated_not_silent(self):
        """A segment-only report looks complete; it must say what is absent.

        The bin scatter is how you judge whether a segment sits on tight data or on
        noise. Without cn_bins.tsv the report simply omits it, with no warning, no
        greyed legend entry — nothing but a smaller file.
        """
        with_bins = self.tmp / "S.cn_bins.tsv"
        with_bins.write_text(
            "chrom\tstart\tend\tlog2_ratio\n"
            + "".join(f"chr1\t{i*50000}\t{(i+1)*50000}\t0.0\n" for i in range(20))
        )
        self.assertNotIn("Bin-level detail not shown", self._render_via_binary(),
                         "the note must not appear when the bins are there")

        with_bins.unlink()
        html = self._render_via_binary()
        self.assertIn("Bin-level detail not shown", html)
        self.assertIn("S.cn_bins.tsv", html, "the note should name the file it looked for")

    def test_the_numbers_agree_specifically(self):
        # A failure above is a wall of HTML; these name what actually moved.
        a, b = self._render_via_binary(), self._render_standalone()
        for label, pattern in [
            ("genome row", r'Genome</td><td class="mv">(.*?)</td>'),
            ("CN distribution", r'title="([^"]*CN=2[^"]*)"'),
            ("sex-chromosome bucket", r'title="([^"]*CN&lt;2[^"]*)"'),
            ("uncalled", r'title="([^"]*[Uu]ncalled[^"]*)"'),
        ]:
            with self.subTest(part=label):
                self.assertEqual(
                    re.findall(pattern, comparable(a)),
                    re.findall(pattern, comparable(b)),
                    f"{label} differs between the model and the fallback",
                )


if __name__ == "__main__":
    unittest.main(verbosity=2)
