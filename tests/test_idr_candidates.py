"""Exercise Step 2b without a genome or external executables."""
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from idr_peaks import build_candidates, samples


def row(pos, score=0):
    # Column 11 is deliberately different from global IDR in column 12.
    return f"chr1\t{pos-5}\t{pos+5}\t.\t0\t.\t10\t5\t3\t5\t9\t{score}\n"


class CandidateTests(unittest.TestCase):
    def test_pooled_and_extra_summits(self):
        with tempfile.TemporaryDirectory() as work, patch.dict(os.environ, PIPELINE_RUN_DIR=work):
            root = Path(work)
            raw = root / "calls"
            raw.mkdir()
            (raw / "pooled_peaks.narrowPeak").write_text(row(100) * 2 + row(700) + row(995))
            blacklist = root / "mask.bed"
            blacklist.write_text("chr1\t691\t693\n")
            pair = raw / "pair1.idr"
            pair.write_text(row(102, 1) + row(105, 2) + row(500, 3) + row(509, 2)
                            + row(510, 1) + row(700, 8) + row(5, 6))
            with patch("subprocess.check_output", return_value="chr1\t1000\t20\t0\n"):
                build_candidates(root, raw, [("A", "a1", "a2", pair)], "a.bam", 10, blacklist, ["chr1"])
            self.assertEqual((root / "candidates.bed").read_text().splitlines(), [
                "chr1\t90\t110\t1", "chr1\t490\t510\t0", "chr1\t500\t520\t0"])
            self.assertEqual((root / "idr_support.tsv").read_text().splitlines()[1:], [
                "1\tA\t1\t2.0", "2\tA\t1\t3.0", "3\tA\t1\t2.0"])

    def test_sample_identity(self):
        with tempfile.TemporaryDirectory() as work:
            sheet = Path(work) / "samples.tsv"
            sheet.write_text("sample_name\tgroup\n001\t02\n002\t02\n")
            self.assertEqual(samples(sheet), {"02": ["001", "002"]})
            sheet.write_text("sample_name\tgroup\n001\t02\n001\t03\n")
            with self.assertRaises(ValueError):
                samples(sheet)


if __name__ == "__main__":
    unittest.main()
