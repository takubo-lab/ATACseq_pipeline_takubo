"""Check the actual tracks against Step 3 counts and an independent CPM track."""
import csv
import math
import subprocess
import sys
import tempfile
from pathlib import Path

import pyBigWig


project = Path(sys.argv[1])
idr = sys.argv[2] == "idr"
suffix = "idr" if idr else ""
peaks = project / "Peak_nomodel" / suffix
tracks = project / "bw_for_deeptools" / suffix
blacklist = project / "empty-regions.bed"


def rows(path):
    with path.open() as source:
        return list(csv.DictReader((line for line in source if not line.startswith("#")), delimiter="\t"))


samples = rows(project / "samples.tsv")
factors = rows(peaks / "sample_scale_factors.tsv")
groups = list(dict.fromkeys(s["group"] for s in samples))
group_factors = rows(peaks / "scale_factors.tsv")
assert [g["group"] for g in group_factors] == groups
assert float(group_factors[0]["scale_factor"]) == 1
assert [s["sample_name"] for s in factors] == [s["sample_name"] for s in samples]
assert {p.stem for p in tracks.glob("*.bw")} == set(groups)
assert {p.stem for p in (tracks / "samples").glob("*.bw")} == {s["sample_name"] for s in samples}
counts = rows(peaks / ("Master_counts.tsv" if idr else "PeakCounts_th0.txt"))
with tempfile.TemporaryDirectory() as tmp:
    filtered = Path(tmp) / "filtered.bam"
    base = Path(tmp) / "plain.bw"
    for sample, row in zip(samples, factors):
        name = sample["sample_name"]
        bam = project / "BAM" / (name + ".noDup.noMT.filt.sorted.bam")
        assert row["group"] == sample["group"] and row["reference_group"] == groups[0]
        assert int(row["peak_count"]) == sum(int(p[name]) for p in counts)
        with filtered.open("wb") as out:
            subprocess.run(["bedtools", "intersect", "-v", "-a", bam, "-b", blacklist], stdout=out, check=True)
        total = int(subprocess.check_output(["samtools", "view", "-c", filtered]))
        assert int(row["total_reads"]) == total
        assert math.isclose(float(row["peak_cpm"]), int(row["peak_count"]) * 1e6 / total)
        factor = float(row["scale_factor"])
        bw = tracks / "samples" / (name + ".bw")
        with pyBigWig.open(str(bw)) as actual:
            assert actual.chroms()["chr1"] == 1000000
            if abs(factor - 1) < 0.01 or base.exists():
                continue
            subprocess.run(["samtools", "index", filtered], check=True)
            subprocess.run(["bamCoverage", "-b", filtered, "-o", base, "--normalizeUsing", "CPM",
                            "--ignoreDuplicates", "--centerReads", "--binSize", "25",
                            "--blackListFileName", blacklist], check=True, stderr=subprocess.DEVNULL)
            with pyBigWig.open(str(base)) as plain:
                observed = actual.intervals("chr1")
                expected = plain.intervals("chr1")
                assert len(observed) == len(expected) and any(v > 0 for _, _, v in observed)
                for (a, b, v), (x, y, w) in zip(observed, expected):
                    assert (a, b) == (x, y) and math.isclose(v, w * factor, rel_tol=2e-5)
    assert base.exists(), "Need at least one non-unit factor"

for group in group_factors:
    members = [s for s in factors if s["group"] == group["group"]]
    cpm = sum(int(s["peak_count"]) for s in members) * 1e6 / sum(int(s["total_reads"]) for s in members)
    if group["group"] == groups[0]:
        reference = cpm
    assert abs(float(group["scale_factor"]) - reference / cpm) <= 5.01e-7
    for row in members:
        assert math.isclose(float(row["reference_peak_cpm"]), reference)
        assert abs(float(row["scale_factor"]) - reference / float(row["peak_cpm"])) <= 5.01e-7
print("Verified group and sample factors, counts, paths and scaled bigWig bins.")
