"""Small deterministic paired-end fixture for testing run logs (no real data)."""
import random
import subprocess
import sys
from pathlib import Path

project = Path(sys.argv[1])
bam_dir = project / "BAM"
peak_dir = project / "Peak_nomodel"
bam_dir.mkdir()
peak_dir.mkdir()
rng = random.Random(45)
positions = range(1000, 201000, 1000)
(peak_dir / "Peak_250bp_noBL.bed").write_text(
    "".join(f"chr1\t{x}\t{x + 250}\n" for x in positions))
(project / "empty-regions.bed").write_text("chr1\t900001\t900100\n")
with (project / "samples.tsv").open("a") as sheet:
    for group in ("A", "B"):
        for rep in range(1, 4):
            sample = f"test_{group}{rep}"
            sheet.write(f"{sample}\t{group}\n")
            bam = bam_dir / f"{sample}.noDup.noMT.filt.sorted.bam"
            with subprocess.Popen(["samtools", "sort", "-o", bam, "-"],
                                  stdin=subprocess.PIPE, text=True) as sort:
                sam = sort.stdin
                sam.write("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000000\n")
                for i, pos in enumerate(positions):
                    n = max(0, int(rng.gauss(i % 28, 3)))
                    if group == "B" and i < 8:
                        n += 35
                    for j in range(n):
                        for flag, offset, mate, size in [(99, 0, 90, 120), (147, 90, 0, -120)]:
                            sam.write(f"{sample}_f{i}_{j}\t{flag}\tchr1\t{pos+j+offset}\t60\t30M\t=\t"
                                      f"{pos+j+mate}\t{size}\t{'A'*30}\t{'I'*30}\n")
                sam.close()
                assert sort.wait() == 0
            subprocess.run(["samtools", "index", bam], check=True)
