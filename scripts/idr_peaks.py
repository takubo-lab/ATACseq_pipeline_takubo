"""Step 2 for IDR mode. Keep pooled coordinates independent of group labels."""
import csv
import hashlib
import itertools
import json
import math
import os
import shlex
import subprocess
import sys
from bisect import bisect_left
from collections import defaultdict
from datetime import datetime
from pathlib import Path


def event(step, kind, key, value):
    log = Path(os.environ["PIPELINE_RUN_DIR"]) / "events.tsv"
    with log.open("a", encoding="utf-8") as stream:
        fields = [datetime.now().astimezone().isoformat(timespec="seconds"), step, kind, key, value]
        print(*(str(v).replace("\t", " ").replace("\n", " ") for v in fields), sep="\t", file=stream)


def run(command, output):
    event("2a", "command", command[0], shlex.join(list(map(str, command))))
    subprocess.run(command, check=True)
    if not output.is_file() or not output.stat().st_size:
        raise ValueError(f"空の解析結果です。入力とツールのログを確認してください: {output}")


def samples(path):
    groups = defaultdict(list)
    seen = set()
    with path.open(encoding="utf-8-sig") as stream:
        rows = csv.reader((s for s in stream if s.strip() and not s.startswith("#")), delimiter="\t", quoting=csv.QUOTE_NONE)
        if next(rows, []) != ["sample_name", "group"]:
            raise ValueError("samples.tsv のヘッダーは sample_name, group のタブ区切りです")
        for name, group in rows:
            if name in {"chr", "start", "end", "width", "strand"} or name in seen or not all(x and not any(c in x for c in '/,"#') and not any(c.isspace() for c in x)
                                       and x not in {".", ".."} for x in (name, group)):
                raise ValueError(f"重複または不正なサンプル・グループ名: {name}, {group}")
            seen.add(name)
            groups[group].append(name)
    if not groups:
        raise ValueError("No samples")
    return dict(groups)


def call_peaks(raw, groups, bams, options, idr, pairs):
    def macs(names, prefix):
        out = raw / (prefix + "_peaks.narrowPeak")
        run(["macs3", "callpeak", *options, "-t", *(bams[s] for s in names),
             "--outdir", raw, "-n", prefix], out)
        return out

    macs(sorted(bams), "pooled")
    for i, (group, names) in enumerate(groups.items()):
        if len(names) < 2:
            event("2a", "warning", group, "生物学的反復が1件のため IDR 評価不可。全体の解析には使用")
            continue
        oracle = macs(names, f"group{i}")
        peaks = {s: macs([s], f"sample_{s}") for s in names}
        for g, a, b, out in pairs:
            if group != g:
                continue
            run([idr, "--samples", peaks[a], peaks[b], "--peak-list", oracle,
                 "--input-file-type", "narrowPeak", "--rank", "p.value",
                 "--random-seed", "0", "--output-file", out], out)
            event("2a", "result", f"{group} · {a} / {b}", out.name)


def summit(row):
    offset = int(row[9])
    if offset < 0 or int(row[1]) + offset >= int(row[2]):
        raise ValueError(f"Invalid narrowPeak summit: {row[:3]}")
    return row[0], int(row[1]) + offset


def read_peaks(path):
    with path.open() as stream:
        for row in csv.reader(stream, delimiter="\t"):
            if row and not row[0].startswith("#"):
                yield row


def nearest(ordered, pos, hw):
    i = bisect_left(ordered, pos)
    choices = ordered[max(0, i - 1):i + 1]
    if choices:
        best = min(choices, key=lambda p: (abs(p - pos), p))
        if abs(best - pos) < hw:
            return best
    return None


def build_candidates(root, raw, pairs, bam, hw, blacklist, chromosomes):
    if hw <= 0:
        raise ValueError("SUMMIT_HALFWIDTH must be positive")
    sizes = {}
    for line in subprocess.check_output(["samtools", "idxstats", bam], text=True).splitlines():
        chrom, size, *_ = line.split("\t")
        if chrom in chromosomes:
            sizes[chrom] = int(size)
    # Reject entire windows overlapping blacklist, including records starting at 0.
    blocked = defaultdict(list)
    for row in read_peaks(blacklist):
        blocked[row[0]].append((int(row[1]), int(row[2])))
    intervals = {}
    for chrom, regions in blocked.items():
        regions.sort()
        intervals[chrom] = ([a for a, _ in regions],
                            list(itertools.accumulate((b for _, b in regions), max)))

    def valid(chrom, pos):
        if pos < hw or pos + hw > sizes.get(chrom, 0):
            return False
        starts, ends = intervals.get(chrom, ([], []))
        idx = bisect_left(starts, pos + hw)
        return idx == 0 or ends[idx - 1] <= pos - hw

    pooled = defaultdict(list)
    for row in read_peaks(raw / "pooled_peaks.narrowPeak"):
        chrom, pos = summit(row)
        if valid(chrom, pos):
            pooled[chrom].append(pos)
    for chrom in pooled:
        pooled[chrom] = sorted(set(pooled[chrom]))
    # Never move a pooled summit. Add group-only anchors in genomic order;
    # use the nearest anchor within half-width, avoiding chained interval merges.
    additional = defaultdict(set)
    for _, _, _, path in pairs:
        for row in read_peaks(path):
            chrom, pos = summit(row)
            if valid(chrom, pos) and nearest(pooled[chrom], pos, hw) is None:
                additional[chrom].add(pos)
    novel = defaultdict(list)
    for chrom, positions in additional.items():
        for pos in sorted(positions):
            if not novel[chrom] or pos - novel[chrom][-1] >= hw:
                novel[chrom].append(pos)

    indices = {}
    with (root / "candidates.bed").open("w") as bed:
        for chrom in sizes:
            original = set(pooled[chrom])
            for pos in sorted(original.union(novel[chrom])):
                indices[chrom, pos] = len(indices) + 1
                print(chrom, pos - hw, pos + hw, int(pos in original), sep="\t", file=bed)
    if not indices:
        raise ValueError("ブラックリスト・染色体フィルタ後の候補がありません")
    event("2b", "result", "全体の候補数", sum(map(len, pooled.values())))
    event("2b", "result", "群別から追加した候補数（IDR 判定前）", sum(map(len, novel.values())))
    with (root / "idr_support.tsv").open("w") as support:
        print("peak_id\tgroup_id\tpair_id\tneg_log10_global_idr", file=support)
        for number, (group, _, _, path) in enumerate(pairs, 1):
            best = {}
            for row in read_peaks(path):
                chrom, pos = summit(row)
                score = float(row[11])  # IDR column 12 is -log10(global IDR).
                if not math.isfinite(score) or score < 0:
                    raise ValueError(f"Invalid global IDR score in {path}")
                if not valid(chrom, pos):
                    continue
                center = nearest(pooled[chrom], pos, hw)
                if center is None:
                    center = nearest(novel[chrom], pos, hw)
                key = indices[chrom, center]
                best[key] = max(score, best.get(key, 0))
            for key, score in best.items():
                print(key, group, number, score, sep="\t", file=support)


def main(options):
    env = os.environ
    root = Path(env["PIPELINE_PEAK_DIR"])
    marker = root / "step2.tsv"
    marker.unlink(missing_ok=True)
    raw = root / "calls"
    raw.mkdir(parents=True, exist_ok=True)
    groups = samples(Path(env["PIPELINE_SAMPLES"]))
    bams = {s: Path(env["PIPELINE_BAM_DIR"]) / f"{s}.noDup.noMT.filt.sorted.bam"
            for names in groups.values() for s in names}
    pairs = [(g, a, b) for g, names in groups.items() for a, b in itertools.combinations(names, 2)]
    pairs = [(g, a, b, raw / f"pair{i}.idr") for i, (g, a, b) in enumerate(pairs, 1)]
    resume = env["PIPELINE_FROM_SUBSTEP"] == "b"
    manifest = raw / "inputs.json"
    inputs = dict(groups=list(groups.items()), macs=options,
                  files=[(str(p), p.stat().st_size, p.stat().st_mtime_ns) for p in bams.values()])
    signature = json.dumps(inputs, ensure_ascii=False, indent=2)
    complete = (manifest.is_file() and manifest.read_text() == signature
                and all(p.is_file() and p.stat().st_size for p in
                        [raw / "pooled_peaks.narrowPeak", *(x[3] for x in pairs)]))
    if resume and not complete:
        raise ValueError("Step 2a の入力変更または結果不足。--steps 2 から再実行してください")
    if resume or (complete and env["PIPELINE_FORCE"] != "true" and "-c" not in options):
        event("2a", "reuse", "MACS3 / IDR", manifest)
    else:
        manifest.unlink(missing_ok=True)
        call_peaks(raw, groups, bams, options, env["PIPELINE_IDR_BIN"], pairs)
        manifest.write_text(signature)
    with (root / "idr_pairs.tsv").open("w") as stream:
        print("pair_id\tgroup_id\tsample_1\tsample_2\tfile", file=stream)
        for i, (g, a, b, path) in enumerate(pairs, 1):
            print(i, g, a, b, path.name, sep="\t", file=stream)
    build_candidates(root, raw, pairs, next(iter(bams.values())), int(env["PIPELINE_HALFWIDTH"]),
                     Path(env["PIPELINE_BLACKLIST"]), env["PIPELINE_CHROMS"].split(","))
    files = [Path(env["PIPELINE_SAMPLES"]), Path(env["PIPELINE_BLACKLIST"]),
             root / "candidates.bed", root / "idr_support.tsv", root / "idr_pairs.tsv"]
    with marker.open("w") as stream:
        for path in files:
            digest = hashlib.md5()
            with path.open("rb") as source:
                for chunk in iter(lambda: source.read(1024 * 1024), b""):
                    digest.update(chunk)
            print(path.name, digest.hexdigest(), sep="\t", file=stream)
        for key in ("PIPELINE_HALFWIDTH", "PIPELINE_CHROMS"):
            print(key, env[key], sep="\t", file=stream)


if __name__ == "__main__":
    main(sys.argv[1:])
