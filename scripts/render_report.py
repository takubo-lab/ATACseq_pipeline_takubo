"""Render one run's recorded events without reading current project outputs."""
import base64
import csv
import sys
from collections import Counter
from datetime import datetime
from html import escape
from pathlib import Path

STATUS = {"complete": "完了", "failed": "失敗", "paused": "一時停止"}
KINDS = {"result": "結果", "skip": "スキップ", "reuse": "再利用", "warning": "注意"}


def read_tsv(path):
    if not path.exists():
        return []
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t", quoting=csv.QUOTE_NONE))


def table(headers, rows, css_class=""):
    head = "".join(f"<th>{escape(h)}</th>" for h in headers)
    body = "".join("<tr>" + "".join(f"<td>{escape(str(v))}</td>" for v in row)
                   + "</tr>" for row in rows)
    return f'<div class="scroll {css_class}"><table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>'


def fold(title, content):
    return f"<details><summary>{escape(title)}</summary>{content}</details>"


def timing(start, end):
    seconds = int((datetime.fromisoformat(end) - datetime.fromisoformat(start)).total_seconds())
    return f"{seconds // 3600:02}:{seconds // 60 % 60:02}:{seconds % 60:02}"


def filter_table(path):
    rows = read_tsv(path)
    if not rows:
        return ""
    comparison = table(
        ["設定", "min.count", "CPM 下限", "通過", "除外", "通過率"],
        [("主解析" if r["primary"] == "TRUE" else "参考", r["min_count"],
          f'{float(r["cpm_cutoff"]):.5g}', f'{int(r["retained"]):,}', f'{int(r["removed"]):,}',
          f'{int(r["retained"]) / int(r["input"]):.1%}') for r in rows], "sensitivity")
    return ('<h3>低カウント除外の感度分析</h3>' + comparison +
            '<p>同じ入力での比較です。参考値はピーク数の集計にのみ使います。'
            ' <a href="filter_sensitivity.tsv">TSV を開く</a></p>')


def upset(groups, intersections):
    """Bars show exclusive membership, e.g. A+B excludes peaks also passing C."""
    if not intersections:
        return "<p>群別 IDR を通過した領域はありません。</p>"
    rows = intersections[:20]
    labels = [r["group"] for r in groups if int(r["pairs"])]
    margin = max(105, max(len(g) for g in labels) * 15 + 16)
    width = max(400, margin + 56 * len(rows))
    height = 165 + len(labels) * 26
    maximum = max(int(r["peaks"]) for r in rows)
    plot = [f'<div class="scroll"><svg width="{width}" height="{height}" role="img" '
            'aria-label="IDR 通過ピークの群別共有数" font-size="13" fill="#19364b">']
    for i, label in enumerate(labels):
        y = 159 + 26 * i
        plot.append(f'<text x="{margin-8}" y="{y+4}" text-anchor="end">{escape(label)}</text>')
    for j, row in enumerate(rows):
        shared = set(row["idr_groups"].split(","))
        n = int(row["peaks"])
        x = margin + 28 + 56 * j
        bar = max(1, round(105 * n / maximum))
        plot.append(f'<rect x="{x-17}" y="{135-bar}" width="34" height="{bar}" fill="#137d75"/>'
                    f'<text x="{x}" y="{128-bar}" text-anchor="middle">{n:,}</text>')
        ys = [159 + 26 * i for i, label in enumerate(labels) if label in shared]
        plot.append(f'<path d="M{x} {min(ys)} V{max(ys)}" stroke="#153952" stroke-width="2"/>')
        for i, label in enumerate(labels):
            color = "#153952" if label in shared else "#dbe6ed"
            plot.append(f'<circle cx="{x}" cy="{159+26*i}" r="5" fill="{color}"/>')
    return "".join(plot) + "</svg></div>"


def idr_report(directory):
    groups = read_tsv(directory / "idr_groups.tsv")
    sensitivity = read_tsv(directory / "idr_sensitivity.tsv")
    if not groups or not sensitivity:
        return ""
    out = ['<h3>群別の再現性と採用理由</h3>',
           table(["群", "全ペア", "必要ペア", "IDR 通過", "背景基準外から追加"],
                 [(r["group"], r["pairs"], r["required"], r["passed"], r["rescued"]) for r in groups]),
           "<p>同じ領域が複数群で通過することがあります。NA は反復不足です。</p>",
           '<h3>IDR 閾値の感度分析</h3>',
           table(["設定", "Global IDR", "通過", "IDR で追加", "Master 合計"],
                 [("主解析" if r["primary"] == "TRUE" else "参考", r["idr"], r["idr_pass"],
                   r["rescued"], r["master"]) for r in sensitivity]),
           '<p>Master は背景基準または群別 IDR で採用します。DAR の候補は全サンプルの MACS3 のみで決めます。</p>',
           '<h3>群別の共有状況（UpSet）</h3>',
           '<p>濃い点で示した群だけで IDR を通過した領域数です。多い順に最大 20 通りを表示します。</p>',
           upset(groups, read_tsv(directory / "idr_intersections.tsv"))]
    img = directory / "background.png"
    if img.is_file():
        data = base64.b64encode(img.read_bytes()).decode("ascii")
        out.append(f'<details><summary>背景比の分布</summary><img alt="背景比" src="data:image/png;base64,{data}"></details>')
    links = [("peak_qc", "全候補の採用理由"), ("idr_pairs", "比較ペア"), ("idr_groups", "群別集計"),
             ("idr_sensitivity", "感度分析"), ("idr_intersections", "全組み合わせ")]
    out.append("<nav>" + "".join(f'<a href="{name}.tsv">{label} TSV</a>' for name, label in links
                                 if (directory / f"{name}.tsv").exists()) + "</nav>")
    return "".join(out)


def bigwig_report(directory):
    rows = read_tsv(directory / "sample_scale_factors.tsv")
    if not rows:
        return ""
    reference = escape(rows[0]["reference_group"])
    heading = f"<h3>サンプル別 bigWig の補正係数</h3><p>基準群 <b>{reference}</b> のピーク CPM を各サンプルのピーク CPM で割り、通常の CPM に掛けます。</p>"
    stats = table(["サンプル", "群", "ピーク内カウント", "総リード数", "ピーク CPM", "補正係数"],
                  [(r["sample_name"], r["group"], f'{float(r["peak_count"]):,.0f}',
                    f'{float(r["total_reads"]):,.0f}', f'{float(r["peak_cpm"]):,.2f}',
                    r["scale_factor"]) for r in rows])
    return (heading + stats +
            '<p><a href="sample_scale_factors.tsv">個別の係数 TSV</a>　'
            '<a href="scale_factors.tsv">群別の係数 TSV</a></p>')


def render_step(directory, step, events):
    rows = [r for r in events if r["step"].startswith(step)]
    start = rows[0]
    end = rows[-1] if rows[-1]["kind"] == "end" else events[-1]
    state = STATUS.get(end["name"], "中断")
    label = step + start["value"]
    params = [(r["step"], r["name"], r["value"] or "（空欄）") for r in rows if r["kind"] == "param"]
    commands = [(r["step"], r["value"]) for r in rows if r["kind"] == "command"]
    results = [(r["step"], KINDS[r["kind"]], r["name"], r["value"])
               for r in rows if r["kind"] in KINDS]
    html = [f'<section id="step{escape(step)}"><h2><span>{escape(label)}</span> {escape(start["name"])}</h2>',
            f'<p>{state}　{start["time"][11:19]} – {end["time"][11:19]}　'
            f'所要 {timing(start["time"], end["time"])}　終了コード {escape(end["value"])}</p>']
    if step == "4":
        html.append(bigwig_report(directory))
    if results:
        html.append(table(["工程", "区分", "項目", "内容"], results))
    if step == "3":
        html.append(idr_report(directory))
    if step == "5":
        html.append(filter_table(directory / "filter_sensitivity.tsv"))
    if params:
        html.append(table(["工程", "パラメータ", "設定値"], params, "parameters"))
    hist = directory / "Histogram_peaks.png"
    if step == "3" and hist.is_file():
        data = base64.b64encode(hist.read_bytes()).decode("ascii")
        html.append(f'<details {"open" if state == "一時停止" else ""}><summary>aveLogCPM の分布</summary>'
                    f'<img alt="aveLogCPM ヒストグラム" src="data:image/png;base64,{data}"></details>')
    if commands:
        html.append(fold(f"実行コマンドと引数（{len(commands)} 件）", table(["工程", "コマンド"], commands)))
    return "".join(html) + "</section>"


def render(directory):
    events = read_tsv(directory / "events.tsv")
    first, last = events[0], events[-1]
    meta = {r["name"]: r["value"] for r in events if r["kind"] == "meta"}
    params = {r["name"]: r["value"] for r in events if r["step"] == "0" and r["kind"] == "param"}
    steps = [r["step"] for r in events if r["kind"] == "start" and r["step"] != "0"]
    samples = read_tsv(directory / "samples.tsv")
    groups = Counter(r.get("group") for r in samples)
    counts = Counter(r["kind"] for r in events)
    status = last["name"] if last["name"] in STATUS else "failed"
    project = escape(Path(meta["プロジェクト"]).name)
    css = Path(__file__).with_name("report.css").read_text(encoding="utf-8")
    html = [f"""<!doctype html><html lang="ja"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>{project} | ATAC-seq 実行記録</title><style>{css}</style>
<body><header><div>ATAC-seq　/　実行記録　　{escape(meta["パイプライン"])}</div>
<h1>{project} <strong class="{status}">{STATUS[status]}</strong></h1>
<div>{escape(first["time"].replace('T', ' '))}　→　{escape(last["time"].replace('T', ' '))}
　所要 {timing(first["time"], last["time"])}　終了コード {escape(last["value"])}</div></header>
<main><section><h2>実行概要</h2>"""]
    if status == "paused":
        html.append("<p>Step 3a まで終了しました。PEAK_LOGCPM_THRESHOLD を設定後、--from 3b で再開できます。</p>")
    if status == "failed":
        html.append("<p>処理を中断しました。詳細ログで失敗した処理を確認してください。</p>")
    html.append("<nav>" + "".join(f'<a href="#step{escape(s)}">Step {escape(s)}</a>' for s in steps) +
                f'<a href="../{escape(meta["ログ"])}">詳細ログ</a>'
                '<a href="events.tsv">記録 TSV</a><a href="provenance.yml">環境・バージョン</a></nav>')
    html.append(f'<pre>{escape(first["value"])}</pre>')
    html.append(table(["ピーク選択", "ゲノム", "サンプル数", "グループ数", "スレッド", "--force"],
                      [(params.get("PEAK_MODE", "legacy"), params["GENOME"], len(samples), len(groups), params["THREADS"], params["FORCE"])]))
    if counts["skip"] or counts["reuse"] or counts["warning"]:
        html.append(f'<p>再利用 {counts["reuse"]} 件　スキップ {counts["skip"]} 件　'
                    f'注意 {counts["warning"]} 件　詳細は各工程の記録を参照してください。</p>')
    if samples:
        html.append(fold("サンプルとグループ", table(["グループ", "件数", "サンプル名"],
                         [(g, n, ", ".join(r.get("sample_name", "") for r in samples if r.get("group") == g))
                          for g, n in groups.items()])))
    html.append(fold("入力・環境・ファイルの照合", table(["項目", "値"], list(meta.items()) + list(params.items()))))
    software = [(r["name"], r["value"]) for r in events if r["kind"] == "software"]
    if software:
        html.append(fold("ソフトウェアのバージョン", table(["ツール", "検出バージョン"], software)))
    html.append("</section>")
    for step in steps:
        html.append(render_step(directory, step, events))
    html.append("</main></body></html>")
    (directory / "report.html").write_text("".join(html), encoding="utf-8")


if __name__ == "__main__":
    render(Path(sys.argv[1]))
