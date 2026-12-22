# ATAC-seq Pipeline (Takubo Lab)

ペアエンド ATAC-seq データの全工程を自動化するパイプラインです。  
Trim → Align → Peak Call → Peak Count → Scale/BigWig → DAR → HOMER → PCA → peak-set enrichment の順に実行します。

**v1.2.0** では [群別とサンプル別の bigWig](#群別とサンプル別の-bigwig) を共通のピーク集合で補正して保存します。従来方式と群別 IDR を起動時に選べます。[選択方法](#ピークの選択方法)・[実行ログ](#実行ログの読み方)・[変更履歴](CHANGELOG.md)

## パイプライン概要

| Step | Script | 内容 |
|------|--------|------|
| 1 | `scripts/01_mapping.sh` | trim_galore → bowtie2 → picard (トリミング・アライメント・重複除去) |
| 2 | `scripts/02_peakcall.sh` | MACS3 → 250bp 固定長ピーク |
| 3 | `scripts/03_peak_counts.R` | csaw カウント → 閾値フィルタ |
| 4 | `scripts/04_scale_deeptools.sh` | BAM マージ → ピーク補正 → 群別・サンプル別 bigWig |
| 5 | `scripts/05_DAR_edgeR.R` | DAR 検出 (edgeR LRT) |
| 6 | `scripts/06_HOMER.sh` | HOMER モチーフ解析 |
| 7 | `scripts/07_PCA_plots.R` | PCA・相関ヒートマップ・Venn 図 |
| 8 | `scripts/08_peakset_enrichment.sh` | 外部 accessibility site set の正規化と peak-set enrichment |

## クイックスタート

### 1. セットアップ

```bash
# リポジトリをクローン
git clone https://github.com/takubo-lab/ATACseq_pipeline_takubo.git
cd ATACseq_pipeline_takubo

# 環境を一括セットアップ (Conda/Mamba)
bash setup_env.sh
conda activate atacseq_takubo
```

> **WSL (Windows) の場合も同じ手順で動作します。** Conda未導入の場合は `setup_env.sh` が Miniforge を自動インストールします。

群別 IDR を使う場合は [IDR 用の環境](#idr-用の環境を一度だけ作る) も作成します。

### 2-A. プロジェクト初期化（推奨）

パイプラインコードとデータを分離して管理する方法:

```bash
# 新しいプロジェクトを初期化
bash init_project.sh /path/to/my_project hg38

# サンプル情報を編集
vim /path/to/my_project/samples.tsv

# FASTQファイルを配置
cp *.fq.gz /path/to/my_project/fastq/

# パイプライン実行
bash run_pipeline.sh --config /path/to/my_project/config.sh
```

### 2-B. 直接実行（シンプル）

パイプラインディレクトリ内で直接解析する方法:

**`config.sh`** — ゲノム、パス、パラメータを設定:
```bash
GENOME="hg38"              # "hg38" or "mm10"
GENOME_SIZE_MACS="hs"      # "hs" or "mm"
```

**`samples.tsv`** — サンプル情報を記載:
```
sample_name	group
Old-Mock-1	Old_Mock
Old-Mock-2	Old_Mock
Young-Ctrl-1	Young_Ctrl
```

### 3. FASTQファイルを配置

```bash
# fastq/ ディレクトリにfq.gzファイルを配置
# ファイル名: {sample_name}_{lane}_{1,2}.fq.gz
#         or: {sample_name}_R{1,2}_{anything}.fastq.gz
```

### 4. パイプライン実行

```bash
# 全ステップ実行
bash run_pipeline.sh

# 特定のステップから開始
bash run_pipeline.sh --from 4

# 特定のステップのみ実行
bash run_pipeline.sh --steps 5,6,7,8

# substep 指定
bash run_pipeline.sh --from 4b

# プロジェクト指定で実行
bash run_pipeline.sh --config /path/to/my_project/config.sh

# 既存出力を無視して強制再実行
bash run_pipeline.sh --force --from 2a

# バージョン表示
bash run_pipeline.sh --version
```

---

## ピークの選択方法

新規プロジェクトでは起動時に `1` または `2` を選びます。**以前の設定ファイルに `PEAK_MODE` がなければ従来のピーク選択方式で実行**します。既存プロジェクトでも `--peak-mode ask` を付けると選択画面が出ます。

| 選択 | Step 3 でのピーク採用 | 主な用途 |
|---|---|---|
| `1` / `legacy` | 全サンプルをまとめた MACS3 候補に従来の aveLogCPM 条件を適用 | 既存の解析を継続する |
| `2` / `idr` | 全体で背景より濃縮したピークと、少なくとも一群で再現したピークの和集合 | 一部の群だけで開いている候補を探索する |

`--peak-mode` の指定が `config.sh` の `PEAK_MODE` より優先されます。`ask` で Enter を押した場合と、標準入力が端末でない場合は `legacy` です。選択はその回だけ有効です。ジョブや再開時にはモードを明示するか、プロジェクトの設定に保存してください。

### IDR 用の環境を一度だけ作る

```bash
# パイプラインのディレクトリで実行
conda env create -f environment-idr.yml
conda activate atacseq_takubo
```

`setup_env.sh` とは別に、IDR 2.0.4.2 と互換性のある NumPy を専用環境に入れます。解析は通常の `atacseq_takubo` で実行してください。既定では同じ環境ディレクトリ内の `atacseq_idr/bin/idr`、次に PATH の `idr` を探します。別の場所にある場合は `config.sh` に `IDR_BIN="/path/to/idr"` を指定します。従来方式では追加の環境は不要です。

```bash
# 旧設定でも選択画面を出す
./run_pipeline.sh --config /path/to/project/config.sh --peak-mode ask

# Step 1 が完了済みのプロジェクトで、群別 IDR、カウント、DAR、PCA を実行
./run_pipeline.sh --config /path/to/project/config.sh --peak-mode idr --steps 2,3,5,7

# 従来の出力を使って再開
./run_pipeline.sh --config /path/to/project/config.sh --peak-mode legacy --from 3b
```

### 群別 IDR と背景比の判定

`samples.tsv` はタブ区切りで、各行を独立した生物学的反復として扱います。同じ試料を分割したレーンは事前にまとめます。サンプル名は重複させず、名前には英数字、`-`、`_` を推奨します。サンプル名に座標列名（`chr`, `start`, `end`, `width`, `strand`）は使えません。

1. **候補を集める**。Step 2a で全サンプルをまとめた MACS3 を実行します。反復が 2 件以上の群では群全体と各反復にも同じ設定で MACS3 を実行します。群内の全ペアで、群全体の narrowPeak を `--peak-list` に指定し、`--rank p.value` で [IDR](https://github.com/nboley/idr#output) を計算します。群間のペアは使いません。
2. **座標をそろえる**。Step 2b で全体の summit を固定し、同一染色体で距離が半幅未満の最寄りの summit に群別の候補を対応させます。全体にない候補も座標順に半幅以上離して追加します。既定の窓は summit ±125 bp です。窓同士は重なり得ます。標準染色体以外、染色体の端を越える窓、blacklist と重なる窓は除外します。BED は 0 始まりで終端を含みません。
3. **全体の背景比を判定する**。Step 3a で各候補をカウントし、[csaw の filterWindowsGlobal](https://bioconductor.org/books/3.24/csawBook/chap-filter.html#by-global-enrichment) でゲノム全体の bin から背景を推定します。全体の MACS3 候補のうち、背景比が `BG_FOLD` を超えた領域を採用します。
4. **群内で再現した候補を追加する**。Step 3b で IDR 出力の第 12 列（−log10 global IDR）を使い、global IDR が `IDR_THRESHOLD` 未満のペアを数えます。同一領域の同一ペアでは最小の IDR だけを使います。いずれか一群で必要数を満たせば、**全体の MACS3 にない領域や、背景比が低い領域も Master に採用**します。aveLogCPM は分布の確認用で、手動の足切りや一時停止はありません。

| `config.sh` | 既定値 | 解釈 |
|---|---|---|
| `BG_BIN_SIZE` | `2000` | 背景推定の bin 幅（bp） |
| `BG_FOLD` | `3` | 全体候補の背景比が 3 倍を超えると通過 |
| `IDR_THRESHOLD` | `0.05` | 各ペアの global IDR が 0.05 未満で通過 |
| `IDR_PAIR_FRACTION` | `0.5` | 群内の全ペア数にこの割合を掛けて切り上げた数が必要 |

例えば 2 反復では 1/1 ペア、3 反復では 2/3 ペア、4 反復では 3/6 ペアが必要です。1 反復の群は IDR 評価不可（NA）として全体の解析に含めます。疑似反復は作りません。ペアの推定に失敗した場合は停止し、ログに残します。

これらは解析前に固定するための初期値です。[ENCODE の ATAC-seq パイプライン](https://github.com/ENCODE-DCC/atac-seq-pipeline/blob/master/atac.wdl) でも IDR を使いますが、本実装のペア割合と和集合は独自の選択規則です。ペアは反復を共有し、群数が増えると採用の機会も増えます。**Master 全体の誤検出率が 5% に制御されるという意味はありません**。一群だけで IDR を通過しても、その群に特異的と結論づけるには別途群間比較が必要です。

### 探索用と DAR 検定用の違い

群別の情報を使った候補選択は、同じデータで行う群間比較に影響し得ます（[Lun & Smyth, 2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC4066778/)）。そこで `idr` では目的別に出力を分けます。

| `Peak_nomodel/idr/` 内の出力 | 対象 | 使用先 |
|---|---|---|
| `Master.bed`, `Master_counts.tsv` | 背景基準または群別 IDR を通過 | Step 4 のスケール計算、Step 7 の PCA・相関 |
| `DAR.bed`, `DAR_counts.tsv` | 群ラベルを使わず全体で検出した候補すべて | Step 5 の edgeR 入力 |
| `edgeR/DAR_tested.bed` | DAR 候補のうち `filterByExpr` を通過 | Step 6 の HOMER 背景、Step 8 の参照 BED（`FGSEA_REFERENCE_BED` より優先） |

**全体の MACS3 にない群別ピークは探索用に残り、この DAR 検定の対象外です。** 全体の候補なら背景比の低いピークも Step 5 に渡ります。設定した IDR 閾値や背景比だけを変えても DAR 入力は変わりません。DAR の FDR は Step 5 の検定結果に対して解釈します。

### 判定を追跡する

`logs/run_{日時}_{ID}/report.html` の Step 3 に背景比分布、群ごとの通過数、IDR で追加した数、群の組合せ別の UpSet 図を表示します。以下の表を `Peak_nomodel/idr/` に出力し、Step 3 の実行ログにもコピーします。

| ファイル | 見るところ |
|---|---|
| `peak_qc.tsv` | 全候補の座標、全体での検出有無（`pooled`）、背景比、群別の通過ペア数、通過群、採否。理由は `Background`、`IDR`、`Both`、`Rejected` |
| `idr_groups.tsv`, `idr_pairs.tsv` | 群別の必要ペア数・通過数・背景基準外の追加数、比較した反復名 |
| `idr_intersections.tsv` | IDR を通過した群の組合せ別の件数。複数群で通過した領域を重複集計しない |
| `idr_sensitivity.tsv` | IDR 0.01、0.05、0.10 と設定値での通過数・追加数・Master サイズ。採用した行は `primary=TRUE` |

`reason=IDR` で絞ると背景基準だけでは落ちた候補が分かります。さらに `pooled=FALSE` で全体の MACS3 にない領域に絞れます。ペアごとのスコアは `Peak_nomodel/idr/idr_support.tsv`、元の MACS3 と IDR の出力は同じ階層の `calls/` にあります。

### モードの切り替えと再実行

Step 1 の BAM は共通です。`idr` では `Peak_nomodel`、`MergedBAM`、`bw_for_deeptools`、`Plots` の各ディレクトリの下に `idr/` を作ります。従来の Step 2 以降のファイルは残ります。初めて切り替える際は Step 2 から実行してください。

| 変更した内容 | 実行例（必要なら `--config` を追加） |
|---|---|
| IDR 閾値・ペア割合・背景比のみ | `./run_pipeline.sh --peak-mode idr --steps 3b` |
| 背景の bin 幅 | `./run_pipeline.sh --peak-mode idr --steps 3` |
| 窓幅・blacklist（Step 2a を再利用） | `./run_pipeline.sh --peak-mode idr --from 2b --force` |
| BAM・反復構成・control・MACS3 条件・ツールの変更 | `./run_pipeline.sh --peak-mode idr --from 2 --force` |
| 閾値変更後、既存の下流出力も更新 | `./run_pipeline.sh --peak-mode idr --from 3b --force` |

`--force` は選択した方式の既存出力を上書きします。Step 3b はキャッシュを使います。BAM の内容を入れ替えた場合は Step 2 から再計算してください。Step 8 まで実行するには外部 BED の準備も必要です。

---

## 群別とサンプル別の bigWig

Step 4 では `samples.tsv` の各群をマージしたトラックと、生物学的反復ごとのトラックを保存します。既定値は `WRITE_SAMPLE_BIGWIG=true` です。旧設定で未指定の場合にも個別版を追加します。群別だけでよい場合はプロジェクトの `config.sh` で `WRITE_SAMPLE_BIGWIG=false` に設定してください。既存の個別ファイルは削除しません。

| IDR モードでの出力先 | 内容 |
|---|---|
| `bw_for_deeptools/idr/{group}.bw` | 従来の群別 bigWig |
| `bw_for_deeptools/idr/samples/{sample_name}.bw` | 個別の bigWig。群と同名でも別ファイル |
| `Peak_nomodel/idr/scale_factors.tsv` | 従来の群名・補正係数の 2 列 |
| `Peak_nomodel/idr/sample_scale_factors.tsv` | サンプル名、補正係数、群名、ピーク内カウント、総リード数、ピーク CPM、基準群とそのピーク CPM |

`legacy` の出力先は上記のパスから `idr/` を外した場所です。Step 4 の実行ログにも使用した係数表を保存し、HTML にサンプルごとの計算結果を表示します。

### 補正の計算

群別と個別の両方で、**サンプル表の先頭に登場する群のマージ済み BAM** を基準にします。先頭サンプルの係数が 1 になるとは限りません。

1. blacklist 除去後の各 BAM について、`csaw::regionCounts` で共通のピーク集合に入ったフラグメント数を領域ごとに数え、合計します。`idr` は `Master.bed`、`legacy` は `Peaks_250bp_th0.bed`（未作成時は `Peak_250bp_noBL.bed`）を使います。
2. `ピーク CPM = ピーク内カウント合計 ÷ 総リード数 × 1,000,000` とします。分母は同じ BAM の `samtools view -c` で得たアライメント数です。重なるピークはそれぞれに加算するため、ユニークなフラグメントの割合とは異なります。
3. `補正係数 = 基準群のピーク CPM ÷ 対象 BAM のピーク CPM` を小数点以下 6 桁に丸め、[bamCoverage](https://deeptools.readthedocs.io/en/latest/content/tools/bamCoverage.html) の `--normalizeUsing CPM` と `--scaleFactor` を併用します。`--blackListFileName`、`--ignoreDuplicates`、`--centerReads`、ビン幅は群別と個別で共通です。

この補正はピーク内のシグナルに基づいてトラック全体の表示倍率をそろえます。ピーク外の背景も同じ倍率で変わるため、背景の差し引きやシグナル対背景比の改善は行いません。ピーク CPM が低い試料は背景も強く表示されるので、補正係数と元データの品質を併せて確認してください。総リード数またはピーク内カウントが 0 の場合は計算を停止します。

### 既存プロジェクトへの追加

```bash
# IDR で Step 3 が完了済み。群別 BAM が未作成ならここから
./run_pipeline.sh --config /path/to/project/config.sh --peak-mode idr --steps 4

# 群別 BAM が既にある場合。係数を計算し、個別版を追加
./run_pipeline.sh --config /path/to/project/config.sh --peak-mode idr --steps 4b

# 係数を再利用して、ビン幅変更後の bigWig を再作成
./run_pipeline.sh --config /path/to/project/config.sh --peak-mode idr --steps 4c --force
```

既存の bigWig は `--force` を付けるまで再利用します。ピーク集合を変更した場合は `--steps 4b --force` で係数とトラックを更新してください。BAM や blacklist を変更した場合は上流から再解析し、群別 BAM も作り直してください。

Step 4b では、blacklist 除去後の個別 BAM とインデックスを `MergedBAM/idr/` の一時ディレクトリに作ります。個別 BAM の合計サイズ程度の空き容量を確保してください。一時ファイルは Step 4 終了時に削除します。Step 4c からの再開時は、サンプル表・BED・係数表の内容、および BAM のサイズと更新時刻を `sample_scale_factors.tsv.inputs` に照合します。

---

## バージョン管理・マルチユーザー運用

### 環境セットアップ

#### Linux フルパイプライン: Conda

Step 1〜7 をすべて実行する場合 (Linux / WSL):

```bash
bash setup_env.sh
conda activate atacseq_takubo
bash run_pipeline.sh
```

#### R 解析のみ: renv (Windows / Mac / Linux 共通)

Step 3, 5, 7 など R スクリプトのみを手元の Windows/Mac で実行する場合:

```r
# ターミナルから
Rscript setup_renv.R

# または RStudio コンソールで
renv::restore()
```

> Conda の R を使い、未初期化の renv が自動起動する場合は、実行するシェルで `export RENV_CONFIG_AUTOLOADER_ENABLED=FALSE` を指定してください。

> **RStudio** でプロジェクトを開くと `.Rprofile` により renv が自動アクティベートされます。
> `renv::restore()` を実行するだけで `renv.lock` に記載された全パッケージが同一バージョンでインストールされます。

| 環境 | 用途 | セットアップ |
|------|------|-------------|
| Conda (`environment.yml`) | Linux フルパイプライン (Bash + R) | `bash setup_env.sh` |
| renv (`renv.lock`) | R 解析のみ (Windows / Mac / Linux) | `Rscript setup_renv.R` |

### バージョニング

パイプラインは `VERSION` ファイルでセマンティックバージョニングを管理:
- パッチ (1.0.x): バグ修正
- マイナー (1.x.0): 機能追加（後方互換）
- メジャー (x.0.0): 破壊的変更

変更は [CHANGELOG.md](CHANGELOG.md) に記録し、リリースタグは `v<バージョン>` 形式を使います。現在のバージョンは `./run_pipeline.sh --version` で表示します。同じコードを再現する場合は実行時の Git コミットも参照してください。[更新前の v1.0.0](https://github.com/takubo-lab/ATACseq_pipeline_takubo/tree/4d3db00c2a52e58220b7daed6d2c2d2bc040bb5e) は別ディレクトリで確認できます。

```bash
git worktree add --detach ../ATACseq_pipeline_v1.0.0 4d3db00c2a52e58220b7daed6d2c2d2bc040bb5e
```

### 実行ログの読み方

実行後はターミナルの `Report` に表示された **`logs/run_{日時}_{ID}/report.html`** をブラウザで開きます。ロック取得後の実行ごとに別のフォルダを作るので、同じプロジェクトで再開しても前回の記録が残ります。HTML は Python 3.8 以降の標準ライブラリで生成し、オフラインで閲覧できます。

- **実行概要**で、開始・終了時刻、状態、起動コマンド、サンプルとグループ、設定ファイルを確認できます。
- **各 Step** には、その回に開始した工程の設定値、結果、既存出力の再利用やスキップの理由を表示します。工程番号からジャンプし、折りたたみを開くと主要ツールに渡した引数を確認できます。完了はスクリプトの終了状態を示し、再利用した出力を作成した過去の設定までは保証しません。
- **Step 3 と 5** ではフィルタの判定、ピーク数、カウント行列の照合用 MD5 を確認できます。分けて実行した場合は、Step 3 の出力と Step 5 の入力の MD5 を照合してください。Step 3 で一時停止すると Step 3 の終了コードは 99、パイプライン全体は 0 です。

| ファイル | 内容 |
|---|---|
| `logs/run_{日時}_{ID}/events.tsv` | 時刻・工程・区分・項目・値を記録。表計算ソフトでも開けます |
| 同フォルダの `samples.tsv` | この回のサンプル名とグループ（コメントは除外） |
| 同フォルダの `provenance.yml` | Git コミット、ソフトウェアのバージョン、設定値、実際に指定した設定ファイルとサンプルシートの SHA-256 |
| 同フォルダの `Histogram_peaks.png`、`filter_sensitivity.tsv` | この回で生成した場合のみ保存 |
| `logs/pipeline_{日時}_{ID}.log` | 標準出力と標準エラーの詳細ログ |
| プロジェクト直下の `provenance.yml` | 直近の実行開始時の設定。未実行の工程の設定も含みます |

ログにはパス、ユーザー名、サンプル名が含まれます。共有前に確認してください。HTML を再作成する場合は `python3 scripts/render_report.py /path/to/project/logs/run_...` を実行します。

### ロック機構

同一プロジェクトでの同時実行を防止する `.pipeline.lock` ファイルによるロック機構を搭載。
前回の実行がクラッシュした場合は手動で削除:
```bash
rm /path/to/project/.pipeline.lock
```

---

## ディレクトリ構成

```
ATACseq_pipeline_takubo/
├── CHANGELOG.md           # 主な変更と移行方法
├── environment-idr.yml    # IDR の専用環境（任意）
├── VERSION                # パイプラインバージョン
├── environment.yml        ← Conda 環境定義 (Linux フルパイプライン用)
├── setup_env.sh           ← Conda 環境セットアップスクリプト
├── renv.lock              ← R パッケージバージョンロック (全OS共通)
├── setup_renv.R           ← R 環境セットアップスクリプト
├── .Rprofile              ← renv 自動アクティベート
├── renv/                  ← renv 管理フォルダ (library/ は gitignore)
├── plot_config.default.yml ← 可視化設定テンプレート (Git管理)
├── plot_config.yml        ← 個人カスタマイズ (Git非管理, .gitignore)
├── config.sh              ← 【唯一の設定ファイル】実験ごとにここだけ編集
├── samples.tsv            ← サンプル名とグループの対応表
├── init_project.sh        ← プロジェクト初期化スクリプト
├── run_pipeline.sh        ← パイプライン実行スクリプト
├── scripts/
│   ├── utils.sh                # ユーティリティ関数 (バージョン・provenance・ロック)
│   ├── run_log.sh / run_log.R  # 実行イベントの記録
│   ├── render_report.py / report.css  # 実行別 HTML レポート
│   ├── idr_peaks.py            # 群別 MACS3、IDR、候補座標の対応付け
│   ├── idr_counts.R            # 背景・群内再現性の判定と Master / DAR 出力
│   ├── plot_utils.R            # 可視化設定読み込みユーティリティ
│   ├── 01_mapping.sh           # Step 1: trim_galore → bowtie2 → picard
│   ├── 02_peakcall.sh          # Step 2: MACS3 → 250bp 固定長ピーク
│   ├── 03_peak_counts.R        # Step 3: csaw カウント → 閾値フィルタ
│   ├── 04_scale_deeptools.sh   # Step 4: BAM マージ → ピーク補正 → 群別・サンプル別 bigWig
│   ├── 04a_scale_factor.R      #         (scale factor 計算 R スクリプト)
│   ├── 05_DAR_edgeR.R          # Step 5: DAR 検出 (edgeR LRT)
│   ├── 06_HOMER.sh             # Step 6: HOMER モチーフ解析
│   ├── 07_PCA_plots.R          # Step 7: PCA・相関ヒートマップ・Venn
│   ├── 08_peakset_enrichment.sh # Step 8a/8b: peak-set enrichment wrapper
│   └── 08_peakset_fgsea.R      # Step 8b: fgsea-like peak-set enrichment
├── fastq/                 # 入力FASTQファイル (gitignore)
│   └── {sample_name}_{lane}_[1|2].fq.gz
├── trimmed/               # trim_galore 後 FASTQ (gitignore)
├── BAM/                   # 最終 BAM (gitignore)
├── Peak_nomodel/          # ピーク BED・カウント行列・DAR 結果・peak-set enrichment (gitignore)
├── MergedBAM/             # グループ別マージ BAM (gitignore)
├── bw_for_deeptools/      # bigWig ファイル (gitignore)
├── Plots/                 # PCA・ヒートマップ等 (gitignore)
└── logs/                  # 実行ログ (gitignore)
```

### 出力ディレクトリ (実行後に自動生成)

```
trimmed/          # trim_galore 後 FASTQ
BAM/              # 最終 BAM (.noDup.noMT.filt.sorted.bam)
Peak_nomodel/     # ピーク BED・カウント行列・ヒストグラム・DAR 結果・PeakSetLibrary・PeakSetEnrichment
MergedBAM/        # グループ別マージ BAM
bw_for_deeptools/ # bigWig ファイル
Plots/            # PCA・ヒートマップ・散布図
logs/             # 実行ログ (タイムスタンプ付き)
provenance.yml    # 実行記録 (バージョン・ユーザー・ソフトウェア情報)
```

---

## 前提ツール

| ツール | 用途 |
|---|---|
| trim_galore | アダプタートリミング |
| bowtie2 | アライメント |
| samtools | BAM 操作 |
| bedtools | Blacklist 除去・座標操作 |
| picard | 重複除去 (`MarkDuplicates`) |
| macs3 | ピークコール |
| Python 3.8 以上 | HTML レポート、IDR モードの候補作成 |
| IDR 2.0.4.2 | 群別 IDR のみ |
| bamCoverage (deeptools) | bigWig 生成 |
| HOMER | モチーフ解析 |
| R ≥ 4.1 | 統計・可視化 |

**必要な R パッケージ:**  
`GenomicRanges`, `csaw`, `edgeR`, `fgsea`, `ggplot2`, `pheatmap`, `tidyverse`, `data.table`, `BiocParallel`, `ggvenn`, `yaml`

## Step 8: Peak-set enrichment

Step 8 は project の DAR 結果を ranked peak list として扱い、外部 accessibility site BED を共通 peak universe に写像して fgsea-like enrichment を行います。

以下の入出力は `legacy` の場合です。`idr` では `Peak_nomodel/idr/` 以下を使い、参照領域は `edgeR/DAR_tested.bed` です。

### Inputs

1. `Peak_nomodel/Peaks_250bp_th0.bed`: canonical peak universe
2. `Peak_nomodel/edgeR/*_DA_edgeR_Results.tsv`: ranked DAR results
3. `Differential_Peak_Iwama/*.bed`
4. `Differential_Peak_Kobayashi/*.bed`

### Outputs

1. `Peak_nomodel/PeakSetLibrary/region_sets_manifest.tsv`
2. `Peak_nomodel/PeakSetLibrary/normalized/{source}/*.bed`
3. `Peak_nomodel/PeakSetEnrichment/{comparison}/*_peakset_fgsea.tsv`
4. `Peak_nomodel/PeakSetEnrichment/peakset_fgsea_all_comparisons.tsv`

### Re-run examples

```bash
# Step 8 全体を再実行
bash run_pipeline.sh --steps 8

# region set 正規化だけやり直し
bash run_pipeline.sh --steps 8a

# enrichment 集計だけやり直し
bash run_pipeline.sh --steps 8b
```

---

## セットアップ手順

### 方法A: プロジェクト初期化（推奨 — マルチユーザー運用向け）

```bash
# リポジトリをクローン
git clone https://github.com/takubo-lab/ATACseq_pipeline_takubo.git
cd ATACseq_pipeline_takubo

# 新しいプロジェクトを初期化
bash init_project.sh /data/ATACseq/240101_experiment hg38

# サンプル情報を編集
vim /data/ATACseq/240101_experiment/samples.tsv

# FASTQファイルを配置
cp *.fq.gz /data/ATACseq/240101_experiment/fastq/

# パイプライン実行
bash run_pipeline.sh --config /data/ATACseq/240101_experiment/config.sh
```

### 方法B: 直接実行（シンプル）

### 1. `samples.tsv` を編集

```
sample_name	group
Old-Mock-1	Old_Mock
Old-Mock-2	Old_Mock
Young-Ctrl-1	Young_Ctrl
Young-Ctrl-2	Young_Ctrl
```

- **`sample_name`**: `fastq/{sample_name}_{lane}_[1|2].fq.gz` の `{sample_name}` に一致させる
- **`group`**: DAR 比較・bigWig 作成のグループ名（スペース不可; `_` 推奨）
- ヘッダー行 (`sample_name	group`) は必須

### 2. `config.sh` を編集

最低限、下記 5 箇所を確認・変更してください。

```bash
# ゲノム設定 (Human / Mouse)
GENOME="hg38"                   # または "mm10"
GENOME_SIZE_MACS="hs"           # または "mm"
HOMER_GENOME="hg38"             # または "mm10"
STANDARD_CHR=( $(printf 'chr%s ' {1..22} X) )   # Mouse は {1..19}

# ファイルパス
BOWTIE2_INDEX="/path/to/hg38/hg38"
BLACKLIST="/path/to/hg38_blacklist_v2.bed"
CHROM_SIZES="/path/to/hg38.chrom.sizes"
PICARD_JAR="$HOME/picard/picard.jar"

# MACS3 の仮想環境 (PATH にあれば "" に)
MACS3_ENV="$HOME/venvs/venv_macs3/bin/activate"
```

---

## 実行コマンド

```bash
# 全ステップ実行 (Step 1 → 8)
./run_pipeline.sh

# Step 3 以降を実行
./run_pipeline.sh --from 3

# Step 4 の substep b (scale factor) 以降を実行
./run_pipeline.sh --from 4b

# Step 1〜4 のみ実行
./run_pipeline.sh --to 4

# 特定ステップのみ実行 (カンマ区切り / substep 指定可)
./run_pipeline.sh --steps 5,6,7
./run_pipeline.sh --steps 2b,4c

# 既存出力を無視して強制再実行
./run_pipeline.sh --force --from 2a

# 外部プロジェクトの config.sh を指定して実行
./run_pipeline.sh --config /path/to/project/config.sh

# バージョン表示
./run_pipeline.sh --version

# ヘルプ表示
./run_pipeline.sh --help
```

---

## Substep 一覧

各ステップは内部で substep (a/b/c) に分割されており、`--from` や `--steps` で細かく再開できます。

| 指定 | 処理内容 |
|---|---|
| `1a` | trim_galore アダプタートリミング |
| `1b` | bowtie2 アライメント + samtools フィルタ (proper-pair / 標準染色体) |
| `1c` | picard MarkDuplicates (重複除去) |
| `2a` | MACS3 callpeak（`idr` では群別・反復別のピークコールとペアごとの IDR を追加） |
| `2b` | サミット → blacklist 除去 → 250 bp 固定長ピーク |
| `3a` | csaw カウント + aveLogCPM ヒストグラム出力 （`legacy` で閾値未設定時は一時停止） |
| `3b` | 閾値フィルタ → ピーク BED / カウント行列出力 |
| `4a` | グループごと BAM マージ + blacklist 除去 |
| `4b` | 群別・個別のスケールファクター算出 (`04a_scale_factor.R`) |
| `4c` | bamCoverage → 群別・個別の bigWig 生成（CPM × 補正係数） |
| `5` | DAR 検出 (edgeR LRT、全ペアワイズ比較) |
| `6` | HOMER findMotifsGenome.pl (up/down DAR 別) |
| `7` | PCA / 相関ヒートマップ / 散布図 / Venn 図 |

---

## よくある再実行シナリオ

以下は従来方式の例です。既存の中間出力がある場合、変更した設定を反映するには該当する工程から `--force` を指定します。

| 変更内容 | 再実行コマンド |
|---|---|
| `SUMMIT_HALFWIDTH` を変更した | `./run_pipeline.sh --from 2b` |
| `MACS3_PVALUE` を変更した | `./run_pipeline.sh --from 2a` |
| 閾値ヒストグラムを確認後に `PEAK_LOGCPM_THRESHOLD` を設定 | `./run_pipeline.sh --from 3b` |
| `BINSIZE` (bigWig) を変更した | `./run_pipeline.sh --steps 4c --force` |
| `DAR_FDR` / `DAR_LFC` を変更した | `./run_pipeline.sh --steps 5,6,7` |
| HOMER 設定を変更した | `./run_pipeline.sh --steps 6` |
| PCA だけやり直したい | `./run_pipeline.sh --steps 7` |
| サンプル追加後に Step 1 だけ再実行 | `./run_pipeline.sh --steps 1` |

---

## 低カウントピークの扱い

以下の Step 3 は `legacy` の設定です。`idr` では `PEAK_LOGCPM_THRESHOLD` は無効で、Step 5 の低カウント除外は `DAR_counts.tsv` に対して実行します。

### DAR の閾値を解析前に決める

DAR が主目的なら、`config.sh` で **`PEAK_LOGCPM_THRESHOLD="none"`** を選ぶと、Step 3 の目視による足切りを省き、Step 5 の `edgeR::filterByExpr()` に低カウント除外を一本化できます。既定の空欄では従来どおり一時停止します。

| Step 3 の設定 | 動作 |
|---|---|
| `""` | `Histogram_peaks.png` と `peak_logcpm.tsv` を出力して一時停止 |
| `"none"` | Step 2 で得た全ピークを BED とカウント行列に出力 |
| 数値（例 `"0"`） | aveLogCPM が指定値以上のピークを出力 |
| `"auto"` | ヒストグラムの最初の谷を使用。見つからなければ −1 を採用し、その旨を記録 |

`auto` はビンの切り方や小さな凹凸に依存します。分布が単峰性の場合もあるため、ヒストグラムは分布の確認に使い、検定結果を見てから閾値を選ぶことは避けます。

Step 5 ではどの設定でも **Step 3 の出力**を入力とし、edgeR 4.8.2 の既定値（`min.count=10`、`min.total.count=15`、`large.n=10`、`min.prop=0.7`）で判定します。ライブラリサイズは入力ピーク行列の各列の合計です。各群 3 サンプルなら、全サンプルのうち少なくとも 3 サンプルで CPM が `10 / ライブラリサイズの中央値 × 10^6` 以上、かつ総カウントが 15 以上のピークが残ります。3 サンプルが同じ群に属する必要はありません。最小群が 1 サンプルの場合、この条件だけで再現性は判断できません。

**感度分析**では同じ入力に対して `min.count` を 5、10、15 とした場合の CPM 下限、通過数、除外数を `Peak_nomodel/edgeR/filter_sensitivity.tsv` とレポートに保存します。主解析の 10 は事前に固定し、5 と 15 では検定を行いません。これらは ATAC-seq 全般で最適な値を示すものではありません。手法の詳細は [edgeR マニュアルの filterByExpr](https://bioconductor.org/packages/release/bioc/manuals/edgeR/man/edgeR.pdf#page=82) と [csaw Book のフィルタリングの章](https://bioconductor.org/books/3.24/csawBook/chap-filter.html) を参照してください。

### 適用範囲と再開

Step 5 のフィルタは DAR 検定にのみ適用されます。Step 3 の設定は、Step 4 のスケール計算、Step 6 の HOMER 背景、Step 7 の PCA、Step 8 の既定の参照 BED にも影響します。`"none"` では、これらに全ピークを使います。DAR だけを試すなら、既存プロジェクトの共通 BED やカウント行列を上書きしないよう、別の解析ディレクトリを用意してください。

```bash
# 設定した後、BAM と Step 2 の出力からカウント・DAR を実行
./run_pipeline.sh --steps 3,5

# Step 3a が完了しており、閾値だけを変更した場合
./run_pipeline.sh --steps 3b,5

# 閾値の変更を既存の bigWig・HOMER・正規化済み外部 BED にも反映する場合
./run_pipeline.sh --from 3b --force
```

外部プロジェクトでは各コマンドに `--config /path/to/project/config.sh` を追加します。`--force` は既存結果を上書きします。Step 3b ではキャッシュ内のサンプル名・ピーク座標と順序を照合します。同名の BAM の内容、参照ゲノム、ブラックリストを変更した場合も、Step 3a からカウントをやり直してください。

### 動作テスト

```bash
conda activate atacseq_takubo
python3 -B tests/test_idr_candidates.py
Rscript --vanilla tests/test_idr_selection.R
bash tests/test_run_log.sh
bash tests/test_idr.sh
bash tests/test_sample_bigwig.sh
```

IDR の統合テストには上記の専用環境、または `IDR_BIN=/path/to/idr bash tests/test_idr.sh` が必要です。合成データで旧設定の互換性、全体にない候補の採用、重複ペアの扱い、閾値変更時に DAR 入力と検定対象が変わらないことを確認します。実試料での感度・特異度は別途評価してください。

`tests/test_run_log.sh` は一時ディレクトリに合成 BAM を生成して、一時停止、キャッシュ再開、各モード、異常終了、edgeR の判定との一致を確認します。

---

## アッセイタイプ別パラメータ設定

このパイプラインは ATAC-seq / CUT&Tag / CUT&RUN に対応しています。
`config.sh` で下記の対応表に従って各パラメータを設定してください。

### Bowtie2 / Trimming 設定

| パラメータ | ATAC-seq | CUT&Tag | CUT&RUN |
|---|---|---|---|
| `BOWTIE2_MAX_INSERT` | `700` | `700` | `1000` |
| `MAPQ_FILTER` | `0` (フィルタなし) | `0` (フィルタなし) | `30` |
| `TRIM_QUALITY` | `20` | `20` | `30` |
| `TRIM_MIN_LENGTH` | `""` (省略) | `""` (省略) | `15` |

### MACS3 設定

| パラメータ | ATAC-seq | CUT&Tag | CUT&RUN |
|---|---|---|---|
| `MACS3_FORMAT` | `BAM` | `BAMPE` | `BAMPE` |
| `MACS3_NOMODEL` | `true` | `true` | `true` |
| `MACS3_EXTSIZE` | `200` | `""` (省略) | `""` (省略) |
| `MACS3_SHIFT` | `-100` | `""` (省略) | `""` (省略) |
| `SUMMIT_HALFWIDTH` | `125` (→250bp) | `500` (→1000bp) | `125` (→250bp) |

**設定例 (CUT&RUN の場合):**
```bash
ASSAY_TYPE="CUT_AND_RUN"
BOWTIE2_MAX_INSERT=1000
MAPQ_FILTER=30
TRIM_QUALITY=30
TRIM_MIN_LENGTH=15
MACS3_FORMAT="BAMPE"
MACS3_NOMODEL="true"
MACS3_EXTSIZE=""
MACS3_SHIFT=""
MACS3_CONTROL_BAMS=(
  "/path/to/IgG_rep1.bam"
  "/path/to/IgG_rep2.bam"
)
SUMMIT_HALFWIDTH=125
```

### CUT&RUN のバックグラウンド BAM 指定

Step 2 のピークコールは treatment 側を全サンプル aggregate して 1 回だけ MACS3 を実行します。そのため、control 側も同じ粒度で 1 つにそろえて使う前提です。

`config.sh` で `MACS3_CONTROL_BAMS` に 0 本、1 本、複数本の BAM を指定できます。

```bash
# control なし
MACS3_CONTROL_BAMS=()

# control 1本
MACS3_CONTROL_BAMS=(
  "/path/to/IgG_merged.bam"
)

# control 複数本
MACS3_CONTROL_BAMS=(
  "/path/to/IgG_rep1.bam"
  "/path/to/IgG_rep2.bam"
  "/path/to/IgG_rep3.bam"
)
```

- 1 本指定: その BAM をそのまま `macs3 callpeak -c` に渡します。
- 複数本指定: Step 2 で `Peak_nomodel/aggregated/aggregated_control.bam` に merge して index を作成し、その merged BAM を `-c` に渡します。
- 未指定: control なしで peak call します。

条件ごとに別々の background がある場合でも、このパイプラインでは treatment を pooled peak call しているため、background も pooled control としてまとめて使う設計です。条件ごとの matched control を厳密に使い分けたい場合は、条件ごとに peak call して後で union peak を作る別設計が必要です。

**設定例 (CUT&Tag の場合):**
```bash
ASSAY_TYPE="CUT_AND_TAG"
BOWTIE2_MAX_INSERT=700
MAPQ_FILTER=0
TRIM_QUALITY=20
TRIM_MIN_LENGTH=""
MACS3_FORMAT="BAMPE"
MACS3_NOMODEL="true"
MACS3_EXTSIZE=""
MACS3_SHIFT=""
SUMMIT_HALFWIDTH=500
```

---

## `config.sh` パラメータ一覧

### ゲノム設定

| 変数 | 説明 | Human | Mouse |
|---|---|---|---|
| `GENOME` | ゲノム名 (bowtie2 インデックス識別子) | `hg38` | `mm10` |
| `GENOME_SIZE_MACS` | MACS3 `-g` フラグ | `hs` | `mm` |
| `HOMER_GENOME` | HOMER ゲノム名 | `hg38` | `mm10` |
| `STANDARD_CHR` | 保持する染色体リスト | `chr1-22,X` | `chr1-19,X` |

### ファイルパス

| 変数 | 説明 |
|---|---|
| `BOWTIE2_INDEX` | bowtie2 インデックスのプレフィックスパス |
| `BLACKLIST` | Blacklist BED ファイル (ENCODE blacklist v2 推奨) |
| `CHROM_SIZES` | 染色体サイズファイル (`{genome}.chrom.sizes`) |
| `PICARD_JAR` | picard.jar のフルパス |
| `MACS3_ENV` | MACS3 仮想環境の activate スクリプト (PATH にある場合は `""`) |

### パフォーマンス

| 変数 | 説明 | デフォルト |
|---|---|---|
| `THREADS` | 並列スレッド数 | `6` |
| `MAX_RAM_RECORDS` | picard MAX_RECORDS_IN_RAM | `2500000` |

### Step 1: マッピング

| 変数 | 説明 | デフォルト (ATAC) |
|---|---|---|
| `BOWTIE2_MAX_INSERT` | bowtie2 最大 insert size (bp) | `700` |
| `MAPQ_FILTER` | samtools MAPQ フィルタ (`0`=なし, CUT&RUNは`30`) | `0` |
| `TRIM_QUALITY` | trim_galore `--quality` | `20` |
| `TRIM_MIN_LENGTH` | trim_galore `--length` (空=省略, CUT&RUNは`15`) | `""` |
| `FILTER_NFR` | NFR フィルタ (`true`/`false`) | `false` |
| `NFR_MAXFRAG` | NFR フィルタ時の最大フラグメント長 (bp) | `200` |

### Step 2: ピークコール

| 変数 | 説明 | デフォルト (ATAC) |
|---|---|---|
| `PEAK_MODE` | 新規プロジェクトでは起動時に選択。旧設定で未定義なら `legacy` | `ask` |
| `IDR_BIN` | IDR の実行ファイル | `idr` |
| `MACS3_PVALUE` | MACS3 p-value カットオフ | `0.01` |
| `MACS3_FORMAT` | `-f` オプション (`BAM`=ATAC, `BAMPE`=CUT&Tag/CUT&RUN) | `BAM` |
| `MACS3_NOMODEL` | `--nomodel` を使用 (ATAC/CUT&Tag/CUT&RUN いずれも `true`) | `true` |
| `MACS3_EXTSIZE` | `--extsize` (ATACは`200`, CUT&Tag/CUT&RUNは`""`) | `200` |
| `MACS3_SHIFT` | `--shift` (ATACは`-100`, CUT&Tag/CUT&RUNは`""`) | `-100` |
| `MACS3_CONTROL_BAMS` | MACS3 control 用 BAM 配列。複数指定時は Step 2 で merge してから使用 | `()` |
| `SUMMIT_HALFWIDTH` | 固定長ピークの半幅 (bp)。最終ピーク = ×2 | `125` (250bp) |

### Step 3: ピークカウント

| 変数 | 説明 | デフォルト |
|---|---|---|
| `BG_BIN_SIZE` / `BG_FOLD` | `idr` の背景 bin 幅と濃縮倍率 | `2000` / `3` |
| `IDR_THRESHOLD` / `IDR_PAIR_FRACTION` | `idr` の global IDR 上限と必要ペア割合 | `0.05` / `0.5` |
| `PEAK_LOGCPM_THRESHOLD` | `legacy` の aveLogCPM フィルタ閾値 (`""` / 数値 / `"auto"` / `"none"`) | `""` |

### Step 4: deepTools

| 変数 | 説明 | デフォルト |
|---|---|---|
| `WRITE_SAMPLE_BIGWIG` | 群別に加えてサンプル別 bigWig を出力 | `true` |
| `BINSIZE` | bigWig ビンサイズ (bp) | `25` |

### Step 5: DAR 検出

| 変数 | 説明 | デフォルト |
|---|---|---|
| `DAR_FDR` | FDR カットオフ | `0.05` |
| `DAR_LFC` | 最小 \|logFC\| | `0.5` |

### Step 6: HOMER

| 変数 | 説明 | デフォルト |
|---|---|---|
| `HOMER_FDR` | HOMER 入力ピーク選定 FDR | `DAR_FDR` と同値 |
| `HOMER_LFC` | HOMER 入力ピーク選定 \|logFC\| | `DAR_LFC` と同値 |
| `HOMER_SIZE` | `findMotifsGenome.pl -size` | `250` |

---

## 主要な出力ファイル

以下は従来方式の例です。群別 IDR の出力は [探索用と DAR 検定用の違い](#探索用と-dar-検定用の違い) を参照してください。

| ファイル | 説明 |
|---|---|
| `BAM/{sample}.noDup.noMT.filt.sorted.bam` | 最終 BAM (dedup, フィルタ済み) |
| `Peak_nomodel/Peak_250bp_noBL.bed` | 全ピーク (250bp, blacklist 除去済み) |
| `Peak_nomodel/Histogram_peaks.png` | aveLogCPM 分布ヒストグラム |
| `Peak_nomodel/peak_logcpm.tsv` | 各ピークの aveLogCPM 値 |
| `Peak_nomodel/Peaks_250bp_th0.bed` | 閾値フィルタ後ピーク |
| `Peak_nomodel/PeakCounts_th0.txt` | フィルタ後カウント行列 |
| `Peak_nomodel/scale_factors.tsv` | グループ別スケールファクター |
| `Peak_nomodel/sample_scale_factors.tsv` | サンプル別のピーク内カウントと補正係数 |
| `Peak_nomodel/edgeR/{A}_vs_{B}_DA_edgeR_Results.tsv` | DAR 結果テーブル |
| `Peak_nomodel/edgeR/{A}_vs_{B}_edgeR_volcano.png` | ボルケーノプロット |
| `bw_for_deeptools/{group}.bw` | 群別のピーク補正 bigWig |
| `bw_for_deeptools/samples/{sample_name}.bw` | サンプル別のピーク補正 bigWig |
| `Plots/PCA_PC1_PC2.png` 等 | PCA・相関ヒートマップ・Venn 図 |
| `Peak_nomodel/edgeR/filter_sensitivity.tsv` | 低カウント除外の感度分析 |
| `logs/run_{日時}_{ID}/report.html` | 実行ごとのレポート |
| `logs/pipeline_{日時}_{ID}.log` | 詳細ログ |
| `provenance.yml` | 実行記録 (パイプラインバージョン・ソフトウェア情報) |

## 可視化のカスタマイズ（個人設定）

パイプラインの解析ロジック（Git管理）と、図の見た目（個人管理）を分離しています。

| ファイル | Git管理 | 用途 |
|----------|---------|------|
| `plot_config.default.yml` | ✓ 管理 | デフォルト設定（全員共通） |
| `plot_config.yml` | ✗ 無視 | 個人カスタマイズ |
| `scripts/plot_utils.R` | ✓ 管理 | 設定読み込みユーティリティ |

### カスタマイズ手順

```bash
# テンプレートをコピー（初回のみ）
cp plot_config.default.yml plot_config.yml

# 好みに合わせて編集
vim plot_config.yml   # or RStudio で編集
```

### 設定例

```yaml
# 図のテーマを変更
theme:
  base_size: 14
  ggplot_theme: "theme_classic"

# 出力をPDFに変更
output:
  format: "pdf"

# グループに特定の色を割り当て
colors:
  group_colors:
    WT: "#4DBBD5"
    KO: "#E64B35"

# PCA の点を大きく
pca:
  point_size: 6
```

### Rスクリプト内での使用

```r
source("scripts/plot_utils.R")
cfg <- load_plot_config()

# 統一テーマ適用
p <- ggplot(df, aes(x, y, color = group)) +
  geom_point(size = cfg$pca$point_size) +
  theme_pipeline(cfg)

# グループ色を取得
cols <- get_group_colors(unique(df$group), cfg)
p <- p + scale_color_manual(values = cols)

# 図を保存（サイズ・形式は設定ファイルに従う）
save_plot(p, "PCA_result", type = "pca", outdir = "results/", cfg = cfg)
```

> **ポイント**: `plot_config.yml` は `.gitignore` に含まれるため、個人の変更がリポジトリに反映されることはありません。デフォルト設定を変更したい場合は `plot_config.default.yml` を編集してコミットしてください。

---

## 対応ゲノム

| Genome | Bowtie2 Index | Blacklist | Chrom Sizes |
|--------|--------------|-----------|-------------|
| hg38 | `~/Genome/hg38/hg38` | `~/Genome/hg38/hg38_blacklist_v2.bed` | `~/Genome/hg38/hg38.chrom.sizes` |
| mm10 | `~/Genome/mm10/mm10` | `~/Genome/mm10/mm10_blacklist_v2.bed` | `~/Genome/mm10/mm10.chrom.sizes` |

パスは `config.sh` で変更可能。

## License

Internal use — Takubo Lab
