# 変更履歴

## 1.1.0 （2026-12-22）

### ピークの選択と互換性

- 起動時に従来方式（`legacy`）と群別 IDR（`idr`）を選べます。`PEAK_MODE` がない旧設定と、`ask` での非対話実行は従来方式を維持します。
- `idr` では全体の背景濃縮と群内反復の再現性のどちらかを満たした領域を探索用 Master に採用します。群別の情報で検定対象を選ぶ影響を避けるため、DAR の入力は全体の MACS3 候補に固定します。
- 従来の閾値指定に `PEAK_LOGCPM_THRESHOLD="none"` を追加しました。Step 3 の候補をすべて残し、DAR の低カウント除外を Step 5 の `filterByExpr` で行えます。

### 実行記録と再開

- 実行ごとに HTML レポート、処理内容とパラメータの TSV、設定・ソフトウェア情報を保存します。中断、一時停止、既存出力の再利用も記録します。
- IDR の採用理由、群別の比較ペア、群の組合せ、IDR と低カウント除外の感度分析を確認できます。
- Step 3b でカウントの並びを確認し、群別 IDR では候補や背景 bin 幅の変更も確認します。

### 既存プロジェクトへの適用

従来方式を続けるための設定変更は不要です。群別 IDR を試す場合は `conda env create -f environment-idr.yml` を一度実行し、既存 BAM を使って `--peak-mode idr --from 2` で再開します。両方式の Step 2 以降の結果は別の場所に保存します。[README の選択方法](README.md#ピークの選択方法) に実行例と判定条件があります。

## 1.0.0

[今回の更新前のコード](https://github.com/takubo-lab/ATACseq_pipeline_takubo/tree/4d3db00c2a52e58220b7daed6d2c2d2bc040bb5e)。全体の MACS3、aveLogCPM の選択、DAR、HOMER、PCA、peak-set enrichment を含みます。
