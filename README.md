# Airfoil Simulation

2次元翼周りの非圧縮性粘性流体シミュレーションコード（有限差分法・スタガード格子）を Julia で実装・高速化するプロジェクトです．

元の Fortran 実装および Julia 移植初期版から，**Julia 標準配列（1-based Array）への移行** および **Polyester によるマルチスレッド並列化** を行い，計算結果の数値的再現性を担保しつつ高速化を行っています．

---

## 主な機能・特徴

- **有限差分法・スタガード格子** による2次元ナビエ・ストークス方程式の数値解析
- **時間積分スキーム**:
  - 初回ステップ: オイラー陽解法 (`fs0!`)
  - 2ステップ目以降: アダムス・バシュフォース法 (`fs1!`)
- **圧力ポアソン方程式ソルバー**: 幾何マルチグリッド法。各レベルの平滑化に赤黒SOR行カーネル (`sor_row`) を使用
- **マルチスレッド並列化**: `Polyester.jl` の `@batch` による軽量スレッド並列化と `@fastmath` 最適化
- **Julia パッケージおよびスクリプト両対応**:
  - パッケージモジュール `AirfoilSimulation` として呼び出し可能
  - CLI から `julia src/AirfoilSimulation.jl` として単体実行可能

---

## ディレクトリ構成

- `src/AirfoilSimulation.jl`: シミュレーション本体（高速化・標準配列版）
- `test/runtests.jl`: 回帰テストスイート（`Pkg.test()` で実行）
- `setting.dat`: 計算条件設定ファイル（格子数，レイノルズ数，迎え角，時間刻み幅等）
- `clark_y.dat`: 翼形状データファイル（Clark Y）
- `project/`:
  - `01_Porting_code_from_fortran/`: Fortran から移植した初期の改善版コード
  - `03_original_benchmark/`: 各ステージの実行時間・メモリ使用量を計測・比較するベンチマーク環境
  - `04_Adapting_syntax_for_Julia/`: Juliaらしい構文へ適応したリファレンス実装（OffsetArrays版）

---

## 環境構築

- **推奨環境**: Julia 1.13.0
- 依存関係はルートの `Project.toml` および `Manifest.toml` で管理されています．

```sh
# パッケージの依存関係をセットアップ
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

---

## 実行方法

### 1. スクリプトとして直接実行

カレントディレクトリに `setting.dat` および翼形状データ（例: `clark_y.dat`）を配置した状態で実行します．

```sh
julia --project=. src/AirfoilSimulation.jl
```

マルチスレッドを指定して実行する場合（例: 16スレッド）:
```sh
julia -t 16 --project=. src/AirfoilSimulation.jl
```

### 2. Julia REPL / 外部スクリプトからの呼び出し

```julia
using AirfoilSimulation

# setting.dat を読み込んでシミュレーションを実行
AirfoilSimulation.main()

# 設定ファイルを指定して実行
AirfoilSimulation.run_simulation("setting.dat")
```

### 出力ファイル
実行するとカレントディレクトリに以下のファイルが生成されます．
- `TEXTDATA/time-series.dat`: 各ステップの計算状況（発散値 DIV, CFL数, 平均流速, 揚力係数 $C_L$, 抗力係数 $C_D$, ポアソン反復回数 NCOUNT）
- `TEXTDATA/output.dat`: 格子情報および翼表面圧力分布サマリー
- `TEXTDATA/fields.h5`: `/grid` に格子座標・翼境界指標を1回保存し，`/steps/000000` などへ圧力とセル中心速度を `Float64` で保存
- `seed_u.dat`, `seed_p.dat`, `seed_old.dat`: 計算再開（リスタート）用倍精度データ

### フィールド可視化

可視化には `HDF5.jl` と `Plots.jl`（GR backend）を使用します．

```bash
julia --project=. -e '
include("src/Visualization.jl")
using .Visualization

plot_field("TEXTDATA/fields.h5", 100, :p; output_path="pressure.png")
plot_field("TEXTDATA/fields.h5", 100, :speed; output_path="speed.png")
plot_field("TEXTDATA/fields.h5", 100, :Cp; output_path="cp.png")
plot_velocity("TEXTDATA/fields.h5", 100; output_path="velocity.png")
plot_streamlines("TEXTDATA/fields.h5", 100; output_path="streamlines.png")
plot_steps("TEXTDATA/fields.h5", [0, 50, 100], :vort; output_dir="vorticity")
plot_time_series("TEXTDATA/time-series.dat"; y=:cl, output_path="cl.png")
'
```

使用可能な保存量は `:p`, `:uc`, `:vc`, `:beta_x`, `:beta_y`，派生量は速度の大きさ `:speed`，圧力係数 `:Cp`，セル中心速度から計算する渦度 `:vort` です．渦度はセル中心値に対する座標差分で再計算するため，従来の面速度から直接計算した値とは離散化が異なります．`plot_fields` は指定した複数物理量を一括でPNG出力します．

---

## テストの実行

回帰テストスイートを実行し，設定読み込み，配列確保，メッシュ生成，境界条件計算，時間積分ソルバーの健全性を検証します．

```sh
julia --project=. -e 'using Pkg; Pkg.test()'
```
または
```sh
julia --project=. test/runtests.jl
```

---

## ベンチマーク・プロファイル

各関数の実行時間計測やベースラインとの比較は `project/03_original_benchmark` で行えます．詳細は [`project/03_original_benchmark/README.md`](project/03_original_benchmark/README.md) を参照してください．

```sh
# src/AirfoilSimulation.jl の性能を計測・既存基準と比較
JULIA_NUM_THREADS=16 BENCHMARK_SECONDS=5 taskset -c 0-15 \
  /home/yuya_higuchi/.juliaup/bin/julia \
  --project=project/03_original_benchmark \
  project/03_original_benchmark/benchmark.jl \
  --source src/AirfoilSimulation.jl \
  --name HOGEHOGE
```

### マルチグリッド法の比較評価

このベンチマークでマルチグリッド候補の計算時間とサイクル数を計測できます。人手で評価を開始する際は、既存レポートを上書きしない名前を指定してください。

```sh
JULIA_NUM_THREADS=16 BENCHMARK_SECONDS=5 \
  julia --project=project/03_original_benchmark \
  project/03_original_benchmark/benchmark.jl \
  --source=src/AirfoilSimulation.jl \
  --name="multigrid_trial"
```

比較時は過去の保存済み SOR 計測とスレッド数、ベンチマーク秒数、設定を揃えてください。各レベルの赤黒更新には、従来の最適化済み `sor_row` と `@batch` を使います。

現在の `runtests.jl` は設定読み込み、配列、メッシュ、有限値、および `fs2!` のマルチグリッドサイクル数が正であることを確認します。圧力・速度場の誤差比較は含まず、ベンチマークは保存済みSORレポートと全体時間・圧力解法時間を比較します。

長時間のテスト・完全シミュレーション・ベンチマークは自動では実行しません。コード変更後に人手で上記評価を行い、そのログを共有すれば、数値差と性能差を確認して次の修正に進めます。

---

## 可視化（圧力コンター・流れ場ベクトル・秒数刻み出力）

`src/Visualization.jl` では、ユニバーサルデザイン配慮のカラーマップ（`:cividis`、境目線なし・凡例かぶりなし）で圧力コンターと速度ベクトル（デフォルト横15×縦6程度）を描画できます。また、秒数刻み（例：`dt=0.1` 秒）で種類ごとのフォルダへ一括出力できます。

```bash
julia --project=. -e '
include("src/Visualization.jl")
using .Visualization

# 0.1秒刻みで「圧力コンター + 速度ベクトル」を plots/velocity_p/ に出力
plot_velocity_by_time("TEXTDATA/fields.h5"; dt=0.1)

# 0.1秒刻みで「渦度コンター + 速度ベクトル」を plots/velocity_vort/ に出力
plot_vorticity_velocity_by_time("TEXTDATA/fields.h5"; dt=0.1)

# 0.1秒刻みで「流線」を plots/streamlines/ に出力
plot_streamlines_by_time("TEXTDATA/fields.h5"; dt=0.1)

# 0.1秒刻みで圧力コンターのみを plots/p/ に出力
plot_steps_by_time("TEXTDATA/fields.h5", :p; dt=0.1)

# 出力範囲やベクトル数、矢印倍率、保存先フォルダを指定する例
plot_velocity_by_time("TEXTDATA/fields.h5";
    dt=0.1, t_start=0.0, t_end=1.0, nx=25, ny=12, arrow_scale=nothing, output_dir="plots/custom_velocity")
'
```

デフォルトの出力先フォルダは以下の通りです。
- `plot_velocity_by_time`: `plots/velocity_p/`（`background` に応じて `plots/velocity_<background>/`）
- `plot_steps_by_time` / `plot_steps`: `plots/<field>/`（例: `plots/p/`）
- `plot_fields`: `plots/step_<step>/`
