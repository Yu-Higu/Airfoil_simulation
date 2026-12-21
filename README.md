# Airfoil Simulation

2次元翼周りの非圧縮性粘性流体のシミュレーションをJuliaで実装したプロジェクトです。有限差分法とスタガード格子を用い、オイラー陽解法またはアダムス・バシュフォース法で時間積分し、幾何マルチグリッド法と赤黒SORで圧力ポアソン方程式を解きます。

Julia標準配列（1-based `Array`）とPolyesterによるマルチスレッド並列化を利用し、配列レイアウトをJulia標準に揃えながら高速計算を行います。

## 特徴

- 有限差分法・スタガード格子による非圧縮性ナビエ・ストークス方程式の数値解析
- 初回ステップはオイラー陽解法、2ステップ目以降はアダムス・バシュフォース法
- 幾何マルチグリッド法と行単位の赤黒SOR平滑化
- `Polyester.jl`の`@batch`によるマルチスレッド並列化
- CPU版とGPU版のスクリプト
- HDF5による計算場の保存と可視化
- 回帰テストおよび比較ベンチマーク環境

## リポジトリ構成

- [`src/AirfoilSimulation.jl`](src/AirfoilSimulation.jl): CPU版シミュレーション本体
- [`src/AirfoilSimulation_GPU.jl`](src/AirfoilSimulation_GPU.jl): GPU版シミュレーション本体
- [`src/Visualization.jl`](src/Visualization.jl): 可視化モジュール
- [`setting.dat`](setting.dat): 計算条件
- [`clark_y.dat`](clark_y.dat): Clark Y翼形状
- [`test/runtests.jl`](test/runtests.jl): 回帰テスト
- [`Project.toml`](Project.toml), [`Manifest.toml`](Manifest.toml): Julia環境と依存関係
- [`project/`](project): 移植版、実験版、ベンチマーク、比較用データ

## 環境構築

推奨環境はJulia 1.13.0です。CPU版、可視化、テストには以下をセットアップします。

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

GPU版はNVIDIA GPUと対応するCUDAドライバーが必要です。GPUが利用できない場合は、CUDA.jl側の設定やドライバーを確認してください。

```julia
using CUDA
CUDA.functional()
```

`true`が返ればCUDA環境が利用可能です。

## 実行

リポジトリ直下で設定ファイルと翼形状ファイルを指定して実行します。

```sh
julia --project=. src/AirfoilSimulation.jl
```

マルチスレッドを有効にする場合はスレッド数を指定します。

```sh
julia -t 16 --project=. src/AirfoilSimulation.jl
```

Juliaから呼び出す場合:

```julia
using AirfoilSimulation

AirfoilSimulation.main()
AirfoilSimulation.run_simulation("setting.dat")
```

GPU版は次のスクリプトを使用します。CUDA対応環境では実行時にGPU配列へ移行し、CUDA非対応環境ではCPUフォールバックを利用します。

```sh
julia --project=. src/AirfoilSimulation_GPU.jl
```

## 設定と出力

計算条件は[`setting.dat`](setting.dat)で、翼形状は[`clark_y.dat`](clark_y.dat)で管理します。

実行時に以下の形式で結果が生成されます。

| 出力 | 内容 |
| --- | --- |
| `TEXTDATA/time-series.dat` | 時間系列データ。発散値、CFL数、係数、ポアソン反復回数など |
| `TEXTDATA/output.dat` | 格子情報と翼表面圧力分布のサマリー |
| `TEXTDATA/fields.h5` | 格子、境界指標、各ステップの圧力・速度場 |
| `seed_u.dat`、`seed_p.dat`、`seed_old.dat` | 計算再開用の倍精度データ |

## 可視化

[`src/Visualization.jl`](src/Visualization.jl)はHDF5の計算結果と時間系列データを読み込んで描画します。可視化では`:cividis`を主体とし、凡例や境界線との重なりを抑えています。

```julia
include("src/Visualization.jl")
using .Visualization

plot_field("TEXTDATA/fields.h5", 100, :p; output_path="pressure.png")
plot_field("TEXTDATA/fields.h5", 100, :speed; output_path="speed.png")
plot_velocity("TEXTDATA/fields.h5", 100; output_path="velocity.png")
plot_streamlines("TEXTDATA/fields.h5", 100; output_path="streamlines.png")
plot_time_series("TEXTDATA/time-series.dat"; y=:cl, output_path="cl.png")
```

主な保存量は`p`、`uc`、`vc`、`beta_x`、`beta_y`です。派生量として、速度の大きさ`:speed`、圧力係数`:Cp`、セル中心速度から計算する渦度`:vort`を描画できます。

時間刻みごとの一括出力も利用できます。

```julia
plot_velocity_by_time("TEXTDATA/fields.h5"; dt=0.1)
plot_vorticity_velocity_by_time("TEXTDATA/fields.h5"; dt=0.1)
plot_streamlines_by_time("TEXTDATA/fields.h5"; dt=0.1)
plot_steps_by_time("TEXTDATA/fields.h5", :p; dt=0.1)
```

既定の出力先は次の通りです。

- 圧力または渦度と速度ベクトル: `plots/velocity_p/`、`plots/velocity_vort/`
- 流線: `plots/streamlines/`
- スカラー場: `plots/<field>/`
- 複数物理量のステップ出力: `plots/step_<step>/`

## テスト

設定読み込み、配列確保、メッシュ生成、境界条件、有限値、およびマルチグリッドサイクル数を検証します。

```sh
julia --project=. -e 'using Pkg; Pkg.test()'
```

または:

```sh
julia --project=. test/runtests.jl
```

## ベンチマーク

ベンチマーク環境と測定手順は[`project/03_original_benchmark/README.md`](project/03_original_benchmark/README.md)を参照してください。

```sh
JULIA_NUM_THREADS=16 BENCHMARK_SECONDS=5 \
  julia --project=project/03_original_benchmark \
  project/03_original_benchmark/benchmark.jl \
  --source=src/AirfoilSimulation.jl \
  --name=multigrid_trial
```

比較ではスレッド数、ベンチマーク秒数、設定を揃えてください。既存の計測結果を上書きしない、固有の名前を指定します。

## 計算規模

付属の[`setting.dat`](setting.dat)は、384×144格子、10000ステップ、迎え角20度、レイノルズ数500のサンプル設定です。完全実行には長時間を要する場合があるため、動作確認ではステップ数`NC`を小さくして実行してください。

## ライセンス

本プロジェクトはMITライセンスで公開しています。詳細は[`LICENSE`](LICENSE)を参照してください。
