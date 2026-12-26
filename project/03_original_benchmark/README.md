# Airfoil Simulation ベンチマーク

このディレクトリでは、シミュレーションコードの処理時間、メモリ使用量、完全実行時間、SOR反復回数を計測します。候補実装を保存済み基準および過去の計測結果と比較し、再現可能なレポートとして残せます。

## 概要

- 計測対象: 設定読み込み、配列確保、メッシュ生成、時間積分、圧力ソルバー、境界処理、出力、再開処理、完全実行
- 基準レポート: `results/baseline/benchmark.txt`
- 候補レポート: `results/<実験名>/benchmark.txt`
- 比較レポート: `results/<実験名>/comparison.txt`
- 計測環境: ベンチマーク用Juliaプロジェクトと`BENCHMARK_SECONDS`

候補コードはこのディレクトリ外にあるファイルも指定できます。相対パスはコマンドを実行した作業ディレクトリから解決されます。

既定の候補は[`src/3ME_experiment_improved.jl`](src/3ME_experiment_improved.jl)、既定の基準は`../01_Porting_code_from_fortran/3ME_experiment_improved.jl`です。

入力データは基準実装があるディレクトリの[`setting.dat`](../01_Porting_code_from_fortran/setting.dat)と[`clark_y.dat`](../01_Porting_code_from_fortran/clark_y.dat)を使用し、各計測で一時ディレクトリへコピーします。

## 1. 初回セットアップ

リポジトリのルートから、ベンチマーク用プロジェクトに移動して依存パッケージを準備します。

```sh
cd project/03_original_benchmark
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

## 2. 基準データを一度だけ取得する

最初に既定の基準コードを計測し、レポートを保存します。

```sh
julia --project=. benchmark.jl --record-baseline
```

この実行では、既定の基準コードをベンチマーク用プロジェクトで計測し、`results/baseline/benchmark.txt` に保存します。以後の通常計測ではこのレポートを読み込むため、基準コードは再計測されません。

基準ファイルがすでにある状態で `--record-baseline` を実行すると、上書きせずエラーになります。基準を意図的に更新するときは `--replace-baseline` を指定してください。このオプションは基準の再計測と置き換えを行います。

```sh
julia --project=. benchmark.jl --replace-baseline
```

既存の基準もあとから履歴比較できるよう残したい場合は、更新前に別名でコピーしてください。`benchmark.txt` というファイル名で `results/` 以下に置くと、次回以降の履歴比較対象になります。

```sh
mkdir -p results/baseline-before-update
cp results/baseline/benchmark.txt \
   results/baseline-before-update/benchmark.txt
julia --project=. benchmark.jl --replace-baseline
```

別のコードを基準にする場合は、基準を記録するときにパスを指定します。

```sh
julia --project=. benchmark.jl --record-baseline \
  --baseline-source /path/to/reference.jl
```

`--baseline` も `--baseline-source` と同じ指定として使用できます。基準レポートの保存先は常に `results/baseline/benchmark.txt` です。

## 3. 候補コードを名前付きで計測する

CPUスレッド数と実行環境のCPU affinityを揃える場合は、使用するコア数に合わせて環境変数と`taskset`を指定します。

```sh
JULIA_NUM_THREADS=16 taskset -c 0-15 julia --project=. benchmark.jl
```

基準レポートを作成した後、候補コードを指定して計測します。

ベンチマークディレクトリからリポジトリルートの候補を指定する例:

```sh
julia --project=. benchmark.jl \
  --source ../../src/AirfoilSimulation.jl \
  --name cache-layout-v2
```

`--source` を省略した場合は `src/3ME_experiment_improved.jl` が候補になります。`--name` には英数字、ピリオド、`_`、`-` を使用できます。名前は `baseline` にできず、同名の実験結果がすでにある場合は上書きせずエラーになります。

この例では、次の2つのファイルが作成されます。

```text
results/
├── baseline/
│   └── benchmark.txt
└── cache-layout-v2/
    ├── benchmark.txt
    └── comparison.txt
```

- `benchmark.txt`: 候補コードの生の計測結果、環境情報、設定、機械可読の時間データ
- `comparison.txt`: 保存済み基準と過去のベンチマーク結果との比較

`--name` を省略すると `run-yyyymmdd-HHMMSS` 形式の名前が自動で付けられます。実験内容が分かる名前を指定すると、結果を後から探しやすくなります。

## 4. ベンチマーク用ディレクトリ以外から実行する

`--project` にベンチマーク用プロジェクトを、続けて `benchmark.jl` にその絶対パスを指定します。候補コードも絶対パスで指定すれば、現在の作業ディレクトリに依存せず実行できます。

リポジトリのルートから実行する例:

```sh
JULIA_NUM_THREADS=16 BENCHMARK_SECONDS=5 taskset -c 0-15 \
  julia --project=project/03_original_benchmark \
  project/03_original_benchmark/benchmark.jl \
  --source src/AirfoilSimulation.jl \
  --name cpu-16core
```

```sh
julia --project=/path/to/Airfoil_simulation/project/03_original_benchmark \
  /path/to/Airfoil_simulation/project/03_original_benchmark/benchmark.jl \
  --source /path/to/my-experiments/3ME_experiment_improved.jl \
  --name my-experiment
```

相対パスで指定した `--source` や `--baseline-source` は、コマンドを実行した時点の作業ディレクトリから解決されます。パスに空白が含まれる場合は、シェルで引用符を付けてください。

### CUDA GPU 版を CPU コア数 4 / 16 で計測する

CUDA.jl 版は `src/AirfoilSimulation_GPU.jl` を `--source` で指定します。`JULIA_NUM_THREADS` と `taskset` を同じコア数に合わせると、Julia の CPU スレッド数とプロセスの CPU affinity を揃えられます。V100 など GPU が見える環境で、以下をリポジトリのルートから実行してください。

リポジトリのルートからNVIDIA GPU版を計測する例:

```sh
JULIA_NUM_THREADS=16 BENCHMARK_SECONDS=5 taskset -c 0-15 \
  julia --project=project/03_original_benchmark \
  project/03_original_benchmark/benchmark.jl \
  --source src/AirfoilSimulation_GPU.jl \
  --name gpu-16core
```

実行前に`using CUDA; CUDA.functional()`が`true`を返すことを確認してください。GPUのデバイス権限、ドライバー、CUDA.jlの互換性が揃っている必要があります。複数のGPU計測は同時ではなく順番に実行し、同じGPUと同じコア数で比較してください。

#### V100でGPU版を16スレッド計測する手順

以下はリポジトリルートから実行します。ベンチマーク用環境だけではGPUソースが使う`HDF5`を解決できない場合があるため、`JULIA_LOAD_PATH`にルート環境を加えます。依存関係やManifestを変更する必要はありません。

まずCUDAが利用可能であることを確認します。

```sh
JULIA_LOAD_PATH="$PWD:@:@v#.#:@stdlib" \
JULIA_NUM_THREADS=16 \
CUDA_HOME=/usr/local/cuda-12.9 \
JULIA_CUDA_USE_BINARYBUILDER=false \
julia --project=project/03_original_benchmark \
  -e 'using CUDA; @assert CUDA.functional()'
```

続けて正式ベンチマークを実行します。

```sh
JULIA_LOAD_PATH="$PWD:@:@v#.#:@stdlib" \
JULIA_NUM_THREADS=16 \
CUDA_HOME=/usr/local/cuda-12.9 \
JULIA_CUDA_USE_BINARYBUILDER=false \
BENCHMARK_SECONDS=5 \
taskset -c 0-15 julia --project=project/03_original_benchmark \
  project/03_original_benchmark/benchmark.jl \
  --source src/AirfoilSimulation_GPU.jl \
  --name gpu-v100-16T-example
```

`--name`は英数字・ピリオド・`_`・`-`のみを使い、既存結果と重ならない名前に置き換えてください。入力設定と翼データはベンチマークスクリプトが既定の基準ディレクトリから一時作業領域へコピーします。完了後は`project/03_original_benchmark/results/<実験名>/benchmark.txt`と`comparison.txt`を確認します。比較時はJulia・GPU・スレッド数・CPU affinity・入力条件・`BENCHMARK_SECONDS`を揃え、`main()`のBenchmarkTools中央値と、別項目として記録される完全な逐次実行時間を混同しないでください。1回の正式実行で各タイミング項目のBenchmarkTools測定と逐次計測が行われます。複数候補を比較する場合は同じGPUを共有する重い処理を止め、ベンチマークを同時実行しないでください。

GPU 版は計算配列をデバイス上に保持します。時系列へ記録しないステップでは診断値の計算・転送を省き、フィールド出力はGPU上で8列をまとめてから1回でホストへ転送します。数値形式の生成は `JULIA_NUM_THREADS` に従ってCPU側で並列化し、ファイルは行順を保って書き込みます。マルチグリッド内では不要な残差書き込みを省き、補正後の境界更新を補正カーネルに統合しています。圧力ソルバは反復回数を保つため、各サイクルの収束判定を続けます。

残差カーネルはセルごとの残差を一時値として計算し、CUDAブロックごとの最大値を共有メモリで縮約します。各セルの残差配列への書き込みは行わず、続く最終縮約と収束状態の更新もGPU上で行います。圧力基準値も残差カーネルで更新します。収束判定は各V-cycleで行い、反復回数を変えません。予測子境界条件はRHS計算カーネルへ統合し、UBCの圧力ゴーストセル更新は境界ごとにスレッドへ分散しました。係数粗視化はCPU版と同じ境界係数式を使っています。

現在の圧力ソルバーはCUDA Graphのconditional WHILE nodeでV-cycleを反復します。残差縮約カーネルがGPU上で収束条件とcycle上限を評価し、次のcycleを続けるかもGPU上で決めます。反復継続判断のためのCPU読み戻し・同期はありません。通常のsolveでは終了後に結果を取得し、`run_simulation`経路では反復結果をGPU履歴に蓄積して診断同期時にまとめて回収します。

最細マルチグリッド格子の作業配列を `s.PHI` と共有し、各圧力解法の前後に行っていたGPU内配列コピーを除きました。CUDA Graph初回構築時のウォームアップだけは、解の初期値を一時退避して復元します。2ステップCPU/GPU比較では反復回数と状態差は従来の範囲を保ちました。4スレッドの NUM=200 `fs2!` 中央値は5秒計測で変更前 `7.657 ms`、変更後 `7.893 ms`、短時間の再計測では `7.709 ms` で、計測誤差を超える高速化は確認できていません。この変更はGPU内コピー削減として残し、速度向上とは扱いません。

過去には2 V-cycle分をバッチ化するCUDA Graph候補も計測しました。その候補は後のconditional WHILE方式に置き換わっており、下記の2-cycle比較値は現行コードの測定値ではありません。過去候補の5秒計測ではNUM=200の `fs2!` 中央値が4スレッド `7.182 ms`、16スレッド `7.190 ms` で、単一V-cycle Graph版の `7.657 ms`、`7.687 ms` と比べてそれぞれ約6.2%、約6.5%短縮しました。`main()` 中央値も4スレッド `1.515秒`、16スレッド `1.358秒` で、単一V-cycle Graph版の `1.585秒`、`1.429秒` より約4.4%、約5.0%短縮しました。SOR回数は両候補で `108/127/19/20` です。過去候補のレポートは [`4スレッド`](results/cuda12_9_gpu_4core_graphbatch2_final/benchmark.txt) と [`16スレッド`](results/cuda12_9_gpu_16core_graphbatch2_final/benchmark.txt) にあります。

最粗格子の平滑化を16回から8回にする候補は、最初の4つのSOR回数が `163/192/23/17` に変化し、圧力計算も遅くなったため採用していません。SORを色ごとの半数セルだけ起動する候補も、反復回数は維持しましたが NUM=200 の `fs2!` 中央値が `8.488 ms` となり、通常版の約 `7.66 ms` より遅いため採用していません。実験レポートは `results/cuda12_9_gpu_4core_coarse8/` と `results/cuda12_9_gpu_4core_sorcompact/` にあります。

SORの各辺ゴーストは対応する境界セルだけが書き込みます。辺ごとにアドレスが一意で角のゴーストはこの経路で更新しないため、同色スレッド同士の書き込み先は重なりません。赤・黒の各色は別々のカーネルとして同一ストリーム上で順序付けます。

予測子とSORは第1配列次元をx方向に対応させた2D CUDAブロックで起動し、`div/mod` による1D添字復元を避けます。粗いマルチグリッド段では格子サイズに応じてブロック内スレッド数を減らします。SORの共有メモリタイルもV100で試しましたが、4コアの圧力計算が2Dグローバルメモリ版の `1.196 s` から `1.266 s` に遅くなったため採用していません。比較レポートは `results/cuda12_9_gpu_4core_sorshared/` にあります。

2026-12-04 に `IG=384, JG=144, NC=200, NG=5` で、残差縮約・RHS融合・UBC境界並列化まで適用した候補を測定しました。完全な逐次実行の4スレッド値は全体 `1.962 s`（圧力計算 `1.104 s`、UBCと定期出力 `0.497 s`）、16スレッド値は全体 `1.812 s`（圧力計算 `1.129 s`、UBCと定期出力 `0.329 s`）でした。計測ノイズを含む単回の逐次実行値なので、反復した `BenchmarkTools` 結果も併記すると、`main()` 中央値は4スレッド `1.585 s`、16スレッド `1.429 s` です。`fs2!` の NUM=200 中央値はそれぞれ `7.657 ms` と `7.687 ms` で、差は小さくCPUスレッド数による改善はほぼありません。反復数は両方ともステップ1/2/100/200で `108/127/19/20` となり、基準と一致しました。基準 `MultiGrid_03_4T` の逐次全体 `1.751 s`、圧力計算 `0.854 s`、UBCと定期出力 `0.814 s` に対し、16スレッド版の全体は約3.5%遅く、圧力計算は約32%遅く、UBCと定期出力は約60%短縮です。計測レポートは `results/cuda12_9_gpu_4core_finalfusion/` と `results/cuda12_9_gpu_16core_finalfusion/` にあります。

CPU版とGPU版を同じ初期条件で2ステップ実行した比較では、出力ファイルはいずれも `5,806,080` バイトでした。ファイルの完全一致はせず、最初の差は表示最下位桁でした。状態配列の最大絶対差は `U=5.11e-15`、`P=1.33e-13` でした。したがって、現状は浮動小数点許容誤差内で一致し、テキスト出力のビット単位一致は保証しません。

## 5. 比較レポートの見方

比較レポートは候補コードの計測後に作成され、以下を比較します。

1. 候補コードと `results/baseline/benchmark.txt`
2. 候補コードと `results/` 以下に保存されている過去のベンチマークレポート（基準レポート自体は除く）

新しい名前付き実験の `benchmark.txt` に加えて、従来の `benchmark-*.txt` 形式のレポートも履歴として読み込みます。比較可能な測定項目について、候補時間、比較対象時間、差分率を表示します。差分率は `(候補時間 / 比較対象時間 - 1) × 100` で、**プラスは候補が遅い、マイナスは候補が速い**ことを示します。

計測時間は Julia のバージョン、CPU、スレッド数、設定値に影響されます。比較レポートには環境情報も記録されるため、履歴と条件が異なる場合はその点を考慮してください。既定の入力データは `../01_Porting_code_from_fortran/setting.dat` と `clark_y.dat` で、実行時に一時ディレクトリへコピーされます。候補コードの置き場所を変えても、これらの入力データの場所は変わりません。

### 同じ条件で計測する

各ベンチマーク対象の計測時間は `BENCHMARK_SECONDS` で変更できます（既定値は5秒）。

```sh
BENCHMARK_SECONDS=15 julia --project=. benchmark.jl \
  --source /path/to/3ME_experiment_improved.jl \
  --name cache-layout-v2-15s
```

この値はベンチマーク対象ごとの目安であり、実行全体の上限時間ではありません。完全なシミュレーションや逐次計測も実行するため、処理には時間がかかる場合があります。基準と候補を比較する際は Julia のバージョン、CPU、スレッド数、入力設定、`BENCHMARK_SECONDS` を揃え、他の重い処理を避けて実行してください。

## 6. 計測内容

`BenchmarkTools` によって、設定ファイル読み込み、配列確保、メッシュ生成、初期・後続ステップの速度予測と圧力計算、境界条件、出力処理、再開用データの読み書き、完全な `main()` 実行を計測します。変更状態を使う計測では、各サンプルの前に同じ入力状態を複製します。出力処理は一時ディレクトリを使い、ディレクトリ準備・後片付けは計測時間に含めません。

加えて、完全なシミュレーションを一度逐次実行し、実際に変化する計算状態で各処理の合計時間と全体に占める割合を計測します。SOR反復回数もレポートに記録します。

## 7. プロファイル

CPU、アロケーション、型安定性の調査には `profile.jl` を使用します。

```sh
julia --project=. profile.jl
```

レポートには主要関数の `@code_warntype`、代表的な1ステップおよび完全な `main()` のCPUプロファイル、1ステップのアロケーションプロファイルが含まれます。完全実行の反復数は `PROFILE_REPEATS`（既定値1）、アロケーションのサンプリング率は `ALLOC_SAMPLE_RATE`（既定値0.001）で変更できます。

```sh
PROFILE_REPEATS=2 ALLOC_SAMPLE_RATE=0.005 \
  julia --project=. profile.jl
```

プロファイルには計測オーバーヘッドがあるため、最適化箇所の特定に使用し、性能差の判定には通常のベンチマークを使用してください。`seedin!` は再開用ユーティリティとして調査対象ですが、既定の `main()` からは呼び出されません。

## 再現性

比較対象が異なる場合は、結果を直接比較しないでください。レポートにはJuliaバージョン、CPU、スレッド数、計算条件、`BENCHMARK_SECONDS`が記録されます。比較前に次の条件を揃えます。

- 同じ候補ソースと基準ソース
- 同じJuliaバージョン、CPU、スレッド数
- 同じ設定ファイルと翼形状データ
- 同じ`BENCHMARK_SECONDS`
- 十分にアイドル状態の実行環境

各候補の名前は実験内容が分かる文字列を付け、既存レポートを上書きしないでください。

## ライセンス

ベンチマーク環境を含む本リポジトリはMITライセンスで公開しています。詳細はリポジトリルートの[`LICENSE`](../../LICENSE)を参照してください。
