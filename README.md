[English](#english) · [日本語](#japanese) · [中文](#chinese)

<a id="english"></a>

# Dynamical friction in a Plummer host

This study follows one massive satellite particle moving through a sampled, self-gravitating Plummer host. It saves particle snapshots and the satellite's distance from the host centre of mass, then compares that radius with a Chandrasekhar dynamical-friction approximation using a circular-orbit closure.

The study ran from October 2025 to February 2026 and is part of my [celestial mechanics studies](https://github.com/Gokaki/galaxy-phase-space-lab/blob/main/docs/celestial-mechanics.md). Its Plummer host and satellite-orbit comparison have their own initial conditions and outputs; the [interactive HTML project](https://github.com/Gokaki/galaxy-phase-space-lab) presents a separately saved cluster experiment and runnable disk examples.

[Architecture and file/data flow](docs/architecture.md)

I used the project to study how the physical model determines the initial conditions and the resulting orbit. I defined the model comparisons, calculation workflow and result checks, and inspected the trajectories and plots. AI helps me write and check code, making it easier to test and revise those choices.

## Who this is for

Use the saved example or run a small calculation to compare the satellite's N-body orbit with an analytic dynamical-friction approximation. Read the host-centred radius definition and reference assumptions alongside the curves: their difference depends on the sampled host and numerical settings as well as the physical model.

## Follow one calculation from inputs to plots

1. Open the [saved radius comparison](examples/short-check/tR_sim_vs_theory.png), [parameters](examples/short-check/parameters.json) and [short-run checks](examples/short-check/validation.json) before installing anything. The example is already included.
2. Read [the model notes](docs/model.md), especially the host-centred radius and the circular-orbit closure used by the analytic comparison.
3. Run the commands below into fresh directories. `scripts/run.py` creates the sampled host and satellite, integrates them, and writes `snapshots.dat`, `sat_orbit.dat` and `parameters.json`.
4. Run `scripts/plot.py` on that directory to compare the stored radius with the analytic curve. Add its documented `--gifs` option to inspect velocity-coloured particle views. Plotting reads the saved files, so changing display choices does not require rerunning the simulation.
5. For another comparison, change particle count, steps or snapshot stride and choose a fresh directory.

| Input | Reader action | Output |
|---|---|---|
| Host/satellite parameters, random seed and run settings | Generate the host and integrate with REBOUND | Particle snapshots and the satellite's host-centred radius |
| Saved parameters and orbit | Evaluate the Plummer/Chandrasekhar comparison | Radius-versus-time PNG |
| Saved position/velocity snapshots | Render velocity-coloured views | 3D and orbital-plane GIFs |

The existing animations are retained results from the small example:

![Velocity-coloured particles in the retained 3D example](examples/short-check/view_3d_speed.gif)

![Velocity-coloured particles in the retained orbital-plane example](examples/short-check/view_topdown_speed.gif)

Both animations have seven saved frames. Their corresponding radius plot appears below.

## Choices that make iteration inspectable

Separate simulation and plotting entry points let a reader revise a view using stored snapshots. The plot entry point reads the run's parameter file, keeping its host mass and softening tied to the selected data. Fresh output directories and exclusive creation retain earlier results.

The small-example views were revised because the initial markers were faint and labels overlapped. Larger markers, an oblique 3D camera, kpc tick labels and slower playback make the retained particle motion easier to inspect. The plotting changes preserved the theoretical numerical functions and radius-comparison image, as recorded in the preparation checks.


## Run a small example

Use Python with the packages in `requirements.txt`:

```sh
python -m pip install -r requirements.txt
python scripts/run.py --particles 64 --steps 24 --snapshot-stride 4 --output outputs/check-001 --dry-run
python scripts/run.py --particles 64 --steps 24 --snapshot-stride 4 --output outputs/check-001
python scripts/plot.py outputs/check-001 --output outputs/plots-001 --dry-run
python scripts/plot.py outputs/check-001 --output outputs/plots-001
```

Choose a fresh destination for each new calculation or set of plots. `run.py` writes `snapshots.dat`, `sat_orbit.dat` and `parameters.json`; `plot.py` writes the radius comparison. Add `--gifs` for the velocity-coloured 3D and orbital-plane animations.

Use `--dry-run` to inspect the selected settings and output path first. The run preview reports the simulated duration in seconds, saved particle rows and particle pairs multiplied by integration steps. The last quantity helps compare requested work; actual elapsed time depends on the machine. The defaults limit that product to 10,000,000 and snapshot rows to 250,000. Reduce particle count or steps, increase the snapshot stride, or explicitly adjust `--max-pair-steps` and `--max-snapshot-rows` after inspecting the preview.

To make a short animation from the saved run:

```sh
python scripts/plot.py outputs/check-001 --gifs --max-frames 20 --fps 3 --view-radius-kpc 220 --output outputs/views-001 --dry-run
python scripts/plot.py outputs/check-001 --gifs --max-frames 20 --fps 3 --view-radius-kpc 220 --output outputs/views-001
```

`--max-frames` selects evenly spaced saved frames including the endpoints; `--fps` controls playback. The view radius is the half-width of each spatial axis, and particles outside that box are clipped. These settings change the view of the saved states. The PNG and GIFs are written with `plot_settings.json` in the new output directory.

Before rendering, the plot entry checks saved parameters, row counts, finite values and times. With `--gifs`, it also checks every particle row and origin label. Errors identify the local file and, where applicable, its line. DAT inputs are limited to 64 MiB each and 250,000 input rows by default; use `--max-input-mib` and `--max-input-rows` to select explicit limits. Pillow keeps animation frames in memory, so start with a small frame limit when inspecting a large saved run.


## Recorded example and checks

![Short-run radius comparison](examples/short-check/tR_sim_vs_theory.png)

The saved [small example](examples/short-check/) has 64 host particles, one satellite, 24 steps and seven snapshots. The paired outputs are byte-identical to the original script run with those same reduced settings. Independent calculations from the saved snapshots give a maximum relative total-energy drift of `1.87e-9` and linear-momentum drift of `1.52e-15`. The orbit-file radius exactly matches the satellite distance from the host centre of mass recomputed from those snapshots.

The GIFs and [numerical record](examples/short-check/validation.json) are saved alongside the data. For a quantitative long-term inspiral study, compare longer runs across particle counts, timesteps and softening lengths while keeping the initial-condition choices documented.

## Model

The retained paired scripts use a host mass of `1e12 Msun`, Plummer half-mass radius of `90 kpc`, satellite mass of `8.8e8 Msun` and initial satellite radius of `90 kpc`. The satellite starts tangentially at the circular speed from the host's enclosed Plummer mass. All integration quantities use CGS units. The leapfrog integration uses a common `100 pc` softening.

The original study configuration contains 6,500 host particles and 31,000 steps with `dt=1.2e13 s`. The CLI above selects the bounded example explicitly while preserving the model parameters. See [the model notes](docs/model.md) for sampling, the reference approximation and the output definitions.

## Retained implementation

- [`src/simulation.py`](src/simulation.py): actual Plummer sampling, satellite initialisation, REBOUND evolution and data writers from the paired study.
- [`src/analysis.py`](src/analysis.py): actual orbit reader, analytic host functions, Coulomb-logarithm choices, circular-closure integration and plotting.
- [`src/legacy_host_satellite.py`](src/legacy_host_satellite.py): earlier configurable host/satellite experiment with an optional external NFW potential and host speed statistics.
- [`src/legacy_speed_views.py`](src/legacy_speed_views.py): earlier velocity-coloured spatial and orbital-plane views.
- `scripts/`: bounded execution and plotting entry points.

Run the CLI and saved-file checks with `python -m unittest discover -s tests -v`.


## Software

Python and NumPy prepare and read the model data. [REBOUND](https://rebound.hanno-rein.de/) provides the N-body integrator; Matplotlib and Pillow produce plots and GIFs. Upstream software retains its authorship and licences. A licence for this project's own materials has not yet been selected.

<a id="japanese"></a>

# Plummerホスト内の力学的摩擦

Plummerモデルから生成した粒子集団をホストとし、その自己重力を考慮して、1個の大質量衛星粒子の運動を追います。粒子スナップショットとホスト重心からの衛星の距離を保存し、その半径を、円軌道を仮定したChandrasekharの力学的摩擦近似と比較します。

2025年10月から2026年2月まで取り組んだ、私の[天体力学の学習](https://github.com/Gokaki/galaxy-phase-space-lab/blob/main/docs/celestial-mechanics.md)の一部です。このPlummerホストと衛星軌道の比較には、HTMLの例とは別の初期条件と出力があります。[対話的なHTML表示のプロジェクト](https://github.com/Gokaki/galaxy-phase-space-lab)は、別に保存した銀河団の実験と、実行可能な円盤計算例を扱います。

[構成とファイル・データの流れ](docs/architecture.md#japanese)

物理モデルが初期条件とその後の軌道をどう決めるかを学ぶために、このプロジェクトを使いました。モデルの比較、計算の流れ、結果の確認方法を定め、軌道と図を確認しました。AIにはコードの作成と確認を手伝ってもらい、こうした選択を試して修正しています。

## 想定する使い方

保存例または小規模な計算を使い、衛星のN体軌道と解析的な力学的摩擦近似を比較できます。曲線と併せて、ホスト重心を基準とする半径の定義と参照モデルの仮定を読んでください。曲線の差には物理モデルに加え、サンプリングしたホストと数値設定も影響します。

## 入力から作図まで一つの計算をたどる

1. インストール前に、同梱の[半径比較図](examples/short-check/tR_sim_vs_theory.png)、[パラメータ](examples/short-check/parameters.json)、[短時間計算の確認記録](examples/short-check/validation.json)を開いてください。
2. [モデルの説明](docs/model.md#japanese)、特にホスト重心から測る半径と解析的な比較で使う円軌道の仮定を確認してください。
3. 以下のコマンドを新しいディレクトリに対して実行します。`scripts/run.py`がホストと衛星を生成して積分し、`snapshots.dat`、`sat_orbit.dat`、`parameters.json`を書きます。
4. そのディレクトリに`scripts/plot.py`を使い、保存半径と解析曲線を比較します。説明されている`--gifs`を加えると、速さで色分けした粒子を確認できます。作図は保存ファイルを読むため、表示だけを変更するときにシミュレーションをやり直す必要はありません。
5. 別の比較では、粒子数、ステップ数、スナップショット間隔を変え、新しいディレクトリを選んでください。

| 入力 | 操作 | 出力 |
|---|---|---|
| ホスト・衛星のパラメータ、乱数シード、実行設定 | ホストを生成しREBOUNDで積分 | 粒子スナップショット、ホスト重心からの衛星の半径 |
| 保存したパラメータと軌道 | Plummer/Chandrasekharの比較を計算 | 半径の時間変化PNG |
| 保存した位置・速度スナップショット | 速さで色分けした表示を描画 | 3Dと軌道面のGIF |

以下は小規模な保存例から作成したアニメーションです。

![保存例の速さで色分けした3D粒子表示](examples/short-check/view_3d_speed.gif)

![保存例の速さで色分けした軌道面表示](examples/short-check/view_topdown_speed.gif)

どちらも保存フレームは7枚です。対応する半径の図は下にあります。

## 変更と比較を確認しやすくする選択

シミュレーションと作図の入口を分け、保存スナップショットを使って表示を修正できるようにしました。作図の入口は対象計算のパラメータファイルを読み、ホスト質量とソフトニングを選んだデータに対応させます。新しい出力ディレクトリと排他的なファイル作成によって、以前の結果を残します。

最初のマーカーが薄くラベルが重なっていたため、小規模例の表示を修正しました。マーカーを大きくし、3Dカメラを斜めに置き、kpc単位の目盛りと遅めの再生を使い、粒子の運動を見やすくしました。準備時の確認記録では、作図変更後も理論計算の関数と半径比較画像は保たれています。

## 小規模な例を実行

Pythonと`requirements.txt`のパッケージを使います。

```sh
python -m pip install -r requirements.txt
python scripts/run.py --particles 64 --steps 24 --snapshot-stride 4 --output outputs/check-001 --dry-run
python scripts/run.py --particles 64 --steps 24 --snapshot-stride 4 --output outputs/check-001
python scripts/plot.py outputs/check-001 --output outputs/plots-001 --dry-run
python scripts/plot.py outputs/check-001 --output outputs/plots-001
```

計算または作図ごとに、新しい出力先を選んでください。`run.py`は`snapshots.dat`、`sat_orbit.dat`、`parameters.json`を、`plot.py`は半径比較図を書きます。`--gifs`を追加すると、速さで色分けした3Dと軌道面のアニメーションを作ります。

最初に`--dry-run`で設定と出力先を確認してください。実行プレビューは、シミュレーションの継続時間を秒単位で示し、保存する粒子行数と「粒子ペア数×積分ステップ数」を表示します。後者は要求計算量の比較に使えますが、実際の所要時間はマシンによって変わります。既定の上限は、この積が10,000,000、スナップショットが250,000行です。プレビューを確認し、粒子数やステップ数を減らす、保存間隔を広げる、または`--max-pair-steps`と`--max-snapshot-rows`を明示的に調整してください。

保存済みの計算から短いアニメーションを作る例です。

```sh
python scripts/plot.py outputs/check-001 --gifs --max-frames 20 --fps 3 --view-radius-kpc 220 --output outputs/views-001 --dry-run
python scripts/plot.py outputs/check-001 --gifs --max-frames 20 --fps 3 --view-radius-kpc 220 --output outputs/views-001
```

`--max-frames`は両端を含む等間隔の保存フレームを選び、`--fps`は再生速度を設定します。表示半径は各空間軸の半幅で、範囲外の粒子は切り取られます。これらは保存状態の見せ方を変える設定です。新しい出力ディレクトリにはPNG、GIF、`plot_settings.json`が保存されます。

描画前に、作図入口は保存パラメータ、行数、有限値、時刻を確認します。`--gifs`では全粒子の行と起源ラベルも確認します。エラーは対象のローカルファイルと、該当する場合は行番号を示します。DAT入力は既定で各64 MiB、250,000入力行までです。`--max-input-mib`と`--max-input-rows`で上限を明示できます。Pillowはアニメーションフレームをメモリに保持するため、大きな保存結果を見るときは少ないフレーム数から始めてください。

## 保存例と確認記録

![短時間計算の半径比較](examples/short-check/tR_sim_vs_theory.png)

保存した[小規模例](examples/short-check/)はホスト64粒子、衛星1粒子、24ステップ、スナップショット7個です。同じ縮小設定で元スクリプトを実行した結果と、対応する出力はバイト単位で一致しました。保存スナップショットから独立に計算した全エネルギーの最大相対ドリフトは`1.87e-9`、線形運動量のドリフトは`1.52e-15`でした。軌道ファイルの半径は、スナップショットから再計算したホスト重心と衛星の距離に完全に一致します。

GIFと[数値記録](examples/short-check/validation.json)をデータと共に保存しています。長期的な内向きの軌道変化を定量的に調べるには、初期条件を記録し、粒子数、時間刻み、ソフトニング長を変えた長時間計算を比較してください。

## モデル

保存した一対のスクリプトでは、ホスト質量`1e12 Msun`、Plummer半質量半径`90 kpc`、衛星質量`8.8e8 Msun`、衛星初期半径`90 kpc`を使います。衛星の初速度は接線方向で、ホストのPlummerモデルのその半径内の質量から求める円軌道速度です。積分量は全てCGS単位で、リープフロッグ積分では共通の`100 pc`ソフトニングを使います。

元の研究設定はホスト6,500粒子、31,000ステップ、`dt=1.2e13 s`です。上のCLIでは物理パラメータを保ったまま、計算量を制限した例を明示的に選びます。サンプリング、参照近似、出力定義は[モデルの説明](docs/model.md#japanese)を参照してください。

## 保存した実装

- [`src/simulation.py`](src/simulation.py)：対応する研究スクリプトのPlummerサンプリング、衛星初期化、REBOUNDによる発展、データ保存。
- [`src/analysis.py`](src/analysis.py)：軌道読み込み、解析的なホスト関数、クーロン対数の選択、円軌道を仮定した参照積分、作図。
- [`src/legacy_host_satellite.py`](src/legacy_host_satellite.py)：任意の外部NFWポテンシャルとホストの速さ統計を含む、以前の設定可能なホスト・衛星実験。
- [`src/legacy_speed_views.py`](src/legacy_speed_views.py)：以前の速さで色分けした空間・軌道面の表示。
- `scripts/`：実行量を制限した計算と作図の入口。

CLIと保存ファイルの確認は`python -m unittest discover -s tests -v`で実行できます。

## 使用ソフトウェア

PythonとNumPyでモデルデータを準備・読み込みします。[REBOUND](https://rebound.hanno-rein.de/)がN体積分を、MatplotlibとPillowが図とGIFの生成を担当します。上流ソフトウェアの著作者とライセンスは保持されています。このプロジェクト自体のコード・資料のライセンスは未選定です。

<a id="chinese"></a>

# Plummer宿主中的动力学摩擦

本研究追踪一个大质量卫星粒子在采样生成的自引力Plummer宿主系统中的运动。程序保存粒子快照和卫星到宿主质心的距离，再把该半径与采用圆轨道假设的Chandrasekhar动力学摩擦近似比较。

研究进行于2025年10月至2026年2月，是我的[天体力学学习](https://github.com/Gokaki/galaxy-phase-space-lab/blob/main/docs/celestial-mechanics.md)的一部分。Plummer宿主与卫星轨道比较有独立的初始条件和输出；[交互式HTML项目](https://github.com/Gokaki/galaxy-phase-space-lab)展示另一份已保存的星系团实验及可运行的圆盘示例。

[架构与文件、数据流程](docs/architecture.md#chinese)

我用这个项目学习物理模型如何决定初始条件及之后的轨道。我确定模型比较、计算流程和结果检查，查看轨迹与图像。AI帮助我编写和检查代码，方便试验和修改这些选择。

## 适合怎样使用

使用保存示例或运行小规模计算，可以比较卫星的N体轨道和解析动力学摩擦近似。阅读曲线时，同时查看以宿主质心为基准的半径定义和参考模型假设；曲线差别既受物理模型影响，也取决于采样生成的宿主和数值设置。

## 从输入到图像，跟随一次计算

1. 安装软件前，先打开已包含的[半径比较图](examples/short-check/tR_sim_vs_theory.png)、[参数](examples/short-check/parameters.json)和[短计算检查](examples/short-check/validation.json)。
2. 阅读[模型说明](docs/model.md#chinese)，特别是宿主质心半径定义，以及解析比较采用的圆轨道假设。
3. 向新目录运行下列命令。`scripts/run.py`生成宿主与卫星、进行积分，并写出`snapshots.dat`、`sat_orbit.dat`和`parameters.json`。
4. 对该目录运行`scripts/plot.py`，比较保存的半径和解析曲线。按说明添加`--gifs`，查看按速率着色的粒子。作图读取保存文件，因此调整显示不必重跑模拟。
5. 进行另一组比较时，改变粒子数、步数或快照间隔，并选用新目录。

| 输入 | 读者操作 | 输出 |
|---|---|---|
| 宿主/卫星参数、随机种子与运行设置 | 生成宿主并用REBOUND积分 | 粒子快照与相对于宿主质心的卫星半径 |
| 保存的参数与轨道 | 计算Plummer/Chandrasekhar比较 | 半径随时间变化的PNG |
| 保存的位置、速度快照 | 绘制按速率着色的视图 | 3D与轨道平面GIF |

下面的动画保留自小规模示例：

![保留示例中按速率着色的三维粒子](examples/short-check/view_3d_speed.gif)

![保留示例中按速率着色的轨道平面粒子](examples/short-check/view_topdown_speed.gif)

两段动画均有7个保存帧，对应半径图见下文。

## 方便检查修改过程的选择

模拟和作图采用独立入口，读者可以从保存快照修改视图。作图入口读取本次运行的参数文件，使宿主质量和软化参数始终对应所选数据。新的输出目录和排他创建文件保留了之前的结果。

小规模示例的初始标记较淡、标签相互遮挡，因此修改了显示：增大标记、使用斜向3D视角、添加kpc刻度并降低播放速度，让粒子运动更容易查看。准备阶段的检查记录表明，这些作图调整保留了理论数值函数和半径比较图像。

## 运行小规模示例

使用Python及`requirements.txt`中的包：

```sh
python -m pip install -r requirements.txt
python scripts/run.py --particles 64 --steps 24 --snapshot-stride 4 --output outputs/check-001 --dry-run
python scripts/run.py --particles 64 --steps 24 --snapshot-stride 4 --output outputs/check-001
python scripts/plot.py outputs/check-001 --output outputs/plots-001 --dry-run
python scripts/plot.py outputs/check-001 --output outputs/plots-001
```

每次新计算或作图都选择新目标。`run.py`写出`snapshots.dat`、`sat_orbit.dat`和`parameters.json`；`plot.py`写出半径比较图。加上`--gifs`可生成按速率着色的3D与轨道平面动画。

先用`--dry-run`检查所选设置和输出路径。运行预览报告模拟时长（秒）、保存的粒子行数，以及粒子对的数量乘以积分步数。最后一项用于比较请求的计算量，实际耗时取决于机器。默认上限分别是粒子对的数量与步数的乘积10,000,000和250,000快照行。检查预览后，可以减少粒子数或步数、增大快照间隔，或显式调整`--max-pair-steps`与`--max-snapshot-rows`。

从保存运行生成短动画：

```sh
python scripts/plot.py outputs/check-001 --gifs --max-frames 20 --fps 3 --view-radius-kpc 220 --output outputs/views-001 --dry-run
python scripts/plot.py outputs/check-001 --gifs --max-frames 20 --fps 3 --view-radius-kpc 220 --output outputs/views-001
```

`--max-frames`选择包含首尾的等间隔保存帧；`--fps`控制播放速度。视图半径是每个空间轴的半宽，超出盒子范围的粒子会被裁掉。这些设置改变保存状态的显示。PNG与GIF连同`plot_settings.json`写入新的输出目录。

渲染前，作图入口检查保存参数、行数、有限值和时间。使用`--gifs`时，还检查每个粒子行和来源标签。错误指出本地文件，并在适用时给出行号。DAT输入默认每个文件最多64 MiB、250,000输入行；可用`--max-input-mib`与`--max-input-rows`显式设置上限。Pillow把动画帧留在内存中，查看较大运行时应先限制帧数。

## 保留示例与检查

![短计算的半径比较](examples/short-check/tR_sim_vs_theory.png)

已保存的[小规模示例](examples/short-check/)包含64个宿主粒子、一个卫星、24步和7个快照。对应输出与原始脚本采用相同缩小设置时的结果逐字节相同。从保存快照独立计算得到的最大相对总能量漂移为`1.87e-9`，线动量漂移为`1.52e-15`。轨道文件中的半径与从快照重新计算的卫星到宿主质心距离完全一致。

GIF和[数值记录](examples/short-check/validation.json)与数据一同保存。定量研究长期向内旋进时，应记录初始条件的选择，并比较不同粒子数、时间步长和软化长度的更长运行。

## 模型

保留的一对脚本采用宿主质量`1e12 Msun`、Plummer半质量半径`90 kpc`、卫星质量`8.8e8 Msun`及初始卫星半径`90 kpc`。卫星初速度沿切向，速率取自宿主Plummer包围质量对应的圆轨道速率。所有积分量使用CGS单位；leapfrog积分使用统一的`100 pc`软化长度。

原研究配置包含6,500个宿主粒子、31,000步和`dt=1.2e13 s`。上面的CLI明确选择有计算量限制的示例，同时保留物理参数。[模型说明](docs/model.md#chinese)给出了采样、参考近似和输出定义。

## 保留的实现

- [`src/simulation.py`](src/simulation.py)：成对研究脚本中的实际Plummer采样、卫星初始化、REBOUND演化及数据写入。
- [`src/analysis.py`](src/analysis.py)：实际轨道读取、解析宿主函数、库仑对数选择、圆轨道假设下的参考积分和作图。
- [`src/legacy_host_satellite.py`](src/legacy_host_satellite.py)：早期可配置的宿主/卫星实验，含可选外部NFW势和宿主速率统计。
- [`src/legacy_speed_views.py`](src/legacy_speed_views.py)：早期按速率着色的空间及轨道平面显示。
- `scripts/`：有运行量限制的执行与作图入口。

使用`python -m unittest discover -s tests -v`运行CLI和保存文件检查。

## 软件

Python和NumPy准备并读取模型数据；[REBOUND](https://rebound.hanno-rein.de/)提供N体积分器，Matplotlib与Pillow生成图像和GIF。上游软件保留其作者身份和许可证。本项目自身代码与材料的许可证尚未选定。
