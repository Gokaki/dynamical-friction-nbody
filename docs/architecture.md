[English](#english) · [日本語](#japanese) · [中文](#chinese)

<a id="english"></a>

# Architecture and saved-data workflow

[Usage and existing plots](../README.md) · [Model and comparison equations](model.md)

The workflow generates a numerical experiment, saves its states and plots those local files. Revise the presentation from saved states to keep the simulated realisation fixed.

## Entry points and core functions

| File | Responsibility |
|---|---|
| [scripts/run.py](../scripts/run.py) | Parse bounded run settings, prepare a new directory and write its parameters |
| [src/simulation.py](../src/simulation.py) | Plummer sampling, satellite initialisation, REBOUND evolution and snapshot/orbit writers |
| [scripts/plot.py](../scripts/plot.py) | Select saved output, load its physical parameters and choose PNG/GIF generation |
| [scripts/check_saved_run.py](../scripts/check_saved_run.py) | Check local parameters, finite values, time grids, row counts and origin labels before plotting |
| [src/analysis.py](../src/analysis.py) | DAT readers, Plummer functions, Chandrasekhar comparison, reference integration and plotting |
| [src/legacy_host_satellite.py](../src/legacy_host_satellite.py) | Earlier separate configuration with optional analytic NFW force and speed statistics |
| [src/legacy_speed_views.py](../src/legacy_speed_views.py) | Earlier separate speed-coloured plotting implementation |

Use the legacy modules separately to explore their earlier configurations, including the optional NFW force. Use `scripts/run.py` and `scripts/plot.py` together for the Plummer example documented here.

## Run: parameters to saved states

`scripts/run.py` checks particle count, step count, a positive finite timestep and a snapshot stride dividing the step count. It checks requested work and saved-row limits, then imports `src/simulation.py`. Use `--dry-run` to inspect the resolved settings. A run sets those values on the module, records its physical parameters in `parameters.json` and calls `run_simulation()` in a new directory.

`sample_plummer_positions()` and `sample_plummer_velocities()` create the host realisation. The satellite's circular starting speed uses the analytic enclosed host mass. REBOUND integrates the self-gravitating host and satellite with leapfrog and the configured softening.

The outputs have different jobs:

| Local file | Contents and meaning |
|---|---|
| `parameters.json` | Host/satellite parameters, integration settings and random seed used by this run |
| `snapshots.dat` | Saved positions, velocities and origin labels for particles |
| `sat_orbit.dat` | Step, time and satellite radius relative to the instantaneous host centre of mass |

Origin label `1` identifies host particles; label `2` identifies the satellite. Integration quantities use CGS units; presentation functions convert time and distance for plotting.

## Plot: local records to comparison

`scripts/plot.py` checks the selected local files with `check_saved_run.py` before creating output or allocating animation arrays. It then loads `src/analysis.py` and supplies the run's host mass, satellite mass, radius scale and softening. The analysis functions read that run's DAT files and write to the new plot directory.

`read_sat_orbit_min()` reads the radius record. Analytic Plummer density, velocity dispersion and circular speed enter `a_df_cgs()` and `dRdt_circular_ode()`. `integrate_R_theory()` advances the reference radius by midpoint RK2. `plot_tR_sim_vs_theory()` writes the radius comparison.

The reference uses a circular-orbit closure and a local velocity-distribution approximation to evolve a single radius. The N-body calculation evolves the sampled host and satellite particles. Read the host-centred radius definition when comparing their starting radii.

With `--gifs`, the plot command reads local snapshots, obtains a common host-speed range and calls `make_3d_speed_gif()` and `make_topdown_speed_gif()`. The existing frame selection uses `--max-frames`; playback uses `--fps`, and `--view-radius-kpc` sets the spatial window. Plotting uses the saved N-body states and calculates the analytic comparison for the radius PNG. `plot_settings.json` records the display settings.

## Source, retained example and new output

[examples/short-check/](../examples/short-check/) holds the selected DAT files, parameters, PNG, GIFs and validation record. It is a reference example; new executions write to ignored `outputs/` directories and refuse an existing destination. The example has 64 host particles, one satellite, 24 steps and seven saved snapshots.

[validation.json](../examples/short-check/validation.json) records the saved-state checks and same-configuration comparison. The CLI tests in `tests/test_cli.py` exercise previews, malformed local files, input limits and existing-output preservation. For a long-term inspiral study, compare longer calculations across particle numbers and timesteps.

Change the run CLI settings when comparing numerical resolution or duration. Change physical defaults in `src/simulation.py` when studying another host/satellite setup, and retain the resulting parameter record. Keep the analysis assumptions in `src/analysis.py` consistent with that choice. For a display-only revision, start from the saved DAT files and use a new plot directory.

<a id="japanese"></a>

# 構成と保存データを使う作業の流れ

[使い方と既存の図](../README.md#japanese) · [モデルと比較式](model.md#japanese)

数値実験を実行して状態を保存し、そのローカルファイルから図を作ります。保存状態から表示を修正すれば、同じ粒子配置の計算結果を保ったまま見せ方を変えられます。

## 実行入口と主要関数

| ファイル | 役割 |
|---|---|
| [scripts/run.py](../scripts/run.py) | 実行量を制限する設定を読み、新しいディレクトリを用意してパラメータを保存 |
| [src/simulation.py](../src/simulation.py) | Plummerモデルのサンプリング、衛星の初期化、REBOUNDでの時間発展、スナップショットと軌道の保存 |
| [scripts/plot.py](../scripts/plot.py) | 保存結果と物理パラメータを読み、PNG/GIFの生成を選択 |
| [scripts/check_saved_run.py](../scripts/check_saved_run.py) | 作図前にローカルのパラメータ、有限値、時刻列、行数、起源ラベルを確認 |
| [src/analysis.py](../src/analysis.py) | DAT読み込み、Plummer関数、Chandrasekhar近似との比較、参照式の積分、作図 |
| [src/legacy_host_satellite.py](../src/legacy_host_satellite.py) | 解析的なNFW力と速さの統計を任意で使える以前の独立した設定 |
| [src/legacy_speed_views.py](../src/legacy_speed_views.py) | 速さによる色分け表示の以前の独立した実装 |

NFW力など以前の設定を調べる場合は、legacyモジュールを個別に使ってください。ここで説明するPlummer例には、`scripts/run.py`と`scripts/plot.py`を組み合わせて使います。

## 実行：パラメータから状態の保存まで

`scripts/run.py`は粒子数、ステップ数、正で有限の時間刻み、ステップ数を割り切る保存間隔を確認します。要求された計算量と保存行数の上限を確認した後、`src/simulation.py`をインポートします。`--dry-run`で実際に使う設定を確認できます。実行時にはその値をモジュールに設定し、物理パラメータを`parameters.json`に記録して、新しいディレクトリで`run_simulation()`を呼びます。

`sample_plummer_positions()`と`sample_plummer_velocities()`がホストの粒子配置と速度を生成します。衛星の初期円軌道速度は、ホストの解析モデルのその半径内の質量から求めます。REBOUNDは設定したソフトニングを用い、リープフロッグ法でホストと衛星の自己重力による運動を積分します。

各出力の用途は次のとおりです。

| ローカルファイル | 内容と意味 |
|---|---|
| `parameters.json` | この計算のホスト・衛星パラメータ、積分設定、乱数シード |
| `snapshots.dat` | 粒子の位置、速度、起源ラベルの保存値 |
| `sat_orbit.dat` | ステップ、時刻、その時刻のホスト重心から測った衛星の半径 |

起源ラベル`1`はホスト粒子、`2`は衛星です。積分ではCGS単位系を使い、表示用関数が作図時に時刻と距離を換算します。

## 作図：ローカル記録から比較へ

`scripts/plot.py`は出力先の作成やアニメーション配列の確保に先立ち、`check_saved_run.py`で選んだローカルファイルを確認します。続いて`src/analysis.py`を読み込み、その計算のホスト質量、衛星質量、半径スケール、ソフトニングを渡します。解析関数は対象のDATファイルを読み、新しい作図ディレクトリに結果を書きます。

`read_sat_orbit_min()`が半径の記録を読みます。解析的なPlummer密度、速度分散、円軌道速度を`a_df_cgs()`と`dRdt_circular_ode()`に使います。`integrate_R_theory()`は中点RK2で参照半径を進め、`plot_tR_sim_vs_theory()`が半径の比較図を保存します。

参照モデルは円軌道と局所的な速度分布の近似を使い、1個の半径変数を発展させます。N体計算は、サンプリングしたホスト粒子と衛星粒子を発展させます。初期半径を比較する際は、ホスト重心を基準とする半径の定義を確認してください。

`--gifs`を付けると、作図コマンドがローカルのスナップショットを読み、共通のホスト速さの範囲を求め、`make_3d_speed_gif()`と`make_topdown_speed_gif()`を呼びます。`--max-frames`でフレーム、`--fps`で再生速度、`--view-radius-kpc`で空間の表示範囲を設定します。作図では保存済みのN体状態を使い、半径PNG用に解析的な比較曲線を計算します。表示設定は`plot_settings.json`に残ります。

## ソース、保存例、新しい出力

[examples/short-check/](../examples/short-check/)には、選んだDAT、パラメータ、PNG、GIF、検証記録が入っています。参照用の例として保存しており、新たな実行はGit管理対象外の`outputs/`へ書き込みます。既存の出力先は使用を拒否します。この例はホスト64粒子、衛星1粒子、24ステップ、保存スナップショット7個です。

[validation.json](../examples/short-check/validation.json)には、保存状態の確認と同じ設定での比較を記録しています。`tests/test_cli.py`はプレビュー、不正なローカルファイル、入力上限、既存出力の保護を試験します。長期的な軌道の内向き変化を調べるには、粒子数と時間刻みを変えた、より長い計算を比較してください。

数値分解能や継続時間を比較する場合は実行CLIの設定を変えます。別のホスト・衛星系を調べる場合は`src/simulation.py`の物理設定を変更し、そのパラメータ記録を保ってください。`src/analysis.py`の解析上の仮定も対応させます。表示だけを変える場合は保存DATから始め、新しい作図ディレクトリを使ってください。

<a id="chinese"></a>

# 架构与保存数据的工作流程

[使用方法与已有图像](../README.md#chinese) · [模型与比较公式](model.md#chinese)

流程先生成数值实验、保存状态，再读取本地文件作图。从保存状态修改显示，可以保持同一个模拟粒子实现。

## 入口与主要函数

| 文件 | 职责 |
|---|---|
| [scripts/run.py](../scripts/run.py) | 解析有运行量上限的设置，准备新目录并写入参数 |
| [src/simulation.py](../src/simulation.py) | Plummer采样、卫星初始化、REBOUND演化，以及快照和轨道写入 |
| [scripts/plot.py](../scripts/plot.py) | 选择保存结果，载入其物理参数，选择PNG/GIF输出 |
| [scripts/check_saved_run.py](../scripts/check_saved_run.py) | 作图前检查本地参数、有限值、时间网格、行数和来源标签 |
| [src/analysis.py](../src/analysis.py) | DAT读取、Plummer函数、Chandrasekhar比较、参考方程积分和作图 |
| [src/legacy_host_satellite.py](../src/legacy_host_satellite.py) | 早期独立配置，可选解析NFW引力和宿主速率统计 |
| [src/legacy_speed_views.py](../src/legacy_speed_views.py) | 早期独立的速率着色作图实现 |

需要探索早期配置及可选NFW引力时，单独使用legacy模块。这里记录的Plummer示例配套使用`scripts/run.py`和`scripts/plot.py`。

## 运行：从参数到保存状态

`scripts/run.py`检查粒子数、步数、正且有限的时间步长，以及能整除总步数的快照间隔。它检查请求的计算量和保存行数上限，再导入`src/simulation.py`。用`--dry-run`查看确定后的设置。实际运行会把这些值设入模块，在`parameters.json`中记录物理参数，然后在新目录中调用`run_simulation()`。

`sample_plummer_positions()`和`sample_plummer_velocities()`生成宿主的随机实现。卫星初始圆轨道速率使用宿主解析包围质量。REBOUND采用leapfrog法及设定的软化参数，积分自引力宿主和卫星的运动。

各输出承担不同用途：

| 本地文件 | 内容与含义 |
|---|---|
| `parameters.json` | 本次运行采用的宿主/卫星参数、积分设置与随机种子 |
| `snapshots.dat` | 保存的粒子位置、速度与来源标签 |
| `sat_orbit.dat` | 步数、时间，以及相对于瞬时宿主质心的卫星半径 |

来源标签`1`表示宿主粒子，`2`表示卫星。积分量使用CGS单位；显示函数在作图时换算时间和距离。

## 作图：从本地记录到比较

`scripts/plot.py`先用`check_saved_run.py`检查选定的本地文件，再创建输出或分配动画数组。随后载入`src/analysis.py`，传入本次运行的宿主质量、卫星质量、半径尺度和软化参数。分析函数读取该次DAT文件，写入新的作图目录。

`read_sat_orbit_min()`读取半径记录。解析的Plummer密度、速度弥散和圆轨道速率进入`a_df_cgs()`与`dRdt_circular_ode()`；`integrate_R_theory()`用中点RK2推进参考半径，`plot_tR_sim_vs_theory()`写出半径比较图。

参考模型采用圆轨道假设和局部速度分布近似，演化单个半径变量。N体计算则演化采样的宿主与卫星粒子。比较起始半径时，应阅读以宿主质心为基准的半径定义。

添加`--gifs`后，作图命令读取本地快照，取得统一的宿主速率范围，并调用`make_3d_speed_gif()`与`make_topdown_speed_gif()`。`--max-frames`选择帧，`--fps`控制播放速度，`--view-radius-kpc`设定空间窗口。作图使用保存的N体状态，并为半径PNG计算解析比较曲线；`plot_settings.json`记录显示设置。

## 源码、保留示例与新输出

[examples/short-check/](../examples/short-check/)保存选定的DAT文件、参数、PNG、GIF和验证记录。它是参考示例；新运行写入忽略跟踪的`outputs/`目录，并拒绝已有目标。示例包含64个宿主粒子、一个卫星、24步和7个保存快照。

[validation.json](../examples/short-check/validation.json)记录保存状态检查及同配置比较。`tests/test_cli.py`检查预览、格式有误的本地文件、输入限制和已有输出保护。定量研究长期向内旋进，需要比较不同粒子数和时间步长下更长的计算。

比较数值分辨率或时长时，修改运行CLI设置。研究另一组宿主/卫星配置时，修改`src/simulation.py`中的物理默认值，并保留产生的参数记录；`src/analysis.py`中的分析假设应与之对应。只调整显示时，从已保存DAT文件开始，并使用新作图目录。
