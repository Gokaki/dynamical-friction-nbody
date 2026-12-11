[English](#english) · [日本語](#japanese) · [中文](#chinese)

<a id="english"></a>

# Model and comparison

## Plummer initial conditions

For host mass `M` and scale radius `a`, the spherical model has:

```text
M(<r) = M*r^3/(r^2+a^2)^(3/2)
rho(r) = 3*M/(4*pi*a^3)*(1+r^2/a^2)^(-5/2)
r_half = 1.30477*a
```

Positions use the inverse radial CDF and isotropic directions. Speeds use rejection sampling of `q=v/v_escape`, with probability proportional to `q^2*(1-q^2)^(7/2)`. Velocity directions are isotropic. The paired simulation uses random seed 42.

The satellite is a single massive particle. Its initial position lies on the positive x axis, and its initial velocity points along positive y. Its speed is calculated from the host's analytic enclosed mass. The N-body host is a finite random realisation of that analytic distribution.

## Radius output

`sat_orbit.dat` records `step`, `time [s]` and `radius [cm]`. Radius is measured relative to the instantaneous mass-weighted centre of the host particles. `snapshots.dat` contains the position, velocity and an `origin` label for each particle. Label 1 identifies the host, and label 2 identifies the satellite.

The finite realisation's host centre can differ from the analytic origin. This matters when comparing the initial radius and interpreting small-particle examples.

## Chandrasekhar approximation

The comparison uses a local Maxwellian factor:

```text
F(X) = erf(X) - 2*X*exp(-X^2)/sqrt(pi)
X = v/(sqrt(2)*sigma)
a_df = 4*pi*G^2*M_sat*rho*ln(Lambda)*F(X)/v^2
```

It uses the analytic Plummer density and one-dimensional velocity dispersion, and takes `v` to be the circular speed. The torque changes `L(R)=M_sat*R*v_c(R)`, producing a one-dimensional radius equation. The code integrates that equation by midpoint RK2. The Coulomb logarithm can be constant or based on selected maximum and minimum impact-parameter prescriptions.

This is a comparison model with a circular-orbit closure. Its assumptions differ from the evolving finite N-body realisation. The curve should be interpreted alongside the initial conditions, actual orbit and numerical settings.

## Running the calculation

Use `scripts/run.py` to select a small run and save its physical parameters. Importing `src/simulation.py` defines its functions; execution starts when the run entry point calls `run_simulation()`. Each run requires a fresh output directory.

<a id="japanese"></a>

# モデルと比較

## Plummerモデルの初期条件

ホストの質量を`M`、スケール半径を`a`とすると、球対称モデルは次の式で表されます。

```text
M(<r) = M*r^3/(r^2+a^2)^(3/2)
rho(r) = 3*M/(4*pi*a^3)*(1+r^2/a^2)^(-5/2)
r_half = 1.30477*a
```

位置は半径の累積分布関数の逆関数と等方的な方向から生成します。速さは`q=v/v_escape`を用い、`q^2*(1-q^2)^(7/2)`に比例する確率による棄却法で抽出します。速度の方向も等方的です。対応するシミュレーションでは乱数シード42を使います。

衛星は1個の大質量粒子です。初期位置をx軸の正方向、初速度をy軸の正方向に置き、その速さはホストの解析モデルのその半径内の質量から計算します。N体計算のホストは、この解析的分布から有限個の粒子を無作為に生成したものです。

## 半径の出力

`sat_orbit.dat`には`step`、`time [s]`、`radius [cm]`を記録します。半径は、その時刻のホスト粒子の質量重み付き重心から測ります。`snapshots.dat`は各粒子の位置、速度、`origin`ラベルを保存します。ラベル1はホスト、2は衛星です。

有限個の粒子からなるホストの重心は、解析モデルの原点からずれることがあります。初期半径を比較するときや少粒子の例を解釈するときは、この違いを考慮してください。

## Chandrasekharの近似

比較には、局所的なMaxwell速度分布を仮定した次の因子を使います。

```text
F(X) = erf(X) - 2*X*exp(-X^2)/sqrt(pi)
X = v/(sqrt(2)*sigma)
a_df = 4*pi*G^2*M_sat*rho*ln(Lambda)*F(X)/v^2
```

解析的なPlummer密度と1次元速度分散を使い、`v`には円軌道速度を代入します。トルクによって`L(R)=M_sat*R*v_c(R)`が変化することから、半径に関する1次元の方程式を得ます。コードはこの方程式を中点法のRK2で積分します。クーロン対数は定数とするか、選択したインパクトパラメータの最大値・最小値の設定から計算できます。

この比較モデルでは円軌道を仮定して方程式を閉じています。その仮定は、時間とともに変化する有限粒子のN体モデルとは異なります。曲線は初期条件、実際の軌道、数値設定と併せて解釈してください。

## 計算の実行

`scripts/run.py`で小規模な計算を選び、物理パラメータを保存します。`src/simulation.py`をインポートすると関数が定義され、実行用スクリプトが`run_simulation()`を呼ぶと計算が始まります。計算ごとに新しい出力ディレクトリが必要です。

<a id="chinese"></a>

# 模型与比较

## Plummer初始条件

宿主系统质量为`M`、尺度半径为`a`时，球对称模型满足：

```text
M(<r) = M*r^3/(r^2+a^2)^(3/2)
rho(r) = 3*M/(4*pi*a^3)*(1+r^2/a^2)^(-5/2)
r_half = 1.30477*a
```

位置通过径向累积分布函数的逆函数和各向同性方向生成。速率使用`q=v/v_escape`，按正比于`q^2*(1-q^2)^(7/2)`的概率进行拒绝采样。速度方向也各向同性。成对保留的模拟脚本使用随机种子42。

卫星是一个大质量粒子，初始位置在x轴正向，初速度沿y轴正向。速率由宿主解析模型的包围质量计算。N体模拟中的宿主是从该解析分布生成的有限粒子随机实现。

## 半径输出

`sat_orbit.dat`记录`step`、`time [s]`和`radius [cm]`。半径相对于当时宿主粒子的质量加权质心测量。`snapshots.dat`保存每个粒子的位置、速度和`origin`标签；标签1表示宿主，标签2表示卫星。

有限粒子实现的宿主质心可能偏离解析模型原点。比较初始半径和解释少粒子示例时，需要考虑这个差别。

## Chandrasekhar近似

比较使用局部Maxwell速度分布对应的因子：

```text
F(X) = erf(X) - 2*X*exp(-X^2)/sqrt(pi)
X = v/(sqrt(2)*sigma)
a_df = 4*pi*G^2*M_sat*rho*ln(Lambda)*F(X)/v^2
```

模型采用解析的Plummer密度和一维速度弥散，并把`v`取为圆轨道速率。力矩改变`L(R)=M_sat*R*v_c(R)`，由此得到关于半径的一维方程，代码用中点RK2法积分。库仑对数可以取常数，也可以根据所选的最大、最小碰撞参数计算。

这个比较模型通过圆轨道假设封闭方程，其假设与随时间演化的有限粒子N体实现不同。解读曲线时，应同时检查初始条件、实际轨道和数值设置。

## 运行计算

使用`scripts/run.py`选择小规模计算并保存物理参数。导入`src/simulation.py`时定义函数；运行入口调用`run_simulation()`时才开始计算。每次运行都需要新的输出目录。
