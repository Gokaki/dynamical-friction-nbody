"""Compare a saved satellite orbit with a Chandrasekhar circular-orbit closure and render particle views."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from pathlib import Path
SAT_ORBIT_PATH = Path('sat_orbit.dat')
SNAPSHOTS_PATH = Path('snapshots.dat')
G_CGS = 6.6743e-08
MSUN = 1.989e+33
PC_CM = 3.086e+18
KPC_CM = 1000.0 * PC_CM
SEC_PER_YR = 365.25 * 86400.0
SEC_PER_MYR = 1000000.0 * SEC_PER_YR
T_UNIT = 'Myr'
R_UNIT = 'kpc'
SAVE_TR_FIG = True
TR_FIG_PATH = 'tR_sim_vs_theory.png'
TR_FIGSIZE = (8, 5)
TR_DPI = 180
TR_TITLE = 't–R: Simulation vs Chandrasekhar theory (Plummer, circular-orbit closure)'
TR_XLIM = None
TR_YLIM = None
M1_MSUN = 1000000000000.0
R_HALF_KPC = 90.0
M2_MSUN = 880000000.0
R_HALF_TO_A = 1.30477
USE_PLUMMER_SIGMA = True
SIGMA_CONST_KMS = None
LN_LAMBDA_MODE = 'phys'
LN_LAMBDA_CONST = 3.0
BMAX_MODE = 'R'
BMIN_MODE = 'b90'
EPS_PC = 100.0
DT_THEORY_S = None
TMAX_THEORY_S = None
USE_SIM_INITIAL_R = True
R0_OVERRIDE_KPC = None
R_STOP_FRACTION = 0.01
OUT_GIF_3D = 'view_3d_speed.gif'
OUT_GIF_TOP = 'view_topdown_speed.gif'
PLOT_RANGE_PC = 220000.0
FPS = 17
MAX_FRAMES = None
S_HOST = 1.0
S_SAT = 40.0
ALPHA_HOST = 0.15
ALPHA_SAT = 1.0
CMAP = 'viridis'
PER_FRAME_COLOR_SCALE = False

def to_time_unit(t_s: np.ndarray) -> np.ndarray:
    """Convert seconds to the configured plotting time unit."""
    u = T_UNIT.lower()
    if u == 's':
        return t_s
    if u == 'myr':
        return t_s / SEC_PER_MYR
    if u == 'gyr':
        return t_s / (1000.0 * SEC_PER_MYR)
    raise ValueError(f'Invalid T_UNIT: {T_UNIT}')

def to_r_unit(r_cm: np.ndarray) -> np.ndarray:
    """Convert centimetres to the configured plotting length unit."""
    u = R_UNIT.lower()
    if u == 'cm':
        return r_cm
    if u == 'pc':
        return r_cm / PC_CM
    if u == 'kpc':
        return r_cm / KPC_CM
    raise ValueError(f'Invalid R_UNIT: {R_UNIT}')

def read_sat_orbit_min(path: Path) -> dict:
    """Read step, time in seconds and satellite radius in cm from the three-column orbit file."""
    if not path.exists():
        raise FileNotFoundError(f'File not found: {path}')
    data = np.genfromtxt(path, comments='#')
    if data.size == 0:
        raise RuntimeError('sat_orbit.dat is empty or malformed.')
    if data.ndim == 1:
        data = data[None, :]
    if data.shape[1] < 3:
        raise RuntimeError('sat_orbit.dat needs columns step, time, radius.')
    out = {'step': data[:, 0].astype(int), 't_s': data[:, 1].astype(float), 'R_cm': data[:, 2].astype(float)}
    return out

def plummer_a_cm_from_rhalf(r_half_kpc: float) -> float:
    """Convert the Plummer half-mass radius in kpc to its scale radius in cm: r_half=1.30477*a."""
    return r_half_kpc * KPC_CM / R_HALF_TO_A

def plummer_rho_cgs(r_cm: float, M_g: float, a_cm: float) -> float:
    """Plummer density in g/cm^3: 3*M/(4*pi*a^3)*(1+r^2/a^2)^(-5/2)."""
    x2 = (r_cm / a_cm) ** 2
    return 3.0 * M_g / (4.0 * np.pi * a_cm ** 3) * (1.0 + x2) ** (-2.5)

def plummer_sigma_cgs(r_cm: float, M_g: float, a_cm: float) -> float:
    """Isotropic one-dimensional Jeans dispersion in cm/s: sigma^2=G*M/(6*a)*(1+r^2/a^2)^(-1/2)."""
    x2 = (r_cm / a_cm) ** 2
    sig2 = G_CGS * M_g / (6.0 * a_cm) * (1.0 + x2) ** (-0.5)
    return float(np.sqrt(max(0.0, sig2)))

def plummer_vcirc_cgs(r_cm: float, M_g: float, a_cm: float) -> float:
    """Circular speed in cm/s: v_c^2=G*M*r^2/(r^2+a^2)^(3/2)."""
    r2 = r_cm * r_cm
    denom = (r2 + a_cm * a_cm) ** 1.5
    if denom <= 0.0:
        return 0.0
    vc2 = G_CGS * M_g * r2 / denom
    return float(np.sqrt(max(0.0, vc2)))
SQRT_PI = float(np.sqrt(np.pi))

def chandra_F_of_X(X: float) -> float:
    """Maxwellian factor: erf(X)-2*X*exp(-X^2)/sqrt(pi)."""
    import math
    X = float(X)
    return float(math.erf(X) - 2.0 * X / SQRT_PI * np.exp(-X * X))

def ln_lambda_value(r_cm: float, v_cms: float, M2_g: float, a_cm: float) -> float:
    """Calculate the Coulomb logarithm using the selected constant or impact-parameter prescription."""
    mode = LN_LAMBDA_MODE.lower()
    if mode == 'const':
        return float(LN_LAMBDA_CONST)
    if mode != 'phys':
        raise ValueError(f'Invalid LN_LAMBDA_MODE: {LN_LAMBDA_MODE}')
    bm = BMAX_MODE.lower()
    if bm == 'r':
        bmax = float(r_cm)
    elif bm == 'a':
        bmax = float(a_cm)
    elif bm in ('min(r,a)', 'min'):
        bmax = float(min(r_cm, a_cm))
    else:
        raise ValueError(f'Invalid BMAX_MODE: {BMAX_MODE}')
    eps_cm = float(EPS_PC) * PC_CM
    if v_cms > 0.0:
        b90 = float(G_CGS * M2_g / (v_cms * v_cms))
    else:
        b90 = np.inf
    bmin_mode = BMIN_MODE.lower()
    if bmin_mode == 'b90':
        bmin = b90
    elif bmin_mode == 'soft':
        bmin = eps_cm
    elif bmin_mode in ('max(soft,b90)', 'max'):
        bmin = max(eps_cm, b90)
    else:
        raise ValueError(f'Invalid BMIN_MODE: {BMIN_MODE}')
    if bmax <= 0.0 or bmin <= 0.0:
        return 0.0
    ratio = bmax / bmin
    if ratio <= 1.0:
        return 0.0
    return float(np.log(ratio))

def a_df_cgs(r_cm: float, M1_g: float, M2_g: float, a_cm: float) -> float:
    """Return the Chandrasekhar acceleration magnitude, using v=v_c and X=v/(sqrt(2)*sigma)."""
    R = float(r_cm)
    if R <= 0.0:
        return 0.0
    v = plummer_vcirc_cgs(R, M1_g, a_cm)
    if v <= 0.0:
        return 0.0
    rho = plummer_rho_cgs(R, M1_g, a_cm)
    if SIGMA_CONST_KMS is not None:
        sigma = float(SIGMA_CONST_KMS) * 100000.0
    else:
        if not USE_PLUMMER_SIGMA:
            raise RuntimeError('Velocity dispersion is undefined: enable USE_PLUMMER_SIGMA or set SIGMA_CONST_KMS.')
        sigma = plummer_sigma_cgs(R, M1_g, a_cm)
    if sigma <= 0.0:
        return 0.0
    X = v / (np.sqrt(2.0) * sigma)
    FX = chandra_F_of_X(X)
    lnL = ln_lambda_value(R, v, M2_g, a_cm)
    a = 4.0 * np.pi * G_CGS ** 2 * M2_g * rho * lnL * FX / (v * v)
    return float(a)

def dRdt_circular_ode(r_cm: float, M1_g: float, M2_g: float, a_cm: float) -> float:
    """Circular-orbit closure: dR/dt=(-M2*R*a_df)/(d(M2*R*v_c)/dR), with a numerical radial derivative."""
    R = float(r_cm)
    if R <= 0.0:
        return 0.0
    a = a_df_cgs(R, M1_g, M2_g, a_cm)
    v = plummer_vcirc_cgs(R, M1_g, a_cm)
    L = M2_g * R * v
    dr = max(1e-06 * a_cm, 1e-06 * R)
    Rp = R + dr
    Rm = max(1e-12, R - dr)
    vp = plummer_vcirc_cgs(Rp, M1_g, a_cm)
    vm = plummer_vcirc_cgs(Rm, M1_g, a_cm)
    Lp = M2_g * Rp * vp
    Lm = M2_g * Rm * vm
    dLdR = (Lp - Lm) / (Rp - Rm)
    if dLdR == 0.0:
        return 0.0
    dLdt = -M2_g * R * a
    return float(dLdt / dLdR)

def integrate_R_theory(R0_cm: float, t0_s: float, tmax_s: float, dt_s: float, M1_g: float, M2_g: float, a_cm: float) -> tuple[np.ndarray, np.ndarray]:
    """Integrate the circular-closure radius equation using midpoint RK2 and return time/radius arrays."""
    if dt_s <= 0.0:
        raise ValueError('dt_s must be positive.')
    n = int(np.floor((tmax_s - t0_s) / dt_s)) + 1
    t_arr = np.zeros(n, dtype=float)
    R_arr = np.zeros(n, dtype=float)
    t_arr[0] = float(t0_s)
    R_arr[0] = float(R0_cm)
    R_stop = float(R0_cm) * float(R_STOP_FRACTION)
    for i in range(1, n):
        ti = t_arr[i - 1]
        Ri = R_arr[i - 1]
        if Ri <= R_stop:
            t_arr[i:] = ti + dt_s * np.arange(1, n - i + 1)
            R_arr[i:] = Ri
            break
        k1 = dRdt_circular_ode(Ri, M1_g, M2_g, a_cm)
        Rmid = Ri + 0.5 * dt_s * k1
        k2 = dRdt_circular_ode(Rmid, M1_g, M2_g, a_cm)
        Rn = Ri + dt_s * k2
        R_arr[i] = max(float(Rn), 0.0)
        t_arr[i] = ti + dt_s
    return (t_arr, R_arr)

def plot_tR_sim_vs_theory():
    sim = read_sat_orbit_min(SAT_ORBIT_PATH)
    t_sim_s = sim['t_s']
    R_sim_cm = sim['R_cm']
    M1_g = float(M1_MSUN) * MSUN
    M2_g = float(M2_MSUN) * MSUN
    a_cm = plummer_a_cm_from_rhalf(float(R_HALF_KPC))
    if DT_THEORY_S is None:
        dt_list = np.diff(t_sim_s)
        dt_theory = float(np.median(dt_list)) if dt_list.size > 0 else 1.0
    else:
        dt_theory = float(DT_THEORY_S)
    if TMAX_THEORY_S is None:
        tmax_theory = float(np.max(t_sim_s))
    else:
        tmax_theory = float(TMAX_THEORY_S)
    if USE_SIM_INITIAL_R:
        R0_cm = float(R_sim_cm[0])
    else:
        if R0_OVERRIDE_KPC is None:
            raise ValueError('Set R0_OVERRIDE_KPC when USE_SIM_INITIAL_R is false.')
        R0_cm = float(R0_OVERRIDE_KPC) * KPC_CM
    t_th_s, R_th_cm = integrate_R_theory(R0_cm=R0_cm, t0_s=float(t_sim_s[0]), tmax_s=tmax_theory, dt_s=dt_theory, M1_g=M1_g, M2_g=M2_g, a_cm=a_cm)
    t_sim_plot = to_time_unit(t_sim_s)
    R_sim_plot = to_r_unit(R_sim_cm)
    t_th_plot = to_time_unit(t_th_s)
    R_th_plot = to_r_unit(R_th_cm)
    plt.figure(figsize=TR_FIGSIZE, dpi=TR_DPI)
    plt.plot(t_sim_plot, R_sim_plot, lw=2.0, label='Simulation: sat_orbit.dat')
    plt.plot(t_th_plot, R_th_plot, lw=2.0, ls='--', label=f'Theory: Chandrasekhar+circle ODE, lnΛ={LN_LAMBDA_MODE}')
    plt.xlabel(f't [{T_UNIT}]')
    plt.ylabel(f'R [{R_UNIT}]')
    plt.title(TR_TITLE)
    plt.grid(True, alpha=0.1)
    plt.legend()
    if TR_XLIM is not None:
        plt.xlim(TR_XLIM)
    if TR_YLIM is not None:
        plt.ylim(TR_YLIM)
    plt.tight_layout()
    if SAVE_TR_FIG:
        plt.savefig(TR_FIG_PATH)
        print('[OK] saved:', TR_FIG_PATH)
    plt.show()

def read_snapshots_dat(path: Path):
    """Read snapshot headers and seven-column particle rows; return positions, velocities, fixed origin labels and times."""
    if not path.exists():
        raise FileNotFoundError(f'File not found: {path}')
    frames_pos = []
    frames_vel = []
    times = []
    origin_fixed = None
    cur_pos = []
    cur_vel = []
    cur_origin = []
    cur_time = 0.0
    with path.open('r', encoding='utf-8', errors='ignore') as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            if s.startswith('#'):
                if cur_pos:
                    P = np.array(cur_pos, dtype=float)
                    V = np.array(cur_vel, dtype=float)
                    frames_pos.append(P)
                    frames_vel.append(V)
                    times.append(cur_time)
                    if origin_fixed is None:
                        origin_fixed = np.array(cur_origin, dtype=int)
                    cur_pos, cur_vel, cur_origin = ([], [], [])
                parts = s.split()
                if 'time' in parts:
                    idx = parts.index('time')
                    if idx + 1 < len(parts):
                        try:
                            cur_time = float(parts[idx + 1])
                        except Exception:
                            cur_time = 0.0
                continue
            cols = s.split()
            if len(cols) < 7:
                continue
            x, y, z = (float(cols[0]), float(cols[1]), float(cols[2]))
            vx, vy, vz = (float(cols[3]), float(cols[4]), float(cols[5]))
            origin = int(float(cols[6]))
            cur_pos.append([x, y, z])
            cur_vel.append([vx, vy, vz])
            cur_origin.append(origin)
    if cur_pos:
        P = np.array(cur_pos, dtype=float)
        V = np.array(cur_vel, dtype=float)
        frames_pos.append(P)
        frames_vel.append(V)
        times.append(cur_time)
        if origin_fixed is None:
            origin_fixed = np.array(cur_origin, dtype=int)
    if not frames_pos:
        raise RuntimeError('No snapshot frames found; check the input format.')
    return (frames_pos, frames_vel, origin_fixed, np.array(times, dtype=float))

def compute_global_speed_range(frames_vel_cm, origin):
    """Return the host-speed range across all frames for one fixed colour scale."""
    idx_host = np.where(origin == 1)[0]
    if idx_host.size == 0:
        return (0.0, 1.0)
    vmin = np.inf
    vmax = 0.0
    for V in frames_vel_cm:
        VV = V[idx_host]
        sp = np.sqrt(np.sum(VV * VV, axis=1))
        vmin = min(vmin, float(np.min(sp)))
        vmax = max(vmax, float(np.max(sp)))
    if not np.isfinite(vmin):
        vmin = 0.0
    if vmax <= vmin:
        vmax = vmin + 1.0
    return (vmin, vmax)

def _unit(v):
    n = np.linalg.norm(v)
    if n <= 0.0:
        return v
    return v / n

def rotation_matrix_from_a_to_b(a, b):
    """Construct a Rodrigues rotation matrix taking the direction of a to b."""
    a = _unit(np.array(a, dtype=float))
    b = _unit(np.array(b, dtype=float))
    v = np.cross(a, b)
    s = np.linalg.norm(v)
    c = float(np.dot(a, b))
    if s == 0.0:
        if c > 0.0:
            return np.eye(3)
        tmp = np.array([1.0, 0.0, 0.0])
        if abs(a[0]) > 0.9:
            tmp = np.array([0.0, 1.0, 0.0])
        axis = _unit(np.cross(a, tmp))
        K = np.array([[0.0, -axis[2], axis[1]], [axis[2], 0.0, -axis[0]], [-axis[1], axis[0], 0.0]], dtype=float)
        return np.eye(3) + 2.0 * (K @ K)
    v = v / s
    vx, vy, vz = (v[0], v[1], v[2])
    K = np.array([[0.0, -vz, vy], [vz, 0.0, -vx], [-vy, vx, 0.0]], dtype=float)
    R = np.eye(3) + K * s + K @ K * (1.0 - c)
    return R

def make_3d_speed_gif(frames_pos_cm, frames_vel_cm, origin, times_s, vmin_global, vmax_global):
    n_total = len(frames_pos_cm)
    if MAX_FRAMES is None:
        sel = np.arange(n_total, dtype=int)
    else:
        n_use = min(int(MAX_FRAMES), n_total)
        sel = np.linspace(0, n_total - 1, n_use, dtype=int)
    frames_pos_pc = [P / PC_CM for P in frames_pos_cm]
    idx_host = np.where(origin == 1)[0]
    idx_sat = np.where(origin == 2)[0]
    fig = plt.figure(figsize=(7.2, 7.2))
    ax = fig.add_subplot(111, projection='3d')
    fig.patch.set_facecolor('white')
    ax.set_facecolor('white')
    R = float(PLOT_RANGE_PC)
    ax.set_xlim(-R, R)
    ax.set_ylim(-R, R)
    ax.set_zlim(-R, R)
    ax.set_xlabel('X [pc]')
    ax.set_ylabel('Y [pc]')
    ax.set_zlabel('Z [pc]')
    ax.view_init(elev=25, azim=-55)
    host_sc = ax.scatter([], [], [], s=S_HOST, c=[], cmap=CMAP, alpha=ALPHA_HOST, vmin=vmin_global, vmax=vmax_global)
    sat_sc = ax.scatter([], [], [], s=S_SAT, c='red', alpha=ALPHA_SAT)
    mappable = plt.cm.ScalarMappable(cmap=CMAP)
    mappable.set_clim(vmin_global, vmax_global)
    cbar = plt.colorbar(mappable, ax=ax, shrink=0.75, pad=0.02)
    cbar.set_label('|v| [cm/s]')

    def update(k):
        i = sel[k]
        P = frames_pos_pc[i]
        V = frames_vel_cm[i]
        if idx_host.size > 0:
            Ph = P[idx_host]
            Vh = V[idx_host]
            sp = np.sqrt(np.sum(Vh * Vh, axis=1))
            if PER_FRAME_COLOR_SCALE:
                host_sc.set_clim(float(np.min(sp)), float(np.max(sp)))
            host_sc._offsets3d = (Ph[:, 0], Ph[:, 1], Ph[:, 2])
            host_sc.set_array(sp)
        if idx_sat.size > 0:
            Ps = P[idx_sat]
            sat_sc._offsets3d = (Ps[:, 0], Ps[:, 1], Ps[:, 2])
        t_myr = times_s[i] / SEC_PER_MYR
        ax.set_title(f'3D view | host speed-colored | t={t_myr:.3f} Myr')
        return (host_sc, sat_sc)
    from matplotlib.ticker import MaxNLocator, FuncFormatter
    for axis in ([ax.xaxis, ax.yaxis, ax.zaxis] if hasattr(ax, 'zaxis') else [ax.xaxis, ax.yaxis]):
        axis.set_major_locator(MaxNLocator(5))
        axis.set_major_formatter(FuncFormatter(lambda value, position: f'{value / 1000:g}'))
    ax.set_xlabel(ax.get_xlabel().replace('[pc]', '[kpc]'))
    ax.set_ylabel(ax.get_ylabel().replace('[pc]', '[kpc]'))
    if hasattr(ax, 'zaxis'):
        ax.set_zlabel(ax.get_zlabel().replace('[pc]', '[kpc]'))
    ani = FuncAnimation(fig, update, frames=len(sel), interval=int(1000 / FPS), blit=False)
    ani.save(OUT_GIF_3D, writer=PillowWriter(fps=int(FPS)), dpi=140)
    plt.close(fig)
    print('[OK] saved:', OUT_GIF_3D)

def make_topdown_speed_gif(frames_pos_cm, frames_vel_cm, origin, times_s, vmin_global, vmax_global):
    n_total = len(frames_pos_cm)
    if MAX_FRAMES is None:
        sel = np.arange(n_total, dtype=int)
    else:
        n_use = min(int(MAX_FRAMES), n_total)
        sel = np.linspace(0, n_total - 1, n_use, dtype=int)
    idx_host = np.where(origin == 1)[0]
    idx_sat = np.where(origin == 2)[0]
    if idx_sat.size == 0:
        raise RuntimeError('No satellite particle with origin==2 found.')
    P0 = frames_pos_cm[0]
    V0 = frames_vel_cm[0]
    rs = P0[idx_sat[0]]
    vs = V0[idx_sat[0]]
    n = np.cross(rs, vs)
    if np.linalg.norm(n) <= 0.0:
        n = np.array([0.0, 0.0, 1.0], dtype=float)
    Rmat = rotation_matrix_from_a_to_b(n, np.array([0.0, 0.0, 1.0], dtype=float))
    fig = plt.figure(figsize=(7.2, 7.2))
    ax = plt.gca()
    fig.patch.set_facecolor('white')
    ax.set_facecolor('white')
    Rview_pc = float(PLOT_RANGE_PC)
    ax.set_xlim(-Rview_pc, Rview_pc)
    ax.set_ylim(-Rview_pc, Rview_pc)
    ax.set_xlabel("X' [pc]")
    ax.set_ylabel("Y' [pc]")
    ax.grid(True, ls=':', alpha=0.35)
    host_sc = ax.scatter([], [], s=S_HOST, c=[], cmap=CMAP, alpha=ALPHA_HOST, vmin=vmin_global, vmax=vmax_global, edgecolors='none')
    sat_sc = ax.scatter([], [], s=S_SAT, c='red', alpha=ALPHA_SAT, edgecolors='none')
    mappable = plt.cm.ScalarMappable(cmap=CMAP)
    mappable.set_clim(vmin_global, vmax_global)
    cbar = plt.colorbar(mappable, ax=ax, shrink=0.8, pad=0.02)
    cbar.set_label('|v| [cm/s]')

    def update(k):
        i = sel[k]
        P = frames_pos_cm[i]
        V = frames_vel_cm[i]
        P_rot = (Rmat @ P.T).T
        Pp = P_rot / PC_CM
        if idx_host.size > 0:
            Ph = Pp[idx_host]
            Vh = V[idx_host]
            sp = np.sqrt(np.sum(Vh * Vh, axis=1))
            if PER_FRAME_COLOR_SCALE:
                host_sc.set_clim(float(np.min(sp)), float(np.max(sp)))
            host_sc.set_offsets(np.column_stack([Ph[:, 0], Ph[:, 1]]))
            host_sc.set_array(sp)
        Ps = Pp[idx_sat]
        sat_sc.set_offsets(np.column_stack([Ps[:, 0], Ps[:, 1]]))
        t_myr = times_s[i] / SEC_PER_MYR
        ax.set_title(f'Top-down | normal to initial orbit plane | t={t_myr:.3f} Myr')
        return (host_sc, sat_sc)
    from matplotlib.ticker import MaxNLocator, FuncFormatter
    for axis in ([ax.xaxis, ax.yaxis, ax.zaxis] if hasattr(ax, 'zaxis') else [ax.xaxis, ax.yaxis]):
        axis.set_major_locator(MaxNLocator(5))
        axis.set_major_formatter(FuncFormatter(lambda value, position: f'{value / 1000:g}'))
    ax.set_xlabel(ax.get_xlabel().replace('[pc]', '[kpc]'))
    ax.set_ylabel(ax.get_ylabel().replace('[pc]', '[kpc]'))
    if hasattr(ax, 'zaxis'):
        ax.set_zlabel(ax.get_zlabel().replace('[pc]', '[kpc]'))
    ani = FuncAnimation(fig, update, frames=len(sel), interval=int(1000 / FPS), blit=False)
    ani.save(OUT_GIF_TOP, writer=PillowWriter(fps=int(FPS)), dpi=140)
    plt.close(fig)
    print('[OK] saved:', OUT_GIF_TOP)

def main():
    if not SAT_ORBIT_PATH.exists():
        raise RuntimeError('sat_orbit.dat is missing; run the simulation first.')
    plot_tR_sim_vs_theory()
    if not SNAPSHOTS_PATH.exists():
        raise RuntimeError('snapshots.dat is missing; run the simulation first.')
    frames_pos_cm, frames_vel_cm, origin, times_s = read_snapshots_dat(SNAPSHOTS_PATH)
    vmin_g, vmax_g = compute_global_speed_range(frames_vel_cm, origin)
    print(f'[INFO] global host speed range: vmin={vmin_g:.3e} cm/s, vmax={vmax_g:.3e} cm/s')
    make_3d_speed_gif(frames_pos_cm, frames_vel_cm, origin, times_s, vmin_g, vmax_g)
    make_topdown_speed_gif(frames_pos_cm, frames_vel_cm, origin, times_s, vmin_g, vmax_g)
    print('[OK] ALL DONE:', TR_FIG_PATH, OUT_GIF_3D, OUT_GIF_TOP)
if __name__ == '__main__':
    main()
