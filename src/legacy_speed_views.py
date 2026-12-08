"""Read particle snapshots and render velocity-coloured spatial and orbital-plane views."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from pathlib import Path
SNAP_PATH = Path('snapshots.dat')
PC_CM = 3.086e+18
SEC_PER_YR = 365.25 * 86400.0
SEC_PER_MYR = 1000000.0 * SEC_PER_YR
OUT_GIF_3D = 'view_3d_speed.gif'
OUT_GIF_TOP = 'view_topdown_speed.gif'
PLOT_RANGE_PC = 420000.0
FPS = 17
MAX_FRAMES = None
S_HOST = 1.0
S_SAT = 40.0
ALPHA_HOST = 0.9
ALPHA_SAT = 1.0
CMAP = 'viridis'
PER_FRAME_COLOR_SCALE = False

def read_snapshots_dat(path: Path):
    """Read snapshot headers and seven-column particle rows; return positions, velocities, fixed origin labels and times."""
    frames_pos = []
    frames_vel = []
    times = []
    origin_locked = None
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
                    if origin_locked is None:
                        origin_locked = np.array(cur_origin, dtype=int)
                    cur_pos, cur_vel, cur_origin = ([], [], [])
                parts = s.split()
                if 'time' in parts:
                    try:
                        cur_time = float(parts[parts.index('time') + 1])
                    except Exception:
                        cur_time = 0.0
                continue
            cols = s.split()
            if len(cols) < 7:
                continue
            x = float(cols[0])
            y = float(cols[1])
            z = float(cols[2])
            vx = float(cols[3])
            vy = float(cols[4])
            vz = float(cols[5])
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
        if origin_locked is None:
            origin_locked = np.array(cur_origin, dtype=int)
    if not frames_pos:
        raise RuntimeError('No snapshot frames found; check the input format.')
    return (frames_pos, frames_vel, origin_locked, np.array(times, dtype=float))

def unit(v):
    n = np.linalg.norm(v)
    if n <= 0:
        return v
    return v / n

def rotation_matrix_from_a_to_b(a, b):
    """Construct a Rodrigues rotation matrix taking the direction of a to b."""
    a = unit(np.array(a, dtype=float))
    b = unit(np.array(b, dtype=float))
    v = np.cross(a, b)
    s = np.linalg.norm(v)
    c = float(np.dot(a, b))
    if s == 0.0:
        if c > 0:
            return np.eye(3)
        tmp = np.array([1.0, 0.0, 0.0])
        if abs(a[0]) > 0.9:
            tmp = np.array([0.0, 1.0, 0.0])
        axis = unit(np.cross(a, tmp))
        K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]], dtype=float)
        return np.eye(3) + 2.0 * (K @ K)
    vx, vy, vz = v / s
    K = np.array([[0, -vz, vy], [vz, 0, -vx], [-vy, vx, 0]], dtype=float)
    R = np.eye(3) + K * s + K @ K * (1.0 - c)
    return R

def compute_global_speed_range(frames_vel, origin):
    """Return the host-speed range across all frames for one fixed colour scale."""
    idx_host = np.where(origin == 1)[0]
    if idx_host.size == 0:
        return (0.0, 1.0)
    vmin = np.inf
    vmax = 0.0
    for V in frames_vel:
        VV = V[idx_host]
        sp = np.sqrt(np.sum(VV * VV, axis=1))
        vmin = min(vmin, float(np.min(sp)))
        vmax = max(vmax, float(np.max(sp)))
    if not np.isfinite(vmin):
        vmin = 0.0
    if vmax <= vmin:
        vmax = vmin + 1.0
    return (vmin, vmax)

def make_3d_speed_gif(frames_pos_cm, frames_vel_cm, origin, times_s, vmin_global, vmax_global):
    n_total = len(frames_pos_cm)
    if MAX_FRAMES is None:
        sel = np.arange(n_total, dtype=int)
    else:
        n_use = min(int(MAX_FRAMES), n_total)
        sel = np.linspace(0, n_total - 1, n_use, dtype=int)
    frames_pos_pc = [frames_pos_cm[i] / PC_CM for i in range(n_total)]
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
        ax.set_title(f'3D | host speed-colored | t={t_myr:.3f} Myr')
        return (host_sc, sat_sc)
    ani = FuncAnimation(fig, update, frames=len(sel), interval=int(1000 / FPS), blit=False)
    ani.save(OUT_GIF_3D, writer=PillowWriter(fps=int(FPS)), dpi=140)
    plt.close(fig)
    print(f'[OK] saved {OUT_GIF_3D}')

def make_topdown_speed_gif(frames_pos_cm, frames_vel_cm, origin, times_s, vmin_global, vmax_global):
    """Rotate the initial satellite orbit normal onto z and plot the corresponding top-down position view."""
    n_total = len(frames_pos_cm)
    if MAX_FRAMES is None:
        sel = np.arange(n_total, dtype=int)
    else:
        n_use = min(int(MAX_FRAMES), n_total)
        sel = np.linspace(0, n_total - 1, n_use, dtype=int)
    idx_host = np.where(origin == 1)[0]
    idx_sat = np.where(origin == 2)[0]
    if idx_sat.size == 0:
        raise RuntimeError('No origin==2 satellite found to define the orbital plane.')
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
    ax.set_xlabel("X' [pc] (orbit plane)")
    ax.set_ylabel("Y' [pc] (orbit plane)")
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
        ax.set_title(f'Top-down (normal to orbit plane) | t={t_myr:.3f} Myr')
        return (host_sc, sat_sc)
    ani = FuncAnimation(fig, update, frames=len(sel), interval=int(1000 / FPS), blit=False)
    ani.save(OUT_GIF_TOP, writer=PillowWriter(fps=int(FPS)), dpi=140)
    plt.close(fig)
    print(f'[OK] saved {OUT_GIF_TOP}')

def main():
    if not SNAP_PATH.exists():
        raise RuntimeError('snapshots.dat is missing; run the simulation first.')
    frames_pos_cm, frames_vel_cm, origin, times_s = read_snapshots_dat(SNAP_PATH)
    vmin_g, vmax_g = compute_global_speed_range(frames_vel_cm, origin)
    print(f'[INFO] global host speed range: vmin={vmin_g:.3e} cm/s, vmax={vmax_g:.3e} cm/s')
    make_3d_speed_gif(frames_pos_cm, frames_vel_cm, origin, times_s, vmin_g, vmax_g)
    make_topdown_speed_gif(frames_pos_cm, frames_vel_cm, origin, times_s, vmin_g, vmax_g)
    print('DONE.')
if __name__ == '__main__':
    main()
