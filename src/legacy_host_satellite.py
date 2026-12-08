"""Legacy Plummer host and single satellite experiment with an optional external NFW potential."""
import numpy as np
import rebound
from pathlib import Path
G_CGS = 6.6743e-08
MSUN = 1.989e+33
PC = 3.086e+18
KPC = 1000.0 * PC
OVERWRITE = False
N1 = 6000
M1_MSUN = 1000000000000.0
R_HOST_KPC = 100.0
HOST_COLD_START = False
M2_MSUN = 1000000000.0
R0_KPC = 100.0
SAT_POS_DIR = np.array([1.0, 0.0, 0.0], dtype=float)
SAT_VEL_DIR = np.array([0.0, 1.0, 0.0], dtype=float)
AUTO_SET_SAT_SPEED = True
SAT_SPEED_FACTOR = 0.5
USE_ENCLOSED_MASS_FOR_INIT_SPEED = False
USE_DM = False
DM_RS_KPC = 10.0
DM_RHO0_G_CM3 = 1e-25
DM_EPS_PC = 0.0
INTEGRATOR = 'leapfrog'
dt = 80000000000000.0
steps = 50000
snapshot_stride = 255
EPS_PC = 100.0
FN_SNAP = 'snapshots.dat'
FN_STAT = 'host_speed_stats.dat'
WRITE_HOST_SPEED_STATS = True

def sample_plummer_positions(N: int, a_cm: float, rng: np.random.Generator):
    """Sample isotropic Plummer positions by inverse CDF. Return x, y, z in cm."""
    X = rng.random(N)
    r = a_cm * (X ** (-2.0 / 3.0) - 1.0) ** (-0.5)
    costh = 1.0 - 2.0 * rng.random(N)
    sinth = np.sqrt(np.maximum(0.0, 1.0 - costh ** 2))
    phi = 2.0 * np.pi * rng.random(N)
    x = r * sinth * np.cos(phi)
    y = r * sinth * np.sin(phi)
    z = r * costh
    return (x, y, z)

def sample_plummer_velocities(N: int, a_cm: float, Mtot_g: float, r_cm: np.ndarray, rng: np.random.Generator):
    """Sample the isotropic Plummer equilibrium velocity distribution by rejection: q=v/v_escape, p(q) proportional to q^2*(1-q^2)^(7/2). Return cm/s."""
    vesc = np.sqrt(2.0 * G_CGS * Mtot_g / np.sqrt(r_cm * r_cm + a_cm * a_cm))
    vx = np.zeros(N, dtype=float)
    vy = np.zeros(N, dtype=float)
    vz = np.zeros(N, dtype=float)
    for i in range(N):
        while True:
            q = rng.random()
            y = rng.random()
            gq = q * q * (1.0 - q * q) ** 3.5
            if y < gq:
                break
        v = q * vesc[i]
        costh = 1.0 - 2.0 * rng.random()
        sinth = np.sqrt(max(0.0, 1.0 - costh * costh))
        phi = 2.0 * np.pi * rng.random()
        vx[i] = v * sinth * np.cos(phi)
        vy[i] = v * sinth * np.sin(phi)
        vz[i] = v * costh
    return (vx, vy, vz)

def plummer_enclosed_mass(r_cm: float, Mtot_g: float, a_cm: float) -> float:
    """Enclosed Plummer mass: M*r^3/(r^2+a^2)^(3/2)."""
    if r_cm <= 0.0:
        return 0.0
    return Mtot_g * r_cm ** 3 / (r_cm * r_cm + a_cm * a_cm) ** 1.5

def nfw_enclosed_mass(r_cm: float, rho0: float, rs_cm: float) -> float:
    """Enclosed NFW mass: 4*pi*rho0*rs^3*(log(1+r/rs)-(r/rs)/(1+r/rs))."""
    if r_cm <= 0.0:
        return 0.0
    x = r_cm / rs_cm
    return 4.0 * np.pi * rho0 * rs_cm ** 3 * (np.log(1.0 + x) - x / (1.0 + x))

def initialize_host_and_sat(seed: int=42):
    """Return host phase-space arrays, the satellite state and Plummer scale radius in CGS units."""
    rng = np.random.default_rng(seed)
    r_half_cm = R_HOST_KPC * KPC
    a1_cm = r_half_cm / 1.30477
    x1, y1, z1 = sample_plummer_positions(N1, a1_cm, rng)
    r1_cm = np.sqrt(x1 * x1 + y1 * y1 + z1 * z1)
    if HOST_COLD_START:
        vx1 = np.zeros(N1, dtype=float)
        vy1 = np.zeros(N1, dtype=float)
        vz1 = np.zeros(N1, dtype=float)
    else:
        M1_g = M1_MSUN * MSUN
        vx1, vy1, vz1 = sample_plummer_velocities(N1, a1_cm, M1_g, r1_cm, rng)
    r0_cm = R0_KPC * KPC
    u_pos = np.array(SAT_POS_DIR, dtype=float)
    u_pos = u_pos / np.linalg.norm(u_pos)
    xs, ys, zs = (u_pos * r0_cm).tolist()
    u_vel = np.array(SAT_VEL_DIR, dtype=float)
    u_vel = u_vel / np.linalg.norm(u_vel)
    if AUTO_SET_SAT_SPEED:
        if USE_ENCLOSED_MASS_FOR_INIT_SPEED:
            M_enc = plummer_enclosed_mass(r0_cm, M1_MSUN * MSUN, a1_cm)
            if USE_DM:
                rs_cm = DM_RS_KPC * KPC
                M_enc += nfw_enclosed_mass(r0_cm, DM_RHO0_G_CM3, rs_cm)
        else:
            M_enc = M1_MSUN * MSUN
        v_circ = np.sqrt(G_CGS * M_enc / r0_cm)
        v0 = SAT_SPEED_FACTOR * v_circ
    else:
        v0 = 0.0
    vxs, vys, vzs = (u_vel * v0).tolist()
    return ((x1, y1, z1, vx1, vy1, vz1), (xs, ys, zs, vxs, vys, vzs), a1_cm)
DM_RS_CM = float(DM_RS_KPC * KPC)
DM_RHO0 = float(DM_RHO0_G_CM3)
DM_EPS_CM = float(DM_EPS_PC * PC)
DM_EPS2 = DM_EPS_CM * DM_EPS_CM

def additional_forces(sim: rebound.Simulation):
    """Optionally add the spherical NFW acceleration -G*M_enclosed(r)*r_vector/r^3."""
    if not USE_DM:
        return
    sim = sim.contents
    for i in range(sim.N):
        p = sim.particles[i]
        dx = p.x
        dy = p.y
        dz = p.z
        r2 = dx * dx + dy * dy + dz * dz + DM_EPS2
        r = np.sqrt(r2)
        if r <= 0.0:
            continue
        Mdm = nfw_enclosed_mass(r, DM_RHO0, DM_RS_CM)
        denom = r ** 3
        p.ax += -G_CGS * Mdm * dx / denom
        p.ay += -G_CGS * Mdm * dy / denom
        p.az += -G_CGS * Mdm * dz / denom

def write_snapshot(f, step: int, t: float, sim: rebound.Simulation, origin: np.ndarray):
    """Write a step/time header followed by x y z vx vy vz origin rows."""
    f.write(f'# step {step}  time {t:.6e}\n')
    for i, p in enumerate(sim.particles):
        f.write(f'{p.x} {p.y} {p.z} {p.vx} {p.vy} {p.vz} {origin[i]}\n')

def write_host_speed_stats(f, step: int, t: float, sim: rebound.Simulation, origin: np.ndarray):
    """Write step, time in seconds and host mean/RMS/maximum speed in cm/s; select origin==1."""
    idx = np.where(origin == 1)[0]
    if idx.size == 0:
        return
    v2 = []
    vmax = 0.0
    vsum = 0.0
    for i in idx:
        p = sim.particles[int(i)]
        vv = np.sqrt(p.vx * p.vx + p.vy * p.vy + p.vz * p.vz)
        vsum += vv
        v2.append(vv * vv)
        if vv > vmax:
            vmax = vv
    v2 = np.array(v2, dtype=float)
    mean_v = vsum / float(idx.size)
    rms_v = float(np.sqrt(np.mean(v2)))
    f.write(f'{step} {t:.6e} {mean_v:.9e} {rms_v:.9e} {vmax:.9e}\n')

def main():
    out_files = [FN_SNAP]
    if WRITE_HOST_SPEED_STATS:
        out_files.append(FN_STAT)
    if not OVERWRITE:
        for fn in out_files:
            if Path(fn).exists():
                raise RuntimeError(f'[SAFE-WRITE] Output file already exists: {fn}\nUse a new output directory.')
    (x1, y1, z1, vx1, vy1, vz1), (xs, ys, zs, vxs, vys, vzs), a1_cm = initialize_host_and_sat(seed=42)
    sim = rebound.Simulation()
    sim.G = G_CGS
    sim.integrator = INTEGRATOR
    sim.dt = float(dt)
    sim.softening = float(EPS_PC * PC)
    sim.additional_forces = additional_forces
    m1 = float(M1_MSUN * MSUN / N1)
    for i in range(N1):
        sim.add(m=m1, x=x1[i], y=y1[i], z=z1[i], vx=vx1[i], vy=vy1[i], vz=vz1[i])
    m2 = float(M2_MSUN * MSUN)
    sim.add(m=m2, x=xs, y=ys, z=zs, vx=vxs, vy=vys, vz=vzs)
    origin = np.empty(sim.N, dtype=int)
    origin[:N1] = 1
    origin[N1:] = 2
    mode = 'w' if OVERWRITE else 'x'
    fsnap = open(FN_SNAP, mode, encoding='utf-8')
    fstat = None
    if WRITE_HOST_SPEED_STATS:
        fstat = open(FN_STAT, mode, encoding='utf-8')
        fstat.write('# step time[s] mean_speed[cgs] rms_speed[cgs] vmax[cgs]\n')
    t0 = 0.0
    write_snapshot(fsnap, 0, t0, sim, origin)
    if WRITE_HOST_SPEED_STATS:
        write_host_speed_stats(fstat, 0, t0, sim, origin)
    for step in range(1, steps + 1):
        t = step * dt
        sim.integrate(t)
        if step % snapshot_stride == 0:
            write_snapshot(fsnap, step, t, sim, origin)
            if WRITE_HOST_SPEED_STATS:
                write_host_speed_stats(fstat, step, t, sim, origin)
    fsnap.close()
    if fstat is not None:
        fstat.close()
    print('[OK] DONE:', FN_SNAP, '+' + FN_STAT if WRITE_HOST_SPEED_STATS else '')
if __name__ == '__main__':
    main()
