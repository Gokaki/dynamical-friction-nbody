"""Plummer host and one massive satellite; CGS units; snapshot and host-centred orbit outputs."""
import numpy as np
import rebound
G = 6.6743e-08
MSUN = 1.989e+33
PC = 3.086e+18
KPC = 1000.0 * PC
N1 = 6500
M1_MSUN = 1000000000000.0
R_HALF_KPC = 90.0
M2_MSUN = 880000000.0
R0_KPC = 90.0
SAT_POS_DIR = np.array([1.0, 0.0, 0.0])
SAT_VEL_DIR = np.array([0.0, 1.0, 0.0])
dt = 12000000000000.0
steps = 31000
snapshot_stride = 125
softening_pc = 100.0

def plummer_a_from_rhalf(r_half):
    return r_half / 1.30477

def plummer_enclosed_mass(r, Mtot, a):
    return Mtot * r ** 3 / (r ** 2 + a ** 2) ** 1.5

def sample_plummer_positions(N, a, rng):
    X = rng.random(N)
    r = a * (X ** (-2 / 3) - 1.0) ** (-0.5)
    costh = 1.0 - 2.0 * rng.random(N)
    sinth = np.sqrt(1 - costh ** 2)
    phi = 2.0 * np.pi * rng.random(N)
    x = r * sinth * np.cos(phi)
    y = r * sinth * np.sin(phi)
    z = r * costh
    return (x, y, z)

def sample_plummer_velocities(N, a, Mtot, r, rng):
    vesc = np.sqrt(2.0 * G * Mtot / np.sqrt(r * r + a * a))
    vx = np.zeros(N)
    vy = np.zeros(N)
    vz = np.zeros(N)
    for i in range(N):
        while True:
            q = rng.random()
            y = rng.random()
            if y < q * q * (1 - q * q) ** 3.5:
                break
        v = q * vesc[i]
        costh = 1 - 2 * rng.random()
        sinth = np.sqrt(1 - costh * costh)
        phi = 2 * np.pi * rng.random()
        vx[i] = v * sinth * np.cos(phi)
        vy[i] = v * sinth * np.sin(phi)
        vz[i] = v * costh
    return (vx, vy, vz)

def run_simulation():
    rng = np.random.default_rng(42)
    M1 = M1_MSUN * MSUN
    M2 = M2_MSUN * MSUN
    r_half = R_HALF_KPC * KPC
    a = plummer_a_from_rhalf(r_half)
    x1, y1, z1 = sample_plummer_positions(N1, a, rng)
    r1 = np.sqrt(x1 * x1 + y1 * y1 + z1 * z1)
    vx1, vy1, vz1 = sample_plummer_velocities(N1, a, M1, r1, rng)
    r0 = R0_KPC * KPC
    u_pos = SAT_POS_DIR / np.linalg.norm(SAT_POS_DIR)
    u_vel = SAT_VEL_DIR / np.linalg.norm(SAT_VEL_DIR)
    xs, ys, zs = u_pos * r0
    M_enc = plummer_enclosed_mass(r0, M1, a)
    v_circ = np.sqrt(G * M_enc / r0)
    vxs, vys, vzs = u_vel * v_circ
    sim = rebound.Simulation()
    sim.G = G
    sim.integrator = 'leapfrog'
    sim.dt = dt
    sim.softening = softening_pc * PC
    m1 = M1 / N1
    for i in range(N1):
        sim.add(m=m1, x=x1[i], y=y1[i], z=z1[i], vx=vx1[i], vy=vy1[i], vz=vz1[i])
    sim.add(m=M2, x=xs, y=ys, z=zs, vx=vxs, vy=vys, vz=vzs)
    sat_index = N1
    fsnap = open('snapshots.dat', 'x')
    forbit = open('sat_orbit.dat', 'x')
    forbit.write('# step  t[s]  R[cm]\n')

    def host_com():
        msum = 0.0
        rsum = np.zeros(3)
        for i in range(N1):
            p = sim.particles[i]
            msum += p.m
            rsum += p.m * np.array([p.x, p.y, p.z])
        return rsum / msum
    for step in range(steps + 1):
        t = step * dt
        if step % snapshot_stride == 0:
            fsnap.write(f'# step {step} time {t}\n')
            for i, p in enumerate(sim.particles):
                origin = 1 if i < N1 else 2
                fsnap.write(f'{p.x} {p.y} {p.z} {p.vx} {p.vy} {p.vz} {origin}\n')
            p_sat = sim.particles[sat_index]
            r_com = host_com()
            r_rel = np.array([p_sat.x, p_sat.y, p_sat.z]) - r_com
            R = np.sqrt(np.sum(r_rel * r_rel))
            forbit.write(f'{step} {t} {R}\n')
        if step < steps:
            sim.integrate((step + 1) * dt)
    fsnap.close()
    forbit.close()
    print('DONE.')
if __name__ == '__main__':
    run_simulation()
