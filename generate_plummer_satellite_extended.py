#!/usr/bin/env python3
"""Extended Plummer-host dynamical-friction simulation.

This version adds three features beyond the minimal script:

1. Optional NFW external halo acceleration.
2. Host speed statistics for monitoring heating.
3. Safer output handling and clearer parameter blocks.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import rebound


G_CGS = 6.67430e-8
MSUN = 1.989e33
PC = 3.086e18
KPC = 1.0e3 * PC


# ---------------------------------------------------------------------------
# User-tunable parameters
# ---------------------------------------------------------------------------
OVERWRITE = True

N_HOST = 6000
HOST_MASS_MSUN = 1.0e12
HOST_HALF_MASS_RADIUS_KPC = 100.0
HOST_COLD_START = False

SATELLITE_MASS_MSUN = 1.0e9
SATELLITE_INITIAL_RADIUS_KPC = 100.0
SATELLITE_POSITION_DIRECTION = np.array([1.0, 0.0, 0.0])
SATELLITE_VELOCITY_DIRECTION = np.array([0.0, 1.0, 0.0])
SATELLITE_SPEED_FACTOR = 0.5
USE_ENCLOSED_MASS_FOR_INITIAL_SPEED = False

USE_NFW_HALO = False
NFW_SCALE_RADIUS_KPC = 10.0
NFW_RHO0_CGS = 1.0e-25
NFW_SOFTENING_PC = 0.0

INTEGRATOR = "leapfrog"
DT_SECONDS = 8.0e13
N_STEPS = 50_000
SNAPSHOT_STRIDE = 255
SOFTENING_PC = 100.0

SNAPSHOT_FILE = "snapshots.dat"
HOST_SPEED_FILE = "host_speed_stats.dat"
WRITE_HOST_SPEED_STATS = True


def sample_plummer_positions(n: int, scale: float, rng: np.random.Generator) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Sample positions from a Plummer sphere."""
    x_random = rng.random(n)
    radius = scale * (x_random ** (-2.0 / 3.0) - 1.0) ** (-0.5)

    cos_theta = 1.0 - 2.0 * rng.random(n)
    sin_theta = np.sqrt(np.maximum(0.0, 1.0 - cos_theta**2))
    phi = 2.0 * np.pi * rng.random(n)

    return (
        radius * sin_theta * np.cos(phi),
        radius * sin_theta * np.sin(phi),
        radius * cos_theta,
    )


def sample_plummer_velocities(
    n: int,
    scale: float,
    total_mass: float,
    radius: np.ndarray,
    rng: np.random.Generator,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Sample Plummer equilibrium velocities using rejection sampling."""
    escape_speed = np.sqrt(2.0 * G_CGS * total_mass / np.sqrt(radius * radius + scale * scale))

    velocity = np.zeros((n, 3))
    for i in range(n):
        while True:
            q = rng.random()
            y = rng.random()
            if y < q * q * (1.0 - q * q) ** 3.5:
                break

        speed = q * escape_speed[i]
        cos_theta = 1.0 - 2.0 * rng.random()
        sin_theta = np.sqrt(max(0.0, 1.0 - cos_theta * cos_theta))
        phi = 2.0 * np.pi * rng.random()
        velocity[i] = [
            speed * sin_theta * np.cos(phi),
            speed * sin_theta * np.sin(phi),
            speed * cos_theta,
        ]

    return velocity[:, 0], velocity[:, 1], velocity[:, 2]


def plummer_enclosed_mass(radius: float, total_mass: float, scale: float) -> float:
    """Return the enclosed mass of a Plummer model."""
    if radius <= 0.0:
        return 0.0
    return total_mass * radius**3 / (radius * radius + scale * scale) ** 1.5


def nfw_enclosed_mass(radius: float, rho0: float, scale_radius: float) -> float:
    """Return NFW enclosed mass for rho = rho0 rs^3 / [r (r+rs)^2]."""
    if radius <= 0.0:
        return 0.0
    x = radius / scale_radius
    return 4.0 * np.pi * rho0 * scale_radius**3 * (np.log(1.0 + x) - x / (1.0 + x))


NFW_RS_CM = NFW_SCALE_RADIUS_KPC * KPC
NFW_EPS2 = (NFW_SOFTENING_PC * PC) ** 2


def nfw_external_force(sim_pointer: rebound.Simulation) -> None:
    """Apply the optional spherical NFW halo acceleration to all particles."""
    if not USE_NFW_HALO:
        return

    sim = sim_pointer.contents
    for particle in sim.particles:
        radius2 = particle.x * particle.x + particle.y * particle.y + particle.z * particle.z + NFW_EPS2
        radius = np.sqrt(radius2)
        if radius <= 0.0:
            continue

        enclosed = nfw_enclosed_mass(radius, NFW_RHO0_CGS, NFW_RS_CM)
        factor = -G_CGS * enclosed / radius**3
        particle.ax += factor * particle.x
        particle.ay += factor * particle.y
        particle.az += factor * particle.z


def initialize_system(seed: int = 42) -> tuple[tuple[np.ndarray, ...], tuple[float, ...], float]:
    """Create host and satellite initial conditions."""
    rng = np.random.default_rng(seed)

    host_mass = HOST_MASS_MSUN * MSUN
    scale = (HOST_HALF_MASS_RADIUS_KPC * KPC) / 1.30477

    x_host, y_host, z_host = sample_plummer_positions(N_HOST, scale, rng)
    r_host = np.sqrt(x_host * x_host + y_host * y_host + z_host * z_host)

    if HOST_COLD_START:
        vx_host = np.zeros(N_HOST)
        vy_host = np.zeros(N_HOST)
        vz_host = np.zeros(N_HOST)
    else:
        vx_host, vy_host, vz_host = sample_plummer_velocities(N_HOST, scale, host_mass, r_host, rng)

    initial_radius = SATELLITE_INITIAL_RADIUS_KPC * KPC
    position_unit = SATELLITE_POSITION_DIRECTION / np.linalg.norm(SATELLITE_POSITION_DIRECTION)
    velocity_unit = SATELLITE_VELOCITY_DIRECTION / np.linalg.norm(SATELLITE_VELOCITY_DIRECTION)

    x_sat, y_sat, z_sat = position_unit * initial_radius

    if USE_ENCLOSED_MASS_FOR_INITIAL_SPEED:
        enclosed_mass = plummer_enclosed_mass(initial_radius, host_mass, scale)
        if USE_NFW_HALO:
            enclosed_mass += nfw_enclosed_mass(initial_radius, NFW_RHO0_CGS, NFW_RS_CM)
    else:
        enclosed_mass = host_mass

    circular_speed = np.sqrt(G_CGS * enclosed_mass / initial_radius)
    vx_sat, vy_sat, vz_sat = velocity_unit * (SATELLITE_SPEED_FACTOR * circular_speed)

    return (x_host, y_host, z_host, vx_host, vy_host, vz_host), (x_sat, y_sat, z_sat, vx_sat, vy_sat, vz_sat), scale


def write_snapshot(handle, step: int, time: float, sim: rebound.Simulation, origin: np.ndarray) -> None:
    """Write one frame to snapshots.dat."""
    handle.write(f"# step {step} time {time:.6e}\n")
    for i, particle in enumerate(sim.particles):
        handle.write(
            f"{particle.x} {particle.y} {particle.z} "
            f"{particle.vx} {particle.vy} {particle.vz} {origin[i]}\n"
        )


def write_host_speed_stats(handle, step: int, time: float, sim: rebound.Simulation, origin: np.ndarray) -> None:
    """Write mean, RMS, and maximum host-particle speed."""
    host_indices = np.where(origin == 1)[0]
    speeds = []
    for i in host_indices:
        particle = sim.particles[int(i)]
        speeds.append(np.sqrt(particle.vx**2 + particle.vy**2 + particle.vz**2))

    speeds = np.asarray(speeds)
    handle.write(f"{step} {time:.6e} {np.mean(speeds):.9e} {np.sqrt(np.mean(speeds**2)):.9e} {np.max(speeds):.9e}\n")


def main() -> None:
    """Run the extended simulation."""
    output_files = [SNAPSHOT_FILE]
    if WRITE_HOST_SPEED_STATS:
        output_files.append(HOST_SPEED_FILE)

    if not OVERWRITE:
        for filename in output_files:
            if Path(filename).exists():
                raise RuntimeError(f"Output file already exists: {filename}")

    host, satellite, _ = initialize_system(seed=42)
    x_host, y_host, z_host, vx_host, vy_host, vz_host = host
    x_sat, y_sat, z_sat, vx_sat, vy_sat, vz_sat = satellite

    sim = rebound.Simulation()
    sim.G = G_CGS
    sim.integrator = INTEGRATOR
    sim.dt = DT_SECONDS
    sim.softening = SOFTENING_PC * PC
    sim.additional_forces = nfw_external_force

    host_particle_mass = HOST_MASS_MSUN * MSUN / N_HOST
    for i in range(N_HOST):
        sim.add(m=host_particle_mass, x=x_host[i], y=y_host[i], z=z_host[i], vx=vx_host[i], vy=vy_host[i], vz=vz_host[i])

    sim.add(m=SATELLITE_MASS_MSUN * MSUN, x=x_sat, y=y_sat, z=z_sat, vx=vx_sat, vy=vy_sat, vz=vz_sat)

    origin = np.empty(sim.N, dtype=int)
    origin[:N_HOST] = 1
    origin[N_HOST:] = 2

    file_mode = "w" if OVERWRITE else "x"
    with open(SNAPSHOT_FILE, file_mode, encoding="utf-8") as snapshot_file:
        speed_file = open(HOST_SPEED_FILE, file_mode, encoding="utf-8") if WRITE_HOST_SPEED_STATS else None
        if speed_file is not None:
            speed_file.write("# step time_seconds mean_speed_cgs rms_speed_cgs max_speed_cgs\n")

        write_snapshot(snapshot_file, 0, 0.0, sim, origin)
        if speed_file is not None:
            write_host_speed_stats(speed_file, 0, 0.0, sim, origin)

        for step in range(1, N_STEPS + 1):
            time = step * DT_SECONDS
            sim.integrate(time)
            if step % SNAPSHOT_STRIDE == 0:
                write_snapshot(snapshot_file, step, time, sim, origin)
                if speed_file is not None:
                    write_host_speed_stats(speed_file, step, time, sim, origin)

        if speed_file is not None:
            speed_file.close()

    print("Extended simulation complete.")


if __name__ == "__main__":
    main()

