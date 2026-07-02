#!/usr/bin/env python3
"""Minimal Plummer-host plus massive-satellite simulation.

This script generates a self-gravitating Plummer host and inserts one massive
satellite particle on an initially tangential orbit.  The simulation is
integrated with REBOUND in CGS units.

Outputs
-------
snapshots.dat
    Multi-frame particle snapshot file for animation.

sat_orbit.dat
    Satellite orbital radius as a function of time.
"""

from __future__ import annotations

import numpy as np
import rebound


# ---------------------------------------------------------------------------
# Unit system: CGS
# ---------------------------------------------------------------------------
G = 6.67430e-8
MSUN = 1.989e33
PC = 3.086e18
KPC = 1.0e3 * PC


# ---------------------------------------------------------------------------
# Simulation parameters
# ---------------------------------------------------------------------------
N_HOST = 6500
HOST_MASS_MSUN = 1.0e12
HOST_HALF_MASS_RADIUS_KPC = 90.0

SATELLITE_MASS_MSUN = 8.8e8
SATELLITE_INITIAL_RADIUS_KPC = 90.0

SATELLITE_POSITION_DIRECTION = np.array([1.0, 0.0, 0.0])
SATELLITE_VELOCITY_DIRECTION = np.array([0.0, 1.0, 0.0])

DT_SECONDS = 1.2e13
N_STEPS = 31_000
SNAPSHOT_STRIDE = 125
SOFTENING_PC = 100.0


def plummer_scale_from_half_mass_radius(r_half: float) -> float:
    """Convert Plummer half-mass radius to Plummer scale length."""
    return r_half / 1.30477


def plummer_enclosed_mass(radius: float, total_mass: float, scale: float) -> float:
    """Return the Plummer enclosed mass M(<r)."""
    return total_mass * radius**3 / (radius**2 + scale**2) ** 1.5


def sample_plummer_positions(n: int, scale: float, rng: np.random.Generator) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Sample isotropic Plummer positions using inverse transform sampling."""
    uniform_radius = rng.random(n)
    radius = scale * (uniform_radius ** (-2.0 / 3.0) - 1.0) ** (-0.5)

    cos_theta = 1.0 - 2.0 * rng.random(n)
    sin_theta = np.sqrt(np.maximum(0.0, 1.0 - cos_theta**2))
    phi = 2.0 * np.pi * rng.random(n)

    x = radius * sin_theta * np.cos(phi)
    y = radius * sin_theta * np.sin(phi)
    z = radius * cos_theta
    return x, y, z


def sample_plummer_velocities(
    n: int,
    scale: float,
    total_mass: float,
    radius: np.ndarray,
    rng: np.random.Generator,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Sample approximate equilibrium velocities for a Plummer sphere."""
    escape_speed = np.sqrt(2.0 * G * total_mass / np.sqrt(radius * radius + scale * scale))

    vx = np.zeros(n)
    vy = np.zeros(n)
    vz = np.zeros(n)

    for i in range(n):
        # Rejection sample q = v / v_escape with density q^2 (1 - q^2)^(7/2).
        while True:
            q = rng.random()
            y = rng.random()
            if y < q * q * (1.0 - q * q) ** 3.5:
                break

        speed = q * escape_speed[i]
        cos_theta = 1.0 - 2.0 * rng.random()
        sin_theta = np.sqrt(max(0.0, 1.0 - cos_theta * cos_theta))
        phi = 2.0 * np.pi * rng.random()

        vx[i] = speed * sin_theta * np.cos(phi)
        vy[i] = speed * sin_theta * np.sin(phi)
        vz[i] = speed * cos_theta

    return vx, vy, vz


def host_center_of_mass(sim: rebound.Simulation, n_host: int) -> np.ndarray:
    """Compute the host center of mass, excluding the satellite."""
    mass_sum = 0.0
    weighted_position = np.zeros(3)
    for i in range(n_host):
        particle = sim.particles[i]
        mass_sum += particle.m
        weighted_position += particle.m * np.array([particle.x, particle.y, particle.z])
    return weighted_position / mass_sum


def main() -> None:
    """Generate initial conditions, integrate the system, and write outputs."""
    rng = np.random.default_rng(42)

    host_mass = HOST_MASS_MSUN * MSUN
    satellite_mass = SATELLITE_MASS_MSUN * MSUN

    host_half_mass_radius = HOST_HALF_MASS_RADIUS_KPC * KPC
    plummer_scale = plummer_scale_from_half_mass_radius(host_half_mass_radius)

    x_host, y_host, z_host = sample_plummer_positions(N_HOST, plummer_scale, rng)
    r_host = np.sqrt(x_host * x_host + y_host * y_host + z_host * z_host)
    vx_host, vy_host, vz_host = sample_plummer_velocities(N_HOST, plummer_scale, host_mass, r_host, rng)

    initial_radius = SATELLITE_INITIAL_RADIUS_KPC * KPC
    position_unit = SATELLITE_POSITION_DIRECTION / np.linalg.norm(SATELLITE_POSITION_DIRECTION)
    velocity_unit = SATELLITE_VELOCITY_DIRECTION / np.linalg.norm(SATELLITE_VELOCITY_DIRECTION)

    x_sat, y_sat, z_sat = position_unit * initial_radius
    enclosed_mass = plummer_enclosed_mass(initial_radius, host_mass, plummer_scale)
    circular_speed = np.sqrt(G * enclosed_mass / initial_radius)
    vx_sat, vy_sat, vz_sat = velocity_unit * circular_speed

    sim = rebound.Simulation()
    sim.G = G
    sim.integrator = "leapfrog"
    sim.dt = DT_SECONDS
    sim.softening = SOFTENING_PC * PC

    host_particle_mass = host_mass / N_HOST
    for i in range(N_HOST):
        sim.add(
            m=host_particle_mass,
            x=x_host[i],
            y=y_host[i],
            z=z_host[i],
            vx=vx_host[i],
            vy=vy_host[i],
            vz=vz_host[i],
        )

    sim.add(m=satellite_mass, x=x_sat, y=y_sat, z=z_sat, vx=vx_sat, vy=vy_sat, vz=vz_sat)
    satellite_index = N_HOST

    with open("snapshots.dat", "w", encoding="utf-8") as snapshot_file, open("sat_orbit.dat", "w", encoding="utf-8") as orbit_file:
        orbit_file.write("# step time_seconds radius_cm\n")

        for step in range(N_STEPS + 1):
            time = step * DT_SECONDS

            if step % SNAPSHOT_STRIDE == 0:
                snapshot_file.write(f"# step {step} time {time}\n")
                for i, particle in enumerate(sim.particles):
                    origin = 1 if i < N_HOST else 2
                    snapshot_file.write(
                        f"{particle.x} {particle.y} {particle.z} "
                        f"{particle.vx} {particle.vy} {particle.vz} {origin}\n"
                    )

                satellite = sim.particles[satellite_index]
                relative_position = np.array([satellite.x, satellite.y, satellite.z]) - host_center_of_mass(sim, N_HOST)
                radius = np.sqrt(np.sum(relative_position * relative_position))
                orbit_file.write(f"{step} {time} {radius}\n")

            if step < N_STEPS:
                sim.integrate((step + 1) * DT_SECONDS)

    print("Simulation complete: snapshots.dat and sat_orbit.dat written.")


if __name__ == "__main__":
    main()

