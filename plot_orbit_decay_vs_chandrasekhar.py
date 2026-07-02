#!/usr/bin/env python3
"""Compare simulated satellite orbital decay with Chandrasekhar theory.

This script reads:

* sat_orbit.dat
* snapshots.dat

and produces:

* tR_sim_vs_theory.png
* view_3d_speed.gif
* view_topdown_speed.gif

The analytic curve uses a circular-orbit closure of Chandrasekhar dynamical
friction in a Plummer host.
"""

from __future__ import annotations

from pathlib import Path
import math

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter


SAT_ORBIT_PATH = Path("sat_orbit.dat")
SNAPSHOT_PATH = Path("snapshots.dat")

G_CGS = 6.67430e-8
MSUN = 1.989e33
PC_CM = 3.086e18
KPC_CM = 1.0e3 * PC_CM
SEC_PER_YEAR = 365.25 * 86400.0
SEC_PER_MYR = 1.0e6 * SEC_PER_YEAR

TIME_UNIT = "Myr"
RADIUS_UNIT = "kpc"

HOST_MASS_MSUN = 1.0e12
HOST_HALF_MASS_RADIUS_KPC = 90.0
SATELLITE_MASS_MSUN = 8.8e8
HALF_MASS_TO_SCALE = 1.30477

LN_LAMBDA_MODE = "phys"
LN_LAMBDA_CONST = 3.0
BMAX_MODE = "R"
BMIN_MODE = "b90"
SOFTENING_PC = 100.0

THEORY_DT_SECONDS = None
THEORY_TMAX_SECONDS = None
USE_SIMULATION_INITIAL_RADIUS = True
R0_OVERRIDE_KPC = None
R_STOP_FRACTION = 0.01

OUTPUT_TR_FIG = "tR_sim_vs_theory.png"
OUTPUT_GIF_3D = "view_3d_speed.gif"
OUTPUT_GIF_TOPDOWN = "view_topdown_speed.gif"

PLOT_RANGE_PC = 220_000.0
FPS = 17
MAX_FRAMES = None
HOST_MARKER_SIZE = 1.0
SATELLITE_MARKER_SIZE = 40.0
HOST_ALPHA = 0.15
SATELLITE_ALPHA = 1.0
COLOR_MAP = "viridis"
PER_FRAME_COLOR_SCALE = False


def convert_time(time_seconds: np.ndarray) -> np.ndarray:
    """Convert seconds to the selected plotting time unit."""
    unit = TIME_UNIT.lower()
    if unit == "s":
        return time_seconds
    if unit == "myr":
        return time_seconds / SEC_PER_MYR
    if unit == "gyr":
        return time_seconds / (1000.0 * SEC_PER_MYR)
    raise ValueError(f"Unsupported TIME_UNIT: {TIME_UNIT}")


def convert_radius(radius_cm: np.ndarray) -> np.ndarray:
    """Convert cm to the selected plotting radius unit."""
    unit = RADIUS_UNIT.lower()
    if unit == "cm":
        return radius_cm
    if unit == "pc":
        return radius_cm / PC_CM
    if unit == "kpc":
        return radius_cm / KPC_CM
    raise ValueError(f"Unsupported RADIUS_UNIT: {RADIUS_UNIT}")


def read_satellite_orbit(path: Path) -> dict[str, np.ndarray]:
    """Read sat_orbit.dat with columns: step, time_seconds, radius_cm."""
    data = np.genfromtxt(path, comments="#")
    if data.ndim == 1:
        data = data[None, :]
    if data.shape[1] < 3:
        raise RuntimeError("sat_orbit.dat must contain at least three columns.")
    return {
        "step": data[:, 0].astype(int),
        "time_seconds": data[:, 1].astype(float),
        "radius_cm": data[:, 2].astype(float),
    }


def plummer_scale_cm(half_mass_radius_kpc: float) -> float:
    """Return Plummer scale radius in cm."""
    return half_mass_radius_kpc * KPC_CM / HALF_MASS_TO_SCALE


def plummer_density(radius: float, total_mass: float, scale: float) -> float:
    """Plummer density in g/cm^3."""
    x2 = (radius / scale) ** 2
    return 3.0 * total_mass / (4.0 * np.pi * scale**3) * (1.0 + x2) ** (-2.5)


def plummer_sigma(radius: float, total_mass: float, scale: float) -> float:
    """One-dimensional Plummer velocity dispersion."""
    x2 = (radius / scale) ** 2
    sigma2 = G_CGS * total_mass / (6.0 * scale) * (1.0 + x2) ** (-0.5)
    return float(np.sqrt(max(0.0, sigma2)))


def plummer_circular_speed(radius: float, total_mass: float, scale: float) -> float:
    """Circular speed in a Plummer potential."""
    denominator = (radius * radius + scale * scale) ** 1.5
    if denominator <= 0.0:
        return 0.0
    speed2 = G_CGS * total_mass * radius * radius / denominator
    return float(np.sqrt(max(0.0, speed2)))


def maxwellian_factor(x: float) -> float:
    """Return erf(X) - 2X exp(-X^2) / sqrt(pi)."""
    return float(math.erf(x) - (2.0 * x / np.sqrt(np.pi)) * np.exp(-x * x))


def coulomb_log(radius: float, speed: float, satellite_mass: float, scale: float) -> float:
    """Compute ln Lambda for the Chandrasekhar formula."""
    if LN_LAMBDA_MODE.lower() == "const":
        return float(LN_LAMBDA_CONST)

    if BMAX_MODE.lower() == "r":
        bmax = radius
    elif BMAX_MODE.lower() == "a":
        bmax = scale
    elif BMAX_MODE.lower() in {"min", "min(r,a)"}:
        bmax = min(radius, scale)
    else:
        raise ValueError(f"Unsupported BMAX_MODE: {BMAX_MODE}")

    b90 = G_CGS * satellite_mass / (speed * speed) if speed > 0.0 else np.inf
    softening = SOFTENING_PC * PC_CM

    if BMIN_MODE.lower() == "b90":
        bmin = b90
    elif BMIN_MODE.lower() == "soft":
        bmin = softening
    elif BMIN_MODE.lower() in {"max", "max(soft,b90)"}:
        bmin = max(softening, b90)
    else:
        raise ValueError(f"Unsupported BMIN_MODE: {BMIN_MODE}")

    if bmax <= 0.0 or bmin <= 0.0 or bmax <= bmin:
        return 0.0
    return float(np.log(bmax / bmin))


def dynamical_friction_acceleration(radius: float, host_mass: float, satellite_mass: float, scale: float) -> float:
    """Return the Chandrasekhar drag acceleration magnitude."""
    if radius <= 0.0:
        return 0.0
    speed = plummer_circular_speed(radius, host_mass, scale)
    if speed <= 0.0:
        return 0.0

    density = plummer_density(radius, host_mass, scale)
    sigma = plummer_sigma(radius, host_mass, scale)
    if sigma <= 0.0:
        return 0.0

    x = speed / (np.sqrt(2.0) * sigma)
    factor = maxwellian_factor(x)
    ln_lambda = coulomb_log(radius, speed, satellite_mass, scale)
    return float(4.0 * np.pi * G_CGS**2 * satellite_mass * density * ln_lambda * factor / (speed * speed))


def radius_derivative_circular_closure(radius: float, host_mass: float, satellite_mass: float, scale: float) -> float:
    """Compute dR/dt using circular-orbit angular-momentum closure."""
    if radius <= 0.0:
        return 0.0

    drag = dynamical_friction_acceleration(radius, host_mass, satellite_mass, scale)

    # Numerically differentiate L(R) = M_sat R v_c(R).
    dr = max(1.0e-6 * scale, 1.0e-6 * radius)
    r_plus = radius + dr
    r_minus = max(1.0e-12, radius - dr)

    l_plus = satellite_mass * r_plus * plummer_circular_speed(r_plus, host_mass, scale)
    l_minus = satellite_mass * r_minus * plummer_circular_speed(r_minus, host_mass, scale)
    dldr = (l_plus - l_minus) / (r_plus - r_minus)
    if dldr == 0.0:
        return 0.0

    dldt = -satellite_mass * radius * drag
    return float(dldt / dldr)


def integrate_theory_radius(
    initial_radius: float,
    initial_time: float,
    final_time: float,
    dt: float,
    host_mass: float,
    satellite_mass: float,
    scale: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Integrate the theoretical orbital-decay equation with a midpoint step."""
    n_steps = int(np.floor((final_time - initial_time) / dt)) + 1
    time = np.zeros(n_steps)
    radius = np.zeros(n_steps)
    time[0] = initial_time
    radius[0] = initial_radius

    stop_radius = initial_radius * R_STOP_FRACTION
    for i in range(1, n_steps):
        old_radius = radius[i - 1]
        if old_radius <= stop_radius:
            time[i:] = time[i - 1] + dt * np.arange(1, n_steps - i + 1)
            radius[i:] = old_radius
            break

        k1 = radius_derivative_circular_closure(old_radius, host_mass, satellite_mass, scale)
        midpoint_radius = old_radius + 0.5 * dt * k1
        k2 = radius_derivative_circular_closure(midpoint_radius, host_mass, satellite_mass, scale)

        radius[i] = max(old_radius + dt * k2, 0.0)
        time[i] = time[i - 1] + dt

    return time, radius


def plot_radius_decay() -> None:
    """Plot simulated and theoretical satellite radius as a function of time."""
    orbit = read_satellite_orbit(SAT_ORBIT_PATH)
    time_sim = orbit["time_seconds"]
    radius_sim = orbit["radius_cm"]

    host_mass = HOST_MASS_MSUN * MSUN
    satellite_mass = SATELLITE_MASS_MSUN * MSUN
    scale = plummer_scale_cm(HOST_HALF_MASS_RADIUS_KPC)

    dt_theory = float(np.median(np.diff(time_sim))) if THEORY_DT_SECONDS is None and len(time_sim) > 1 else float(THEORY_DT_SECONDS or 1.0)
    final_time = float(np.max(time_sim)) if THEORY_TMAX_SECONDS is None else float(THEORY_TMAX_SECONDS)
    initial_radius = float(radius_sim[0]) if USE_SIMULATION_INITIAL_RADIUS else float(R0_OVERRIDE_KPC) * KPC_CM

    time_theory, radius_theory = integrate_theory_radius(
        initial_radius,
        float(time_sim[0]),
        final_time,
        dt_theory,
        host_mass,
        satellite_mass,
        scale,
    )

    plt.figure(figsize=(8, 5), dpi=180)
    plt.plot(convert_time(time_sim), convert_radius(radius_sim), lw=2.0, label="N-body simulation")
    plt.plot(convert_time(time_theory), convert_radius(radius_theory), lw=2.0, ls="--", label="Chandrasekhar theory")
    plt.xlabel(f"t [{TIME_UNIT}]")
    plt.ylabel(f"R [{RADIUS_UNIT}]")
    plt.title("Satellite orbital decay: simulation vs theory")
    plt.grid(True, alpha=0.2)
    plt.legend()
    plt.tight_layout()
    plt.savefig(OUTPUT_TR_FIG)
    print(f"Saved {OUTPUT_TR_FIG}")


# The animation utilities below intentionally mirror plot_snapshot_speed_views.py.
def read_snapshots(path: Path) -> tuple[list[np.ndarray], list[np.ndarray], np.ndarray, np.ndarray]:
    """Read snapshots.dat into position frames, velocity frames, origins, and times."""
    frames_position, frames_velocity, times = [], [], []
    origin_fixed = None
    current_position, current_velocity, current_origin = [], [], []
    current_time = 0.0

    with path.open("r", encoding="utf-8", errors="ignore") as handle:
        for line in handle:
            stripped = line.strip()
            if not stripped:
                continue

            if stripped.startswith("#"):
                if current_position:
                    frames_position.append(np.asarray(current_position, dtype=float))
                    frames_velocity.append(np.asarray(current_velocity, dtype=float))
                    times.append(current_time)
                    if origin_fixed is None:
                        origin_fixed = np.asarray(current_origin, dtype=int)
                    current_position, current_velocity, current_origin = [], [], []
                parts = stripped.split()
                if "time" in parts:
                    current_time = float(parts[parts.index("time") + 1])
                continue

            columns = stripped.split()
            if len(columns) >= 7:
                current_position.append([float(columns[0]), float(columns[1]), float(columns[2])])
                current_velocity.append([float(columns[3]), float(columns[4]), float(columns[5])])
                current_origin.append(int(float(columns[6])))

    if current_position:
        frames_position.append(np.asarray(current_position, dtype=float))
        frames_velocity.append(np.asarray(current_velocity, dtype=float))
        times.append(current_time)
        if origin_fixed is None:
            origin_fixed = np.asarray(current_origin, dtype=int)

    return frames_position, frames_velocity, origin_fixed, np.asarray(times, dtype=float)


def unit_vector(vector: np.ndarray) -> np.ndarray:
    """Return a unit vector."""
    norm = np.linalg.norm(vector)
    return vector if norm <= 0.0 else vector / norm


def rotation_matrix_from_a_to_b(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Return a Rodrigues rotation matrix from vector a to vector b."""
    a = unit_vector(np.asarray(a, dtype=float))
    b = unit_vector(np.asarray(b, dtype=float))
    cross = np.cross(a, b)
    sin_angle = np.linalg.norm(cross)
    cos_angle = float(np.dot(a, b))
    if sin_angle == 0.0:
        return np.eye(3)
    vx, vy, vz = cross / sin_angle
    k_matrix = np.array([[0.0, -vz, vy], [vz, 0.0, -vx], [-vy, vx, 0.0]])
    return np.eye(3) + k_matrix * sin_angle + (k_matrix @ k_matrix) * (1.0 - cos_angle)


def global_host_speed_range(frames_velocity: list[np.ndarray], origin: np.ndarray) -> tuple[float, float]:
    """Compute global speed limits for a stable animation color scale."""
    host_indices = np.where(origin == 1)[0]
    speed_min, speed_max = np.inf, 0.0
    for velocity in frames_velocity:
        speed = np.sqrt(np.sum(velocity[host_indices] ** 2, axis=1))
        speed_min = min(speed_min, float(np.min(speed)))
        speed_max = max(speed_max, float(np.max(speed)))
    if not np.isfinite(speed_min):
        speed_min = 0.0
    if speed_max <= speed_min:
        speed_max = speed_min + 1.0
    return speed_min, speed_max


def frame_indices(n_frames: int) -> np.ndarray:
    """Return animation frame indices."""
    if MAX_FRAMES is None:
        return np.arange(n_frames, dtype=int)
    return np.linspace(0, n_frames - 1, min(MAX_FRAMES, n_frames), dtype=int)


def make_gifs() -> None:
    """Create the 3D and top-down speed-colored GIFs."""
    frames_position, frames_velocity, origin, times = read_snapshots(SNAPSHOT_PATH)
    speed_min, speed_max = global_host_speed_range(frames_velocity, origin)
    selected = frame_indices(len(frames_position))

    host_indices = np.where(origin == 1)[0]
    satellite_indices = np.where(origin == 2)[0]

    # 3D animation.
    fig = plt.figure(figsize=(7.2, 7.2))
    ax = fig.add_subplot(111, projection="3d")
    ax.set_xlim(-PLOT_RANGE_PC, PLOT_RANGE_PC)
    ax.set_ylim(-PLOT_RANGE_PC, PLOT_RANGE_PC)
    ax.set_zlim(-PLOT_RANGE_PC, PLOT_RANGE_PC)
    host_scatter = ax.scatter([], [], [], s=HOST_MARKER_SIZE, c=[], cmap=COLOR_MAP, alpha=HOST_ALPHA, vmin=speed_min, vmax=speed_max)
    satellite_scatter = ax.scatter([], [], [], s=SATELLITE_MARKER_SIZE, c="red", alpha=SATELLITE_ALPHA)

    def update_3d(frame_number: int):
        index = selected[frame_number]
        position = frames_position[index] / PC_CM
        velocity = frames_velocity[index]
        host_position = position[host_indices]
        host_speed = np.sqrt(np.sum(velocity[host_indices] ** 2, axis=1))
        host_scatter._offsets3d = (host_position[:, 0], host_position[:, 1], host_position[:, 2])
        host_scatter.set_array(host_speed)
        satellite_position = position[satellite_indices]
        satellite_scatter._offsets3d = (satellite_position[:, 0], satellite_position[:, 1], satellite_position[:, 2])
        ax.set_title(f"3D view | t={times[index] / SEC_PER_MYR:.3f} Myr")
        return host_scatter, satellite_scatter

    animation = FuncAnimation(fig, update_3d, frames=len(selected), interval=int(1000 / FPS), blit=False)
    animation.save(OUTPUT_GIF_3D, writer=PillowWriter(fps=FPS), dpi=140)
    plt.close(fig)
    print(f"Saved {OUTPUT_GIF_3D}")

    # Top-down animation.
    orbital_normal = np.cross(frames_position[0][satellite_indices[0]], frames_velocity[0][satellite_indices[0]])
    if np.linalg.norm(orbital_normal) <= 0.0:
        orbital_normal = np.array([0.0, 0.0, 1.0])
    rotation = rotation_matrix_from_a_to_b(orbital_normal, np.array([0.0, 0.0, 1.0]))

    fig, ax = plt.subplots(figsize=(7.2, 7.2))
    ax.set_xlim(-PLOT_RANGE_PC, PLOT_RANGE_PC)
    ax.set_ylim(-PLOT_RANGE_PC, PLOT_RANGE_PC)
    ax.grid(True, ls=":", alpha=0.35)
    host_scatter = ax.scatter([], [], s=HOST_MARKER_SIZE, c=[], cmap=COLOR_MAP, alpha=HOST_ALPHA, vmin=speed_min, vmax=speed_max, edgecolors="none")
    satellite_scatter = ax.scatter([], [], s=SATELLITE_MARKER_SIZE, c="red", alpha=SATELLITE_ALPHA, edgecolors="none")

    def update_topdown(frame_number: int):
        index = selected[frame_number]
        rotated = (rotation @ frames_position[index].T).T / PC_CM
        velocity = frames_velocity[index]
        host_position = rotated[host_indices]
        host_speed = np.sqrt(np.sum(velocity[host_indices] ** 2, axis=1))
        host_scatter.set_offsets(np.column_stack([host_position[:, 0], host_position[:, 1]]))
        host_scatter.set_array(host_speed)
        satellite_position = rotated[satellite_indices]
        satellite_scatter.set_offsets(np.column_stack([satellite_position[:, 0], satellite_position[:, 1]]))
        ax.set_title(f"Top-down view | t={times[index] / SEC_PER_MYR:.3f} Myr")
        return host_scatter, satellite_scatter

    animation = FuncAnimation(fig, update_topdown, frames=len(selected), interval=int(1000 / FPS), blit=False)
    animation.save(OUTPUT_GIF_TOPDOWN, writer=PillowWriter(fps=FPS), dpi=140)
    plt.close(fig)
    print(f"Saved {OUTPUT_GIF_TOPDOWN}")


def main() -> None:
    """Create the t-R comparison plot and the two GIFs."""
    if not SAT_ORBIT_PATH.exists():
        raise FileNotFoundError("sat_orbit.dat was not found. Run the minimal simulation first.")
    if not SNAPSHOT_PATH.exists():
        raise FileNotFoundError("snapshots.dat was not found. Run the minimal simulation first.")

    plot_radius_decay()
    make_gifs()


if __name__ == "__main__":
    main()

