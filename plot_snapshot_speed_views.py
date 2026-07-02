#!/usr/bin/env python3
"""Create speed-colored GIF visualizations from snapshots.dat.

The script reads the snapshot format produced by the simulation scripts:

    # step <step> time <time_seconds>
    x y z vx vy vz origin

where origin=1 marks host particles and origin=2 marks the satellite.

Two animations are produced:

1. A 3D view with host particles colored by speed.
2. A top-down view perpendicular to the satellite's initial orbital plane.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter


SNAPSHOT_PATH = Path("snapshots.dat")

PC_CM = 3.086e18
SEC_PER_YEAR = 365.25 * 86400.0
SEC_PER_MYR = 1.0e6 * SEC_PER_YEAR

OUTPUT_GIF_3D = "view_3d_speed.gif"
OUTPUT_GIF_TOPDOWN = "view_topdown_speed.gif"

PLOT_RANGE_PC = 420_000.0
FPS = 17
MAX_FRAMES = None

HOST_MARKER_SIZE = 1.0
SATELLITE_MARKER_SIZE = 40.0
HOST_ALPHA = 0.9
SATELLITE_ALPHA = 1.0
COLOR_MAP = "viridis"
PER_FRAME_COLOR_SCALE = False


def read_snapshots(path: Path) -> tuple[list[np.ndarray], list[np.ndarray], np.ndarray, np.ndarray]:
    """Read a multi-frame snapshot file."""
    frames_position = []
    frames_velocity = []
    times = []
    origin_fixed = None

    current_position = []
    current_velocity = []
    current_origin = []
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
                    try:
                        current_time = float(parts[parts.index("time") + 1])
                    except Exception:
                        current_time = 0.0
                continue

            columns = stripped.split()
            if len(columns) < 7:
                continue

            current_position.append([float(columns[0]), float(columns[1]), float(columns[2])])
            current_velocity.append([float(columns[3]), float(columns[4]), float(columns[5])])
            current_origin.append(int(float(columns[6])))

    if current_position:
        frames_position.append(np.asarray(current_position, dtype=float))
        frames_velocity.append(np.asarray(current_velocity, dtype=float))
        times.append(current_time)
        if origin_fixed is None:
            origin_fixed = np.asarray(current_origin, dtype=int)

    if not frames_position:
        raise RuntimeError("No frames were found in snapshots.dat.")

    return frames_position, frames_velocity, origin_fixed, np.asarray(times, dtype=float)


def unit_vector(vector: np.ndarray) -> np.ndarray:
    """Return a unit vector, with zero-vector protection."""
    norm = np.linalg.norm(vector)
    if norm <= 0.0:
        return vector
    return vector / norm


def rotation_matrix_from_a_to_b(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Build a rotation matrix that maps vector a onto vector b."""
    a = unit_vector(np.asarray(a, dtype=float))
    b = unit_vector(np.asarray(b, dtype=float))
    cross = np.cross(a, b)
    sin_angle = np.linalg.norm(cross)
    cos_angle = float(np.dot(a, b))

    if sin_angle == 0.0:
        if cos_angle > 0.0:
            return np.eye(3)

        helper = np.array([1.0, 0.0, 0.0])
        if abs(a[0]) > 0.9:
            helper = np.array([0.0, 1.0, 0.0])
        axis = unit_vector(np.cross(a, helper))
        k_matrix = np.array(
            [[0.0, -axis[2], axis[1]], [axis[2], 0.0, -axis[0]], [-axis[1], axis[0], 0.0]],
            dtype=float,
        )
        return np.eye(3) + 2.0 * (k_matrix @ k_matrix)

    vx, vy, vz = cross / sin_angle
    k_matrix = np.array([[0.0, -vz, vy], [vz, 0.0, -vx], [-vy, vx, 0.0]], dtype=float)
    return np.eye(3) + k_matrix * sin_angle + (k_matrix @ k_matrix) * (1.0 - cos_angle)


def global_host_speed_range(frames_velocity: list[np.ndarray], origin: np.ndarray) -> tuple[float, float]:
    """Compute a stable global color scale from host-particle speeds."""
    host_indices = np.where(origin == 1)[0]
    if host_indices.size == 0:
        return 0.0, 1.0

    speed_min = np.inf
    speed_max = 0.0
    for velocity in frames_velocity:
        speed = np.sqrt(np.sum(velocity[host_indices] ** 2, axis=1))
        speed_min = min(speed_min, float(np.min(speed)))
        speed_max = max(speed_max, float(np.max(speed)))

    if not np.isfinite(speed_min):
        speed_min = 0.0
    if speed_max <= speed_min:
        speed_max = speed_min + 1.0
    return speed_min, speed_max


def selected_frame_indices(n_frames: int) -> np.ndarray:
    """Return all frame indices or a downsampled subset."""
    if MAX_FRAMES is None:
        return np.arange(n_frames, dtype=int)
    n_use = min(int(MAX_FRAMES), n_frames)
    return np.linspace(0, n_frames - 1, n_use, dtype=int)


def make_3d_gif(
    frames_position: list[np.ndarray],
    frames_velocity: list[np.ndarray],
    origin: np.ndarray,
    times: np.ndarray,
    speed_min: float,
    speed_max: float,
) -> None:
    """Create the 3D speed-colored animation."""
    frame_indices = selected_frame_indices(len(frames_position))
    frames_position_pc = [position / PC_CM for position in frames_position]

    host_indices = np.where(origin == 1)[0]
    satellite_indices = np.where(origin == 2)[0]

    fig = plt.figure(figsize=(7.2, 7.2))
    ax = fig.add_subplot(111, projection="3d")
    ax.set_xlim(-PLOT_RANGE_PC, PLOT_RANGE_PC)
    ax.set_ylim(-PLOT_RANGE_PC, PLOT_RANGE_PC)
    ax.set_zlim(-PLOT_RANGE_PC, PLOT_RANGE_PC)
    ax.set_xlabel("X [pc]")
    ax.set_ylabel("Y [pc]")
    ax.set_zlabel("Z [pc]")

    host_scatter = ax.scatter([], [], [], s=HOST_MARKER_SIZE, c=[], cmap=COLOR_MAP, alpha=HOST_ALPHA, vmin=speed_min, vmax=speed_max)
    satellite_scatter = ax.scatter([], [], [], s=SATELLITE_MARKER_SIZE, c="red", alpha=SATELLITE_ALPHA)

    colorbar_source = plt.cm.ScalarMappable(cmap=COLOR_MAP)
    colorbar_source.set_clim(speed_min, speed_max)
    colorbar = plt.colorbar(colorbar_source, ax=ax, shrink=0.75, pad=0.02)
    colorbar.set_label("|v| [cm/s]")

    def update(frame_number: int):
        index = frame_indices[frame_number]
        position = frames_position_pc[index]
        velocity = frames_velocity[index]

        if host_indices.size > 0:
            host_position = position[host_indices]
            host_velocity = velocity[host_indices]
            host_speed = np.sqrt(np.sum(host_velocity * host_velocity, axis=1))
            if PER_FRAME_COLOR_SCALE:
                host_scatter.set_clim(float(np.min(host_speed)), float(np.max(host_speed)))
            host_scatter._offsets3d = (host_position[:, 0], host_position[:, 1], host_position[:, 2])
            host_scatter.set_array(host_speed)

        if satellite_indices.size > 0:
            satellite_position = position[satellite_indices]
            satellite_scatter._offsets3d = (satellite_position[:, 0], satellite_position[:, 1], satellite_position[:, 2])

        ax.set_title(f"3D view | t={times[index] / SEC_PER_MYR:.3f} Myr")
        return host_scatter, satellite_scatter

    animation = FuncAnimation(fig, update, frames=len(frame_indices), interval=int(1000 / FPS), blit=False)
    animation.save(OUTPUT_GIF_3D, writer=PillowWriter(fps=FPS), dpi=140)
    plt.close(fig)
    print(f"Saved {OUTPUT_GIF_3D}")


def make_topdown_gif(
    frames_position: list[np.ndarray],
    frames_velocity: list[np.ndarray],
    origin: np.ndarray,
    times: np.ndarray,
    speed_min: float,
    speed_max: float,
) -> None:
    """Create a top-down animation perpendicular to the initial orbital plane."""
    frame_indices = selected_frame_indices(len(frames_position))
    host_indices = np.where(origin == 1)[0]
    satellite_indices = np.where(origin == 2)[0]
    if satellite_indices.size == 0:
        raise RuntimeError("No satellite particle with origin=2 was found.")

    satellite_position_0 = frames_position[0][satellite_indices[0]]
    satellite_velocity_0 = frames_velocity[0][satellite_indices[0]]
    orbital_normal = np.cross(satellite_position_0, satellite_velocity_0)
    if np.linalg.norm(orbital_normal) <= 0.0:
        orbital_normal = np.array([0.0, 0.0, 1.0])

    rotation = rotation_matrix_from_a_to_b(orbital_normal, np.array([0.0, 0.0, 1.0]))

    fig, ax = plt.subplots(figsize=(7.2, 7.2))
    ax.set_xlim(-PLOT_RANGE_PC, PLOT_RANGE_PC)
    ax.set_ylim(-PLOT_RANGE_PC, PLOT_RANGE_PC)
    ax.set_xlabel("X' [pc]")
    ax.set_ylabel("Y' [pc]")
    ax.grid(True, ls=":", alpha=0.35)

    host_scatter = ax.scatter([], [], s=HOST_MARKER_SIZE, c=[], cmap=COLOR_MAP, alpha=HOST_ALPHA, vmin=speed_min, vmax=speed_max, edgecolors="none")
    satellite_scatter = ax.scatter([], [], s=SATELLITE_MARKER_SIZE, c="red", alpha=SATELLITE_ALPHA, edgecolors="none")

    colorbar_source = plt.cm.ScalarMappable(cmap=COLOR_MAP)
    colorbar_source.set_clim(speed_min, speed_max)
    colorbar = plt.colorbar(colorbar_source, ax=ax, shrink=0.8, pad=0.02)
    colorbar.set_label("|v| [cm/s]")

    def update(frame_number: int):
        index = frame_indices[frame_number]
        rotated_position = (rotation @ frames_position[index].T).T / PC_CM
        velocity = frames_velocity[index]

        if host_indices.size > 0:
            host_position = rotated_position[host_indices]
            host_velocity = velocity[host_indices]
            host_speed = np.sqrt(np.sum(host_velocity * host_velocity, axis=1))
            if PER_FRAME_COLOR_SCALE:
                host_scatter.set_clim(float(np.min(host_speed)), float(np.max(host_speed)))
            host_scatter.set_offsets(np.column_stack([host_position[:, 0], host_position[:, 1]]))
            host_scatter.set_array(host_speed)

        satellite_position = rotated_position[satellite_indices]
        satellite_scatter.set_offsets(np.column_stack([satellite_position[:, 0], satellite_position[:, 1]]))

        ax.set_title(f"Top-down orbital-plane view | t={times[index] / SEC_PER_MYR:.3f} Myr")
        return host_scatter, satellite_scatter

    animation = FuncAnimation(fig, update, frames=len(frame_indices), interval=int(1000 / FPS), blit=False)
    animation.save(OUTPUT_GIF_TOPDOWN, writer=PillowWriter(fps=FPS), dpi=140)
    plt.close(fig)
    print(f"Saved {OUTPUT_GIF_TOPDOWN}")


def main() -> None:
    """Read snapshots.dat and create both animations."""
    if not SNAPSHOT_PATH.exists():
        raise FileNotFoundError("snapshots.dat was not found. Run a simulation script first.")

    frames_position, frames_velocity, origin, times = read_snapshots(SNAPSHOT_PATH)
    speed_min, speed_max = global_host_speed_range(frames_velocity, origin)
    print(f"Global host speed range: {speed_min:.3e} to {speed_max:.3e} cm/s")

    make_3d_gif(frames_position, frames_velocity, origin, times, speed_min, speed_max)
    make_topdown_gif(frames_position, frames_velocity, origin, times, speed_min, speed_max)


if __name__ == "__main__":
    main()

