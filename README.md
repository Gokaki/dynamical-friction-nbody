# Dynamical Friction in a Plummer Host

This repository contains a small computational dynamics project for studying the orbital decay of a massive satellite particle moving through a self-gravitating Plummer host system.

The project uses direct N-body integration with [`REBOUND`](https://rebound.readthedocs.io/) and compares the simulated satellite orbital radius with a simplified Chandrasekhar dynamical-friction model.

## Physical Setup

The system consists of:

- A self-gravitating Plummer host represented by many equal-mass particles.
- A massive satellite represented by one heavy particle.
- Optional external NFW dark-matter acceleration in the extended simulation.

The main physical question is:

> How does a massive satellite lose orbital energy and angular momentum while moving through a background of lighter particles?

This is the classic dynamical-friction problem.

## Repository Structure

```text
code/
  generate_plummer_satellite_extended.py
  generate_plummer_satellite_minimal.py
  plot_snapshot_speed_views.py
  plot_orbit_decay_vs_chandrasekhar.py

outputs/
  empty placeholder directory for generated .dat, .png, and .gif files
```

## Scripts

### `generate_plummer_satellite_extended.py`

Extended simulation script.

It generates a Plummer host, inserts one massive satellite particle, optionally adds an NFW external halo, and writes:

- `snapshots.dat`
- `host_speed_stats.dat`

The snapshot file stores positions, velocities, and particle origin labels for later visualization.

### `generate_plummer_satellite_minimal.py`

Minimal simulation script.

It generates a Plummer host plus one satellite and writes:

- `snapshots.dat`
- `sat_orbit.dat`

This version is designed for the simplest orbit-decay experiment.

### `plot_snapshot_speed_views.py`

Visualization script for `snapshots.dat`.

It produces:

- `view_3d_speed.gif`
- `view_topdown_speed.gif`

Host particles are colored by speed, while the satellite is highlighted in red.

### `plot_orbit_decay_vs_chandrasekhar.py`

Analysis and visualization script.

It reads:

- `sat_orbit.dat`
- `snapshots.dat`

and produces:

- `tR_sim_vs_theory.png`
- `view_3d_speed.gif`
- `view_topdown_speed.gif`

The radius-time curve from the N-body simulation is compared with a circular-orbit closure of Chandrasekhar dynamical friction.

## How to Run

Install dependencies:

```bash
pip install numpy matplotlib rebound pillow
```

Run the minimal simulation:

```bash
python code/generate_plummer_satellite_minimal.py
```

Then generate plots:

```bash
python code/plot_orbit_decay_vs_chandrasekhar.py
```

For the extended simulation:

```bash
python code/generate_plummer_satellite_extended.py
python code/plot_snapshot_speed_views.py
```

## Output Format

### `snapshots.dat`

Each frame begins with:

```text
# step <step> time <time_seconds>
```

Then each particle is written as:

```text
x y z vx vy vz origin
```

where:

- `origin = 1`: host particle
- `origin = 2`: satellite particle

All quantities are in CGS units.

### `sat_orbit.dat`

```text
step time_seconds radius_cm
```

The radius is measured relative to the host center of mass.

## Notes

This is a compact portfolio version of the project. It is intended to demonstrate:

- N-body initial-condition generation
- Plummer model sampling
- orbital decay experiments
- numerical visualization
- comparison between simulation and analytic dynamical-friction theory

Large generated `.dat`, `.gif`, and `.png` outputs are not included by default.
