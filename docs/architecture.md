# Architecture and saved-data workflow

[Usage and existing plots](../README.md) · [Model and comparison equations](model.md)

The workflow generates a numerical experiment, saves its states and plots those local files. Revise the presentation from saved states to keep the simulated realisation fixed.

## Entry points and core functions

| File | Responsibility |
|---|---|
| [scripts/run.py](../scripts/run.py) | Parse bounded run settings, prepare a new directory and write its parameters |
| [src/simulation.py](../src/simulation.py) | Plummer sampling, satellite initialisation, REBOUND evolution and snapshot/orbit writers |
| [scripts/plot.py](../scripts/plot.py) | Select saved output, load its physical parameters and choose PNG/GIF generation |
| [scripts/check_saved_run.py](../scripts/check_saved_run.py) | Check local parameters, finite values, time grids, row counts and origin labels before plotting |
| [src/analysis.py](../src/analysis.py) | DAT readers, Plummer functions, Chandrasekhar comparison, reference integration and plotting |
| [src/legacy_host_satellite.py](../src/legacy_host_satellite.py) | Earlier separate configuration with optional analytic NFW force and speed statistics |
| [src/legacy_speed_views.py](../src/legacy_speed_views.py) | Earlier separate speed-coloured plotting implementation |

Use the legacy modules separately to explore their earlier configurations, including the optional NFW force. Use `scripts/run.py` and `scripts/plot.py` together for the Plummer example documented here.

## Run: parameters to saved states

`scripts/run.py` checks particle count, step count, a positive finite timestep and a snapshot stride dividing the step count. It checks requested work and saved-row limits, then imports `src/simulation.py`. Use `--dry-run` to inspect the resolved settings. A run sets those values on the module, records its physical parameters in `parameters.json` and calls `run_simulation()` in a new directory.

`sample_plummer_positions()` and `sample_plummer_velocities()` create the host realisation. The satellite's circular starting speed uses the analytic enclosed host mass. REBOUND integrates the self-gravitating host and satellite with leapfrog and the configured softening.

The outputs have different jobs:

| Local file | Contents and meaning |
|---|---|
| `parameters.json` | Host/satellite parameters, integration settings and random seed used by this run |
| `snapshots.dat` | Saved positions, velocities and origin labels for particles |
| `sat_orbit.dat` | Step, time and satellite radius relative to the instantaneous host centre of mass |

Origin label `1` identifies host particles; label `2` identifies the satellite. Integration quantities use CGS units; presentation functions convert time and distance for plotting.

## Plot: local records to comparison

`scripts/plot.py` checks the selected local files with `check_saved_run.py` before creating output or allocating animation arrays. It then loads `src/analysis.py` and supplies the run's host mass, satellite mass, radius scale and softening. The analysis functions read that run's DAT files and write to the new plot directory.

`read_sat_orbit_min()` reads the radius record. Analytic Plummer density, velocity dispersion and circular speed enter `a_df_cgs()` and `dRdt_circular_ode()`. `integrate_R_theory()` advances the reference radius by midpoint RK2. `plot_tR_sim_vs_theory()` writes the radius comparison.

The reference uses a circular-orbit closure and a local velocity-distribution approximation to evolve a single radius. The N-body calculation evolves the sampled host and satellite particles. Read the host-centred radius definition when comparing their starting radii.

With `--gifs`, the plot command reads local snapshots, obtains a common host-speed range and calls `make_3d_speed_gif()` and `make_topdown_speed_gif()`. The existing frame selection uses `--max-frames`; playback uses `--fps`, and `--view-radius-kpc` sets the spatial window. Plotting uses the saved N-body states and calculates the analytic comparison for the radius PNG. `plot_settings.json` records the display settings.

## Source, retained example and new output

[examples/short-check/](../examples/short-check/) holds the selected DAT files, parameters, PNG, GIFs and validation record. It is a reference example; new executions write to ignored `outputs/` directories and refuse an existing destination. The example has 64 host particles, one satellite, 24 steps and seven saved snapshots.

[validation.json](../examples/short-check/validation.json) records the saved-state checks and same-configuration comparison. The CLI tests in `tests/test_cli.py` exercise previews, malformed local files, input limits and existing-output preservation. For a long-term inspiral study, compare longer calculations across particle numbers and timesteps.

Change the run CLI settings when comparing numerical resolution or duration. Change physical defaults in `src/simulation.py` when studying another host/satellite setup, and retain the resulting parameter record. Keep the analysis assumptions in `src/analysis.py` consistent with that choice. For a display-only revision, start from the saved DAT files and use a new plot directory.
