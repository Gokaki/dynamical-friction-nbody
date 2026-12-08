# Architecture and saved-data workflow

[Usage and existing plots](../README.md) · [Model and comparison equations](model.md)

The paired workflow generates a local numerical experiment, saves its states and then plots those saved files. It has no observational-data retrieval step. This separation lets a reader revise presentation while keeping the simulated realisation fixed.

## Entry points and core functions

| File | Responsibility |
|---|---|
| [scripts/run.py](../scripts/run.py) | Parse bounded run settings, prepare a new directory and write its parameters |
| [src/simulation.py](../src/simulation.py) | Plummer sampling, satellite initialisation, REBOUND evolution and snapshot/orbit writers |
| [scripts/plot.py](../scripts/plot.py) | Select saved output, load its physical parameters and choose PNG/GIF generation |
| [src/analysis.py](../src/analysis.py) | DAT readers, Plummer functions, Chandrasekhar comparison, reference integration and plotting |
| [src/legacy_host_satellite.py](../src/legacy_host_satellite.py) | Earlier separate configuration with optional analytic NFW force and speed statistics |
| [src/legacy_speed_views.py](../src/legacy_speed_views.py) | Earlier separate speed-coloured plotting implementation |

The two legacy modules are not implicit stages of the current `scripts/run.py`/`scripts/plot.py` path. Their defaults and optional NFW force must not be mixed with the paired example's settings.

## Run: parameters to saved states

`scripts/run.py` checks particle count, step count, a positive finite timestep and a snapshot stride dividing the step count. It imports `src/simulation.py`, sets those selected values on the module, records the corresponding physical parameters in `parameters.json` and calls `run_simulation()` in a new directory.

`sample_plummer_positions()` and `sample_plummer_velocities()` create the host realisation. The satellite's circular starting speed uses the analytic enclosed host mass. REBOUND integrates the self-gravitating host and satellite with leapfrog and the configured softening.

The outputs have different jobs:

| Local file | Contents and meaning |
|---|---|
| `parameters.json` | Host/satellite parameters, integration settings and random seed used by this run |
| `snapshots.dat` | Saved positions, velocities and origin labels for particles |
| `sat_orbit.dat` | Step, time and satellite radius relative to the instantaneous host centre of mass |

Origin label `1` identifies host particles; label `2` identifies the satellite. These are simulation labels, not personal or observational target identifiers. Integration quantities use CGS units; presentation functions convert time and distance for plotting.

## Plot: local records to comparison

`scripts/plot.py` reads `parameters.json` from the selected run, loads `src/analysis.py`, and supplies the saved host mass, satellite mass, radius scale and softening. It then directs the analysis functions to that run's DAT files and a new plot directory.

`read_sat_orbit_min()` reads the radius record. Analytic Plummer density, velocity dispersion and circular speed enter `a_df_cgs()` and `dRdt_circular_ode()`. `integrate_R_theory()` advances the reference radius by midpoint RK2. `plot_tR_sim_vs_theory()` writes the radius comparison.

The reference assumes a circular-orbit closure and local velocity-distribution approximation; it is a comparison model rather than the same equations as the finite N-body realisation. Read the radius definition before interpreting a small discrepancy at the starting time.

With `--gifs`, the plot command reads local snapshots, obtains a common host-speed range and calls `make_3d_speed_gif()` and `make_topdown_speed_gif()`. It does not rerun the N-body integration. It can still recompute the analytic comparison when writing the radius plot.

## Source, retained example and new output

[examples/short-check/](../examples/short-check/) holds the selected DAT files, parameters, PNG, GIFs and validation record. It is a reference example; new executions write to ignored `outputs/` directories and refuse an existing destination. The example has 64 host particles, one satellite, 24 steps and seven saved snapshots.

[validation.json](../examples/short-check/validation.json) records the saved-state checks and same-configuration comparison. There is no standalone test suite or CI workflow in this package. Long-term inspiral, particle-number convergence and timestep convergence require separate calculations; the short saved example does not establish them.

Change the run CLI settings when comparing numerical resolution or duration. Change physical defaults in `src/simulation.py` when studying another host/satellite setup, and retain the resulting parameter record. Keep the analysis assumptions in `src/analysis.py` consistent with that choice. For a display-only revision, start from the saved DAT files and use a new plot directory.
