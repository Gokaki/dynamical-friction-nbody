# Dynamical friction in a Plummer host

This study follows one massive satellite particle moving through a sampled, self-gravitating Plummer host. It saves particle snapshots and the satellite's distance from the host centre of mass, then compares that radius with a Chandrasekhar dynamical-friction approximation using a circular-orbit closure.

[Architecture and file/data flow](docs/architecture.md)

I used the project to study how the physical model determines the initial conditions and the resulting orbit. I defined the model comparisons, calculation workflow and result checks, and inspected the trajectories and plots. AI helps me write and check code, making it easier to test and revise those choices.

## Who this is for

Use the saved example or run a small calculation to compare the satellite's N-body orbit with an analytic dynamical-friction approximation. Read the host-centred radius definition and reference assumptions alongside the curves: their difference depends on the sampled host and numerical settings as well as the physical model.

## Follow one calculation from inputs to plots

1. Open the [saved radius comparison](examples/short-check/tR_sim_vs_theory.png), [parameters](examples/short-check/parameters.json) and [short-run checks](examples/short-check/validation.json) before installing anything. The example is already included.
2. Read [the model notes](docs/model.md), especially the host-centred radius and the circular-orbit closure used by the analytic comparison.
3. Run the commands below into fresh directories. `scripts/run.py` creates the sampled host and satellite, integrates them, and writes `snapshots.dat`, `sat_orbit.dat` and `parameters.json`.
4. Run `scripts/plot.py` on that directory to compare the stored radius with the analytic curve. Add its documented `--gifs` option to inspect velocity-coloured particle views. Plotting reads the saved files, so changing display choices does not require rerunning the simulation.
5. For another comparison, change particle count, steps or snapshot stride and choose a fresh directory.

| Input | Reader action | Output |
|---|---|---|
| Host/satellite parameters, random seed and run settings | Generate the host and integrate with REBOUND | Particle snapshots and the satellite's host-centred radius |
| Saved parameters and orbit | Evaluate the Plummer/Chandrasekhar comparison | Radius-versus-time PNG |
| Saved position/velocity snapshots | Render velocity-coloured views | 3D and orbital-plane GIFs |

The existing animations are retained results from the small example:

![Velocity-coloured particles in the retained 3D example](examples/short-check/view_3d_speed.gif)

![Velocity-coloured particles in the retained orbital-plane example](examples/short-check/view_topdown_speed.gif)

Both animations have seven saved frames. Their corresponding radius plot appears below.

## Choices that make iteration inspectable

Separate simulation and plotting entry points let a reader revise a view using stored snapshots. The plot entry point reads the run's parameter file, keeping its host mass and softening tied to the selected data. Fresh output directories and exclusive creation retain earlier results.

The small-example views were revised because the initial markers were faint and labels overlapped. Larger markers, an oblique 3D camera, kpc tick labels and slower playback make the retained particle motion easier to inspect. The plotting changes preserved the theoretical numerical functions and radius-comparison image, as recorded in the preparation checks.


## Run a small example

Use Python with the packages in `requirements.txt`:

```sh
python -m pip install -r requirements.txt
python scripts/run.py --particles 64 --steps 24 --snapshot-stride 4 --output outputs/check-001 --dry-run
python scripts/run.py --particles 64 --steps 24 --snapshot-stride 4 --output outputs/check-001
python scripts/plot.py outputs/check-001 --output outputs/plots-001 --dry-run
python scripts/plot.py outputs/check-001 --output outputs/plots-001
```

Choose a fresh destination for each new calculation or set of plots. `run.py` writes `snapshots.dat`, `sat_orbit.dat` and `parameters.json`; `plot.py` writes the radius comparison. Add `--gifs` for the velocity-coloured 3D and orbital-plane animations.

Use `--dry-run` to inspect the selected settings and output path first. The run preview reports the simulated duration in seconds, saved particle rows and particle pairs multiplied by integration steps. The last quantity helps compare requested work; actual elapsed time depends on the machine. The defaults limit that product to 10,000,000 and snapshot rows to 250,000. Reduce particle count or steps, increase the snapshot stride, or explicitly adjust `--max-pair-steps` and `--max-snapshot-rows` after inspecting the preview.

To make a short animation from the saved run:

```sh
python scripts/plot.py outputs/check-001 --gifs --max-frames 20 --fps 3 --view-radius-kpc 220 --output outputs/views-001 --dry-run
python scripts/plot.py outputs/check-001 --gifs --max-frames 20 --fps 3 --view-radius-kpc 220 --output outputs/views-001
```

`--max-frames` selects evenly spaced saved frames including the endpoints; `--fps` controls playback. The view radius is the half-width of each spatial axis, and particles outside that box are clipped. These settings change the view of the saved states. The PNG and GIFs are written with `plot_settings.json` in the new output directory.

Before rendering, the plot entry checks saved parameters, row counts, finite values and times. With `--gifs`, it also checks every particle row and origin label. Errors identify the local file and, where applicable, its line. DAT inputs are limited to 64 MiB each and 250,000 input rows by default; use `--max-input-mib` and `--max-input-rows` to select explicit limits. Pillow keeps animation frames in memory, so start with a small frame limit when inspecting a large saved run.


## Recorded example and checks

![Short-run radius comparison](examples/short-check/tR_sim_vs_theory.png)

The saved [small example](examples/short-check/) has 64 host particles, one satellite, 24 steps and seven snapshots. The paired outputs are byte-identical to the original script run with those same reduced settings. Independent calculations from the saved snapshots give a maximum relative total-energy drift of `1.87e-9` and linear-momentum drift of `1.52e-15`. The orbit-file radius exactly matches the satellite distance from the host centre of mass recomputed from those snapshots.

The GIFs and [numerical record](examples/short-check/validation.json) are saved alongside the data. For a quantitative long-term inspiral study, compare longer runs across particle counts, timesteps and softening lengths while keeping the initial-condition choices documented.

## Model

The retained paired scripts use a host mass of `1e12 Msun`, Plummer half-mass radius of `90 kpc`, satellite mass of `8.8e8 Msun` and initial satellite radius of `90 kpc`. The satellite starts tangentially at the circular speed from the host's enclosed Plummer mass. All integration quantities use CGS units. The leapfrog integration uses a common `100 pc` softening.

The original study configuration contains 6,500 host particles and 31,000 steps with `dt=1.2e13 s`. The CLI above selects the bounded example explicitly while preserving the model parameters. See [the model notes](docs/model.md) for sampling, the reference approximation and the output definitions.

## Retained implementation

- [`src/simulation.py`](src/simulation.py): actual Plummer sampling, satellite initialisation, REBOUND evolution and data writers from the paired study.
- [`src/analysis.py`](src/analysis.py): actual orbit reader, analytic host functions, Coulomb-logarithm choices, circular-closure integration and plotting.
- [`src/legacy_host_satellite.py`](src/legacy_host_satellite.py): earlier configurable host/satellite experiment with an optional external NFW potential and host speed statistics.
- [`src/legacy_speed_views.py`](src/legacy_speed_views.py): earlier velocity-coloured spatial and orbital-plane views.
- `scripts/`: bounded execution and plotting entry points.

Run the CLI and saved-file checks with `python -m unittest discover -s tests -v`.


## Software

Python and NumPy prepare and read the model data. [REBOUND](https://rebound.hanno-rein.de/) provides the N-body integrator; Matplotlib and Pillow produce plots and GIFs. Upstream software retains its authorship and licences. A licence for this project's own materials has not yet been selected.
