# Dynamical friction in a Plummer host

This study follows one massive satellite particle moving through a sampled, self-gravitating Plummer host. It saves particle snapshots and the satellite's distance from the host centre of mass, then compares that radius with a Chandrasekhar dynamical-friction approximation using a circular-orbit closure.

[Architecture and file/data flow](docs/architecture.md)

I used the project to study how a physical model becomes initial conditions, an N-body calculation and a comparison plot. The implementation and later organisation used AI assistance. My wider work focuses on understanding the model, comparing choices and checking the outputs.

## Who this is for

This is for readers comparing an N-body satellite orbit with an analytic dynamical-friction approximation. The practical need is to keep the sampled host, the radius definition and the reference model visible together: a difference between curves can reflect the model assumptions, the finite particle realisation or numerical settings.

## Follow one calculation from inputs to plots

1. Open the [saved radius comparison](examples/short-check/tR_sim_vs_theory.png), [parameters](examples/short-check/parameters.json) and [short-run checks](examples/short-check/validation.json) before installing anything. The example is already included.
2. Read [the model notes](docs/model.md), especially the host-centred radius and the circular-orbit closure used by the analytic comparison.
3. Run the commands below into fresh directories. `scripts/run.py` creates the sampled host and satellite, integrates them, and writes `snapshots.dat`, `sat_orbit.dat` and `parameters.json`.
4. Run `scripts/plot.py` on that directory to compare the stored radius with the analytic curve. Add its documented `--gifs` option to inspect velocity-coloured particle views. Plotting reads the saved files, so changing display choices does not require rerunning the simulation.
5. For a new physical comparison, change the requested particle count, steps or snapshot stride and retain the earlier directory. Interpret a longer run with comparisons of timestep, particle number and softening; the included short result checks the software and output definitions.

| Input | Reader action | Output |
|---|---|---|
| Host/satellite parameters, random seed and run settings | Generate the host and integrate with REBOUND | Particle snapshots and the satellite's host-centred radius |
| Saved parameters and orbit | Evaluate the Plummer/Chandrasekhar comparison | Radius-versus-time PNG |
| Saved position/velocity snapshots | Render velocity-coloured views | 3D and orbital-plane GIFs |

The existing animations are retained results from the small example:

![Velocity-coloured particles in the retained 3D example](examples/short-check/view_3d_speed.gif)

![Velocity-coloured particles in the retained orbital-plane example](examples/short-check/view_topdown_speed.gif)

Both animations have seven saved frames. The radius plot below covers only a small change over a short interval. It supports inspecting the data and comparison path; it does not demonstrate a converged long-term inspiral.

## Choices that make iteration inspectable

Separate simulation and plotting entry points let a reader revise a view using stored snapshots. The plot entry point reads the run's parameter file, keeping its host mass and softening tied to the selected data. Fresh output directories and exclusive creation retain earlier results.

The small-example views were revised because the initial markers were faint and labels overlapped. Larger markers, an oblique 3D camera, kpc tick labels and slower playback make the retained particle motion easier to inspect. The plotting changes preserved the theoretical numerical functions and radius-comparison image, as recorded in the preparation checks.

My role was to use the project to understand the model, compare choices and inspect outputs, with AI assistance for implementation and organisation. The repository retains the actual simulation and analysis functions rather than replacing them with an illustrative mock calculation. Model assumptions and the recorded scope of verification remain below.

## Run a small example

Use Python with the packages in `requirements.txt`:

```sh
python -m pip install -r requirements.txt
python scripts/run.py --particles 64 --steps 24 --snapshot-stride 4 --output outputs/check-001
python scripts/plot.py outputs/check-001 --output outputs/plots-001
```

Choose a fresh output directory for each command. The first command creates `snapshots.dat`, `sat_orbit.dat` and `parameters.json`. The second writes the radius comparison. Add `--gifs` for the velocity-coloured 3D and orbital-plane animations.

The short example checks the software and output path with a small particle count. Studying dynamical friction quantitatively requires longer runs and comparisons of particle number, timestep, softening and initial conditions.

## Recorded example and checks

![Short-run radius comparison](examples/short-check/tR_sim_vs_theory.png)

The saved [small example](examples/short-check/) has 64 host particles, one satellite, 24 steps and seven snapshots. The paired outputs are byte-identical to the original script run with those same reduced settings. Independent calculations from the saved snapshots give a maximum relative total-energy drift of `1.87e-9` and linear-momentum drift of `1.52e-15`. The orbit-file radius exactly matches the satellite distance from the host centre of mass recomputed from those snapshots.

The GIFs and [numerical record](examples/short-check/validation.json) are retained alongside the data. These checks describe the short example.

## Model

The retained paired scripts use a host mass of `1e12 Msun`, Plummer half-mass radius of `90 kpc`, satellite mass of `8.8e8 Msun` and initial satellite radius of `90 kpc`. The satellite starts tangentially at the circular speed from the host's enclosed Plummer mass. All integration quantities use CGS units. The leapfrog integration uses a common `100 pc` softening.

The original study configuration contains 6,500 host particles and 31,000 steps with `dt=1.2e13 s`. The CLI above selects the bounded example explicitly while preserving the model parameters. See [the model notes](docs/model.md) for sampling, the reference approximation and the output definitions.

## Retained implementation

- [`src/simulation.py`](src/simulation.py): actual Plummer sampling, satellite initialisation, REBOUND evolution and data writers from the paired study.
- [`src/analysis.py`](src/analysis.py): actual orbit reader, analytic host functions, Coulomb-logarithm choices, circular-closure integration and plotting.
- [`src/legacy_host_satellite.py`](src/legacy_host_satellite.py): earlier configurable host/satellite experiment with an optional external NFW potential and host speed statistics.
- [`src/legacy_speed_views.py`](src/legacy_speed_views.py): earlier velocity-coloured spatial and orbital-plane views.
- `scripts/`: bounded execution and plotting entry points.

The English edition preserves the simulation and theoretical numerical expressions. It translates documentation and messages, wraps the paired simulation in a callable function, and uses exclusive output creation. The plotting entry point also makes small-example markers visible, slows playback and shows spatial tick labels in kpc. Its 3D view uses an oblique camera. The optional NFW legacy script remains a separate configuration.

## Software

Python and NumPy prepare and read the model data. [REBOUND](https://rebound.hanno-rein.de/) provides the N-body integrator; Matplotlib and Pillow produce plots and GIFs. Upstream software retains its authorship and licences. A licence for this project's own materials remains for the owner's publication review.
