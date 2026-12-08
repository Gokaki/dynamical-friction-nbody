"""Plot the retained radius comparison; optionally render the particle GIFs."""
from pathlib import Path
import argparse
import importlib.util
import json
import os

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_directory", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--gifs", action="store_true")
    args = parser.parse_args()
    source = args.run_directory.resolve()
    output = args.output.resolve()
    if output.exists():
        parser.error("Choose a new output directory")
    parameters = json.loads((source / "parameters.json").read_text())
    os.environ.setdefault("MPLBACKEND", "Agg")
    spec = importlib.util.spec_from_file_location("friction_analysis", ROOT / "src/analysis.py")
    analysis = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(analysis)
    analysis.M1_MSUN = parameters["host_mass_msun"]
    analysis.M2_MSUN = parameters["satellite_mass_msun"]
    analysis.R_HALF_KPC = parameters["half_mass_radius_kpc"]
    analysis.EPS_PC = parameters["softening_pc"]
    analysis.S_HOST = 24.0
    analysis.ALPHA_HOST = 0.75
    analysis.FPS = 3
    analysis.SAT_ORBIT_PATH = source / "sat_orbit.dat"
    analysis.SNAPSHOTS_PATH = source / "snapshots.dat"
    output.mkdir(parents=True, exist_ok=False)
    previous = Path.cwd()
    try:
        os.chdir(output)
        analysis.plot_tR_sim_vs_theory()
        if args.gifs:
            positions, velocities, origins, times = analysis.read_snapshots_dat(analysis.SNAPSHOTS_PATH)
            low, high = analysis.compute_global_speed_range(velocities, origins)
            analysis.make_3d_speed_gif(positions, velocities, origins, times, low, high)
            analysis.make_topdown_speed_gif(positions, velocities, origins, times, low, high)
    finally:
        os.chdir(previous)
    print("Saved plots in", args.output)


if __name__ == "__main__":
    main()
