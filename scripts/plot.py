"""Plot the satellite radius from saved local output, with optional particle GIFs."""
from pathlib import Path
import argparse
import importlib.util
import json
import os
import math
import warnings
from check_saved_run import inspect_saved_run

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("run_directory", type=Path, help="Completed local run with parameters.json and sat_orbit.dat.")
    parser.add_argument("--output", type=Path, required=True, help="Fresh directory for comparison plots.")
    parser.add_argument("--gifs", action="store_true", help="Also read snapshots.dat and render particle animations.")
    parser.add_argument("--max-frames", type=int, default=60, help="Maximum GIF frames, selected evenly including endpoints; minimum two.")
    parser.add_argument("--fps", type=int, default=3, help="GIF playback frames per second, from 1 to 60.")
    parser.add_argument("--view-radius-kpc", type=float, default=220.0, help="Half-width of the particle view in kpc; particles outside this box are clipped.")
    parser.add_argument("--max-input-rows", type=int, default=250000, help="Limit orbit rows, or total particle rows when --gifs is selected.")
    parser.add_argument("--max-input-mib", type=float, default=64.0, help="Maximum size of each local DAT input in MiB.")
    parser.add_argument("--dry-run", action="store_true", help="Check saved inputs and inspect plot settings before rendering.")
    args = parser.parse_args()
    source = args.run_directory.resolve()
    output = args.output.resolve()
    if args.output.is_symlink() or output.exists():
        parser.error("Output already exists. Choose a new output directory.")
    if args.max_frames < 2 or not 1 <= args.fps <= 60 or args.max_input_rows < 1:
        parser.error("Use max-frames >= 2, fps from 1 to 60 and a positive input-row limit.")
    if any(not math.isfinite(value) or value <= 0 for value in (args.view_radius_kpc * 1000.0, args.max_input_mib * 1024**2)):
        parser.error("View radius and input-file limit must be finite and positive.")
    try:
        checked = inspect_saved_run(source, args.gifs, args.max_input_rows, args.max_input_mib)
    except (OSError, UnicodeError, ValueError) as exc:
        parser.error(str(exc))
    parameters = checked["parameters"]
    settings = {"snapshot_count": checked["snapshot_count"], "particle_count": checked["particle_count"],
                "rendered_gif_frames": min(args.max_frames, checked["snapshot_count"]) if args.gifs else 0,
                "fps": args.fps, "view_radius_kpc": args.view_radius_kpc,
                "input_rows_checked": checked["input_rows"], "output": str(args.output)}
    if args.dry_run:
        print(json.dumps(settings, indent=2))
        return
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
    analysis.FPS = args.fps
    analysis.MAX_FRAMES = args.max_frames
    analysis.PLOT_RANGE_PC = args.view_radius_kpc * 1000.0
    analysis.plt.rcParams["axes.formatter.useoffset"] = False
    analysis.SAT_ORBIT_PATH = source / "sat_orbit.dat"
    analysis.SNAPSHOTS_PATH = source / "snapshots.dat"
    try:
        output.mkdir(parents=True, exist_ok=False)
    except OSError as exc:
        parser.error(f"Could not create the plot directory: {exc}")
    (output / "plot_settings.json").write_text(json.dumps({key: value for key, value in settings.items() if key != "output"}, indent=2) + "\n")
    previous = Path.cwd()
    try:
        os.chdir(output)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message="FigureCanvasAgg is non-interactive, and thus cannot be shown", category=UserWarning)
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
