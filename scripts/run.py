"""Run a Plummer host and one satellite, saving particle states and host-centred radius."""
from pathlib import Path
import argparse
import importlib.util
import json
import os
import sys
import math

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--particles", type=int, default=64, help="Host particles; one satellite is added. Minimum two.")
    parser.add_argument("--steps", type=int, default=24, help="Positive number of integration steps.")
    parser.add_argument("--snapshot-stride", type=int, default=4, help="Save every Nth step, including step zero; N must divide --steps.")
    parser.add_argument("--dt-seconds", type=float, default=1.2e13, help="Finite positive integration timestep in seconds.")
    parser.add_argument("--output", type=Path, required=True, help="Fresh directory for parameters.json and DAT files.")
    parser.add_argument("--dry-run", action="store_true", help="Inspect resolved parameters, saved rows and requested work before starting.")
    parser.add_argument("--max-pair-steps", type=int, default=10000000, help="Limit particle pairs multiplied by integration steps, a workload indicator.")
    parser.add_argument("--max-snapshot-rows", type=int, default=250000, help="Limit particle rows across all saved snapshots.")
    args = parser.parse_args()
    if args.particles < 2 or args.steps < 1 or args.snapshot_stride < 1:
        parser.error("particles must be at least two; steps and stride must be positive")
    if not math.isfinite(args.dt_seconds) or args.dt_seconds <= 0:
        parser.error("dt-seconds must be finite and positive")
    if args.snapshot_stride > args.steps or args.steps % args.snapshot_stride:
        parser.error("Choose a snapshot stride that divides the step count")
    if args.max_pair_steps < 1 or args.max_snapshot_rows < 1:
        parser.error("Work and snapshot-row limits must be positive integers.")
    total_particles = args.particles + 1
    snapshots = args.steps // args.snapshot_stride + 1
    pairs = total_particles * (total_particles - 1) // 2
    pair_steps = pairs * args.steps
    rows = total_particles * snapshots
    if pair_steps > args.max_pair_steps:
        parser.error(f"Particle pairs × steps is {pair_steps}; limit is {args.max_pair_steps}. Reduce particles/steps or explicitly raise --max-pair-steps.")
    if rows > args.max_snapshot_rows:
        parser.error(f"Requested snapshot rows: {rows}; limit is {args.max_snapshot_rows}. Increase --snapshot-stride or explicitly raise --max-snapshot-rows.")
    try:
        duration = args.steps * args.dt_seconds
        if not math.isfinite(duration):
            raise ValueError
    except (OverflowError, ValueError):
        parser.error("The simulated duration is too large. Reduce steps or dt-seconds.")
    output = args.output.resolve()
    if args.output.is_symlink() or output.exists():
        parser.error("Output already exists. Choose a new output directory.")
    module_spec = importlib.util.spec_from_file_location("plummer_simulation", ROOT / "src/simulation.py")
    model = importlib.util.module_from_spec(module_spec)
    module_spec.loader.exec_module(model)
    model.N1 = args.particles
    model.steps = args.steps
    model.snapshot_stride = args.snapshot_stride
    model.dt = args.dt_seconds
    parameters = {"host_particles": model.N1, "satellite_particles": 1,
                  "host_mass_msun": model.M1_MSUN, "satellite_mass_msun": model.M2_MSUN,
                  "half_mass_radius_kpc": model.R_HALF_KPC, "satellite_initial_radius_kpc": model.R0_KPC,
                  "dt_seconds": model.dt, "steps": model.steps, "snapshot_stride": model.snapshot_stride,
                  "softening_pc": model.softening_pc, "seed": 42, "integrator": "leapfrog"}
    plan = {"output": str(args.output), "parameters": parameters, "particle_count": total_particles,
            "snapshot_count": snapshots, "snapshot_particle_rows": rows,
            "duration_seconds": duration, "particle_pairs_times_steps": pair_steps,
            "work_note": "Direct-gravity work grows with particle pairs and steps; elapsed time depends on the machine."}
    if args.dry_run:
        print(json.dumps(plan, indent=2))
        return
    try:
        output.mkdir(parents=True, exist_ok=False)
    except OSError as exc:
        parser.error(f"Could not create the output directory: {exc}")
    with (output / "parameters.json").open("x") as handle:
        json.dump(parameters, handle, indent=2)
        handle.write("\n")
    previous = Path.cwd()
    print(f"Integrating {total_particles} particles over {args.steps} steps; saving {snapshots} snapshots...", file=sys.stderr)
    try:
        os.chdir(output)
        model.run_simulation()
    finally:
        os.chdir(previous)
    print(json.dumps({"output": str(args.output), "parameters": parameters}, indent=2))


if __name__ == "__main__":
    main()
