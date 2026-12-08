"""Run a bounded configuration of the retained Plummer/satellite simulation."""
from pathlib import Path
import argparse
import importlib.util
import json
import os
import sys
import math

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--particles", type=int, default=64, help="Number of host particles")
    parser.add_argument("--steps", type=int, default=24)
    parser.add_argument("--snapshot-stride", type=int, default=4)
    parser.add_argument("--dt-seconds", type=float, default=1.2e13)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.particles < 2 or args.steps < 1 or args.snapshot_stride < 1:
        parser.error("particles must be at least two; steps and stride must be positive")
    if not math.isfinite(args.dt_seconds) or args.dt_seconds <= 0:
        parser.error("dt-seconds must be finite and positive")
    if args.snapshot_stride > args.steps or args.steps % args.snapshot_stride:
        parser.error("Choose a snapshot stride that divides the step count")
    output = args.output.resolve()
    if output.exists():
        parser.error("Choose a new output directory")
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
    output.mkdir(parents=True, exist_ok=False)
    with (output / "parameters.json").open("x") as handle:
        json.dump(parameters, handle, indent=2)
        handle.write("\n")
    previous = Path.cwd()
    try:
        os.chdir(output)
        model.run_simulation()
    finally:
        os.chdir(previous)
    print(json.dumps({"output": str(args.output), "parameters": parameters}, indent=2))


if __name__ == "__main__":
    main()
