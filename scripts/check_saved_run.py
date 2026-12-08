"""Check the local files written by scripts/run.py before allocating plot arrays."""
from pathlib import Path
import json
import math


def _number(value):
    try:
        return not isinstance(value, bool) and isinstance(value, (int, float)) and math.isfinite(value)
    except OverflowError:
        return False


def _file_limit(path, max_bytes):
    if not path.is_file():
        raise ValueError(f"Missing local file: {path.name}. Select a completed run directory.")
    if path.stat().st_size > max_bytes:
        raise ValueError(f"{path.name} exceeds the input-file limit. Select a smaller run or raise --max-input-mib.")


def read_parameters(directory):
    path = directory / "parameters.json"
    _file_limit(path, 65536)
    parameters = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(parameters, dict):
        raise ValueError("parameters.json must contain an object.")
    for key in ("host_mass_msun", "satellite_mass_msun", "half_mass_radius_kpc", "dt_seconds"):
        value = parameters.get(key)
        if not _number(value) or value <= 0:
            raise ValueError(f"parameters.json: {key} must be finite and positive.")
    if not _number(parameters.get("softening_pc")) or parameters["softening_pc"] < 0:
        raise ValueError("parameters.json: softening_pc must be finite and nonnegative.")
    for key, minimum in (("host_particles", 2), ("satellite_particles", 1), ("steps", 1), ("snapshot_stride", 1)):
        value = parameters.get(key)
        if type(value) is not int or value < minimum:
            raise ValueError(f"parameters.json: {key} must be an integer of at least {minimum}.")
    if parameters["satellite_particles"] != 1:
        raise ValueError("This plot entry point expects one satellite particle.")
    if parameters["steps"] % parameters["snapshot_stride"]:
        raise ValueError("parameters.json: snapshot_stride must divide steps.")
    return parameters


def inspect_saved_run(directory: Path, include_snapshots=False, max_rows=250000, max_file_mib=64.0):
    """Validate row counts, finite values, origin labels and the recorded time grid."""
    parameters = read_parameters(directory)
    frames = parameters["steps"] // parameters["snapshot_stride"] + 1
    particles = parameters["host_particles"] + 1
    needed_rows = frames * particles if include_snapshots else frames
    if needed_rows > max_rows:
        raise ValueError(f"Requested input rows: {needed_rows}; limit is {max_rows}. Select a smaller run or raise --max-input-rows.")
    max_bytes = max_file_mib * 1024**2
    orbit_path = directory / "sat_orbit.dat"
    _file_limit(orbit_path, max_bytes)
    row_count = 0
    for line_number, line in enumerate(orbit_path.read_text(encoding="utf-8").splitlines(), 1):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        try:
            columns = line.split()
            if len(columns) != 3:
                raise ValueError
            step, time, radius = int(columns[0]), float(columns[1]), float(columns[2])
            expected_step = row_count * parameters["snapshot_stride"]
            if step != expected_step or not all(math.isfinite(x) for x in (time, radius)) or radius < 0:
                raise ValueError
            if not math.isclose(time, step * parameters["dt_seconds"], rel_tol=1e-12, abs_tol=0):
                raise ValueError
        except (ValueError, OverflowError):
            raise ValueError(f"sat_orbit.dat:{line_number}: expected step, finite time and nonnegative radius on the saved time grid.") from None
        row_count += 1
        if row_count > frames:
            raise ValueError(f"sat_orbit.dat:{line_number}: more rows than parameters.json specifies.")
    if row_count != frames:
        raise ValueError(f"sat_orbit.dat has {row_count} rows; parameters.json specifies {frames}.")
    if include_snapshots:
        snapshot_path = directory / "snapshots.dat"
        _file_limit(snapshot_path, max_bytes)
        frame_count = 0
        particle_count = 0
        with snapshot_path.open(encoding="utf-8") as stream:
            for line_number, line in enumerate(stream, 1):
                columns = line.split()
                if not columns:
                    continue
                try:
                    if columns[0] == "#":
                        if frame_count and particle_count != particles:
                            raise ValueError
                        if len(columns) != 5 or columns[1] != "step" or columns[3] != "time":
                            raise ValueError
                        step, time = int(columns[2]), float(columns[4])
                        if frame_count >= frames or step != frame_count * parameters["snapshot_stride"]:
                            raise ValueError
                        if not math.isfinite(time) or not math.isclose(time, step * parameters["dt_seconds"], rel_tol=1e-12, abs_tol=0):
                            raise ValueError
                        frame_count += 1
                        particle_count = 0
                    else:
                        if not frame_count or len(columns) != 7 or particle_count >= particles:
                            raise ValueError
                        if not all(math.isfinite(float(x)) for x in columns[:6]):
                            raise ValueError
                        expected_origin = 1 if particle_count < particles - 1 else 2
                        if int(columns[6]) != expected_origin:
                            raise ValueError
                        particle_count += 1
                except (ValueError, OverflowError):
                    raise ValueError(f"snapshots.dat:{line_number}: invalid frame header, particle row, origin label or frame size. Check the saved run.") from None
        if frame_count != frames or particle_count != particles:
            raise ValueError("snapshots.dat is incomplete; frame/particle counts differ from parameters.json.")
    return {"parameters": parameters, "snapshot_count": frames, "particle_count": particles,
            "input_rows": needed_rows, "checked_snapshots": include_snapshots}
