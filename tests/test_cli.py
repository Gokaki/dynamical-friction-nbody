"""Check bounded previews, local input validation and output preservation."""
from pathlib import Path
import json
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]


class UsageTests(unittest.TestCase):
    def setUp(self):
        self.scratch = tempfile.TemporaryDirectory(dir=ROOT / "outputs", prefix="cli-test-")
        self.base = Path(self.scratch.name)

    def tearDown(self):
        self.scratch.cleanup()

    def command(self, script, *args):
        return subprocess.run([sys.executable, "-B", str(ROOT / "scripts" / script), *map(str, args)],
                              capture_output=True, text=True, timeout=20)

    def fixture(self):
        source = self.base / "data"
        source.mkdir()
        parameters = {"host_particles": 2, "satellite_particles": 1, "host_mass_msun": 1e12,
                      "satellite_mass_msun": 8.8e8, "half_mass_radius_kpc": 90,
                      "softening_pc": 100, "steps": 1, "snapshot_stride": 1, "dt_seconds": 1}
        (source / "parameters.json").write_text(json.dumps(parameters))
        (source / "sat_orbit.dat").write_text("# step t[s] R[cm]\n0 0 1\n1 1 1\n")
        (source / "snapshots.dat").write_text("".join(
            f"# step {step} time {step}\n1 0 0 0 1 0 1\n-1 0 0 0 -1 0 1\n0 1 0 1 0 0 2\n" for step in range(2)))
        return source

    def test_run_preview_counts_and_no_directory(self):
        output = self.base / "run"
        result = self.command("run.py", "--particles", 4, "--steps", 2, "--snapshot-stride", 1,
                              "--output", output, "--dry-run")
        self.assertEqual(result.returncode, 0, result.stderr)
        plan = json.loads(result.stdout)
        self.assertEqual(plan["snapshot_particle_rows"], 15)
        self.assertEqual(plan["particle_pairs_times_steps"], 20)
        self.assertFalse(output.exists())

    def test_invalid_run_and_large_request(self):
        for flags in [("--dt-seconds", "nan"), ("--particles", "1"),
                      ("--steps", "5", "--snapshot-stride", "2"), ("--particles", "10000000")]:
            with self.subTest(flags=flags):
                output = self.base / "bad-run"
                result = self.command("run.py", *flags, "--output", output)
                self.assertEqual(result.returncode, 2)
                self.assertFalse(output.exists())

    def test_plot_preview_checks_frames_and_no_directory(self):
        source = self.fixture()
        output = self.base / "plots"
        result = self.command("plot.py", source, "--gifs", "--max-frames", 2,
                              "--output", output, "--dry-run")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(json.loads(result.stdout)["rendered_gif_frames"], 2)
        self.assertFalse(output.exists())

    def test_truncated_and_nonfinite_snapshots(self):
        source = self.fixture()
        path = source / "snapshots.dat"
        original = path.read_text()
        for content in [original[:-10], original.replace("1 0 0 0 1 0 1", "nan 0 0 0 1 0 1", 1),
                        original.replace("0 1 0 1 0 0 2", "0 1 0 1 0 0 1", 1)]:
            with self.subTest(content=content):
                path.write_text(content)
                output = self.base / "bad-plots"
                result = self.command("plot.py", source, "--gifs", "--output", output, "--dry-run")
                self.assertEqual(result.returncode, 2)
                self.assertIn("snapshots.dat", result.stderr)
                self.assertFalse(output.exists())

    def test_bad_parameters_and_existing_output(self):
        source = self.fixture()
        output = self.base / "plots"
        (source / "parameters.json").write_text('{"host_mass_msun": NaN}')
        result = self.command("plot.py", source, "--output", output)
        self.assertEqual(result.returncode, 2)
        self.assertFalse(output.exists())
        output.mkdir()
        (output / "keep.txt").write_text("keep")
        result = self.command("plot.py", source, "--output", output)
        self.assertEqual(result.returncode, 2)
        self.assertEqual((output / "keep.txt").read_text(), "keep")

    def test_input_row_limit(self):
        source = self.fixture()
        result = self.command("plot.py", source, "--gifs", "--max-input-rows", 2,
                              "--output", self.base / "limit", "--dry-run")
        self.assertEqual(result.returncode, 2)
        self.assertIn("input rows", result.stderr)


if __name__ == "__main__":
    unittest.main()
