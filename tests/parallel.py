"""Compare OSIRIS results across MPI processes, OpenMP threads and restarts."""

import math
import os
import re
from pathlib import Path
import subprocess
import tempfile
import unittest

from charge import read_grid


BIN = Path.cwd() / "bin"
DECKS = Path(__file__).resolve().parents[1] / "decks/test"


class ParallelTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory(prefix="osiris-parallel-")
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)

    def simulate(self, directory, dim, ranks, threads, checkpoint=False, resume=False, report_current=True):
        case = "wave-1d" if dim == 1 else "charge-3d"
        deck = (DECKS / case).read_text()
        # Split along the slowest axis so each ZDF chunk is a contiguous slab.
        layout = "node_number(1) = " if dim == 1 else "node_number(1:3) = 1, 1, "
        deck = deck.replace(layout + "1,", layout + f"{ranks},\n  n_threads = {threads},")
        if not report_current:
            deck = deck.split("diag_current", 1)[0]
        if checkpoint:
            deck = deck.replace("tmax = 0.5,", "tmax = 0.25,")
            deck = deck.replace("space\n", "restart { ndump_fac = 2, }\nspace\n")
        if resume:
            deck = deck.replace("space\n", "restart { if_restart = .true., }\nspace\n")
        directory.mkdir(exist_ok=resume)
        (directory / "os-stdin").write_text(deck)
        env = os.environ.copy()
        for key in ("OSIRIS_WDIR", "OSIRIS_TEST", "OSIRIS_RESTART"):
            env.pop(key, None)
        env["OMP_NUM_THREADS"] = str(threads)
        result = subprocess.run(
            ["mpiexec", "-n", str(ranks), str(BIN / f"osiris-{dim}D.e")],
            cwd=str(directory), env=env, timeout=120, stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT, universal_newlines=True,
        )
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertIn("Osiris run completed normally", result.stdout)
        self.assertIn(f"Running on {ranks} processes, {threads} thread(s)", result.stdout)
        if checkpoint:
            self.assertRegex(result.stdout, r"Writing checkpoint information for timestep n =\s+2\b")
            self.assertFalse((directory / "MS/FLD/e1/e1-000003.zdf").exists())
        if resume:
            self.assertIn("Restarting simulation from checkpoint data", result.stdout)
            self.assertEqual(re.findall(r"(?m)^n =\s+(\d+),", result.stdout), ["3", "4"])
        return result.stdout

    def compare(self, reference, actual, name, tolerance):
        self.assertEqual(len(actual), len(reference), name)
        for i, (a, b) in enumerate(zip(reference, actual)):
            if not (math.isfinite(a) and math.isfinite(b) and abs(a - b) <= tolerance):
                self.fail(f"{name} at index {i}: expected {a}, got {b} (limit {tolerance})")

    def check_grids(self, reference, actual):
        paths = ["DENSITY/electrons/charge/charge-electrons"]
        paths.extend(f"FLD/{field}/{field}" for field in
                     ("e1", "e2", "e3", "b1", "b2", "b3", "j1", "j2", "j3"))
        for field in paths:
            for step in range(5):
                name = f"MS/{field}-{step:06d}.zdf"
                self.compare(read_grid(reference / name, (12, 14, 16)),
                             read_grid(actual / name, (12, 14, 16)), name, 2e-6)

    def test_charge(self):
        reference = self.root / "serial"
        self.simulate(reference, 3, 1, 1)
        for j in ("j1", "j2", "j3"):
            initial = read_grid(reference / f"MS/FLD/{j}/{j}-000000.zdf", (12, 14, 16))
            self.assertTrue(all(value == 0 for value in initial), j)
        for ranks, threads in ((1, 2), (2, 1), (2, 2)):
            with self.subTest(ranks=ranks, threads=threads):
                actual = self.root / f"{ranks}-{threads}"
                self.simulate(actual, 3, ranks, threads)
                self.check_grids(reference, actual)

    def test_wave(self):
        def energy(directory):
            lines = (directory / "HIST/fld_ene").read_text().splitlines()[2:]
            self.assertEqual(len(lines), 65)
            values = []
            for step, line in enumerate(lines):
                row = list(map(float, line.split()))
                self.assertEqual(len(row), 8)
                self.assertEqual(row[:2], [step, step / 8])
                values.extend(row[2:])
            return values

        reference = self.root / "serial"
        self.simulate(reference, 1, 1, 1)
        expected = energy(reference)
        for ranks, threads in ((1, 2), (2, 1), (2, 2)):
            with self.subTest(ranks=ranks, threads=threads):
                actual = self.root / f"{ranks}-{threads}"
                self.simulate(actual, 1, ranks, threads)
                self.compare(expected, energy(actual), "field energy", 2e-6)

    def test_restart_without_saved_current(self):
        # With no current reports the checkpoint has the original format.
        # If reports are enabled later, only the unavailable step is skipped.
        actual = self.root / "legacy"
        self.simulate(actual, 3, 1, 1, checkpoint=True, report_current=False)
        log = self.simulate(actual, 3, 1, 1, resume=True)
        self.assertIn("Skipping current report", log)
        for j in ("j1", "j2", "j3"):
            directory = actual / "MS/FLD" / j
            self.assertFalse((directory / f"{j}-000003.zdf").exists())
            current = read_grid(directory / f"{j}-000004.zdf", (12, 14, 16))
            self.assertGreater(max(map(abs, current)), 0)

    def test_restart(self):
        for ranks, threads in ((1, 1), (2, 2)):
            with self.subTest(ranks=ranks, threads=threads):
                reference = self.root / f"full-{ranks}"
                actual = self.root / f"restart-{ranks}"
                self.simulate(reference, 3, ranks, threads)
                self.simulate(actual, 3, ranks, threads, checkpoint=True)
                self.simulate(actual, 3, ranks, threads, resume=True)
                self.check_grids(reference, actual)


if __name__ == "__main__":
    unittest.main(verbosity=2)
