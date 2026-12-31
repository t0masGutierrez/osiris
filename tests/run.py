"""Run the OSIRIS examples and check input handling on one process."""

import math
import os
from pathlib import Path
import re
import subprocess
import tempfile
import unittest

from charge import check_charge, check_charge_3d, read_grid
from smoothing import check_smoothing_3d
from wave_sensitivity import wave_energy


BIN = Path.cwd() / "bin"
DECKS = Path(__file__).resolve().parents[1] / "decks" / "test"


class OsirisTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory(prefix="osiris-")
        self.addCleanup(temp.cleanup)
        self.directory = Path(temp.name)

    def run_case(self, exe, directory, arguments, expected_text, expect_success=True):
        env = os.environ.copy()
        for key in ("OSIRIS_WDIR", "OSIRIS_TEST", "OSIRIS_RESTART"):
            env.pop(key, None)
        env["OMP_NUM_THREADS"] = "1"
        result = subprocess.run(
            [str(exe), *arguments], cwd=str(directory), env=env, timeout=300,
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True,
        )
        if expect_success:
            self.assertEqual(result.returncode, 0, result.stdout)
        else:
            # A signal or a crash is not a successful input check.
            self.assertGreater(result.returncode, 0, result.stdout)
        self.assertIn(expected_text, result.stdout)
        return result.stdout

    def test_examples(self):
        for dim in (1, 2, 3):
            with self.subTest(dim=dim):
                directory = self.directory / str(dim)
                directory.mkdir()
                deck = DECKS / f"base-{dim}d"
                (directory / "os-stdin").write_bytes(deck.read_bytes())
                self.run_case(BIN / f"osiris-{dim}D.e", directory, [],
                              "Osiris run completed normally")

    def test_uniform_field_energy(self):
        # In a periodic vacuum each uniform field keeps its initial energy.
        # The length is 8 and the energy is length * field**2 / 2.
        deck = DECKS / "uniform-1d"
        (self.directory / "os-stdin").write_bytes(deck.read_bytes())
        self.run_case(BIN / "osiris-1D.e", self.directory, [],
                      "Osiris run completed normally")
        history = self.directory / "HIST" / "fld_ene"
        rows = history.read_text().splitlines()[2:]
        self.assertEqual(len(rows), 5)
        for step, row in enumerate(rows):
            with self.subTest(step=step):
                # Iteration, time, B1, B2, B3, E1, E2, E3.
                expected = [step, step / 8, 4, 0, 0, 0, 16, 0]
                self.assertEqual([float(x) for x in row.split()], expected)

    def test_charge_conservation(self):
        check_charge(self)

    def test_smoothing_3d(self):
        check_smoothing_3d(self, BIN / "osiris-3D.e", DECKS / "charge-3d")

    def test_charge_conservation_3d(self):
        check_charge_3d(self)

    def test_standing_wave(self):
        (self.directory / "os-stdin").write_bytes((DECKS / "wave-1d").read_bytes())
        self.run_case(BIN / "osiris-1D.e", self.directory, [],
                      "Osiris run completed normally")
        # For the Yee scheme, sin(omega*dt/2) = (dt/dx)*sin(k*dx/2).
        # The magnetic field at integer times averages two half steps.
        cells, dt, dx = 32, 0.125, 0.25
        half_phase = math.asin(dt / dx * math.sin(math.pi / cells))
        average = math.cos(half_phase)
        # Initial energy is the integral of sin(k*x)**2 / 2 over one period.
        energy = cells * dx / 4
        history = self.directory / "HIST" / "fld_ene"
        rows = history.read_text().splitlines()[2:]
        self.assertEqual(len(rows), 65)
        for step, row in enumerate(rows):
            with self.subTest(step=step):
                n, time, b1, b2, b3, e1, e2, e3 = map(float, row.split())
                self.assertEqual((n, time), (step, step * dt))
                self.assertEqual((b1, b2, e1, e3), (0, 0, 0, 0))
                phase = 2 * step * half_phase
                electric = math.cos(phase)
                magnetic = -average * math.sin(phase)
                self.assertAlmostEqual(e2, energy * electric**2, delta=1e-5)
                self.assertAlmostEqual(b3, energy * magnetic**2, delta=1e-5)
                self.assertAlmostEqual(e2 + b3 / average**2, energy, delta=1e-5)

                # Also check the signs and spatial offsets in the saved fields.
                if step % 16 == 0:
                    for name in ("e2", "b3"):
                        path = self.directory / "MS" / "FLD" / name / f"{name}-{step:06d}.zdf"
                        values = read_grid(path)
                        self.assertEqual(len(values), cells)
                        for i, value in enumerate(values):
                            kdx = 2 * math.pi / cells
                            if name == "e2":
                                expected = electric * math.sin((i + 0.5) * kdx)
                            else:
                                expected = magnetic * math.cos((i + 1) * kdx)
                            self.assertAlmostEqual(value, expected, delta=5e-6,
                                                   msg=f"{name}, cell {i}")

    def test_wave_convergence(self):
        # In vacuum the exact electric energy is 2*cos(pi*t/4)**2.
        # Halving both spacings should reduce the maximum error by about four.
        deck = (DECKS / "wave-1d").read_text()
        errors = []
        for cells in (32, 64):
            directory = self.directory / str(cells)
            directory.mkdir()
            dt = 4 / cells
            case = deck.replace("nx_p(1) = 32", f"nx_p(1) = {cells}")
            case = case.replace("dt = 0.125", f"dt = {dt}")
            (directory / "os-stdin").write_text(case)
            self.run_case(BIN / "osiris-1D.e", directory, [], "Osiris run completed normally")
            rows = (directory / "HIST" / "fld_ene").read_text().splitlines()[2:]
            self.assertEqual(len(rows), 2 * cells + 1)
            errors.append(max(abs(float(row.split()[6]) - 2 * math.cos(math.pi * n * dt / 4)**2)
                              for n, row in enumerate(rows)))
        self.assertGreater(errors[1], 0)
        self.assertAlmostEqual(errors[0] / errors[1], 4, delta=0.2)

    def test_valid_input(self):
        (self.directory / "input").write_bytes((DECKS / "base-1d").read_bytes())
        self.run_case(BIN / "osiris-1D.e", self.directory, ["-t", "input"],
                      "Input file reads ok!")

    def test_wave_sensitivity(self):
        deck = (DECKS / "wave-1d").read_text()

        def history(a, h):
            directory = self.directory / f"{a}-{h}"
            directory.mkdir()
            case = deck.replace('= "sin(', f'= "{a}*sin(')
            case = case.replace("dt = 0.125", f"dt = {h}")
            (directory / "os-stdin").write_text(case)
            self.run_case(BIN / "osiris-1D.e", directory, [], "Osiris run completed normally")
            rows = (directory / "HIST" / "fld_ene").read_text().splitlines()[2:]
            values = []
            for n, row in enumerate(rows):
                columns = row.split()
                self.assertEqual(int(columns[0]), n)
                energies = float(columns[6]), float(columns[4])
                for actual, expected in zip(energies, wave_energy(n, a, h)):
                    self.assertAlmostEqual(actual, expected.value, delta=3e-5)
                values.append(energies)
            return values

        # Use the same iteration on both sides even when the end times differ.
        da, dh = 0.125, 1 / 2048
        for amplitude, dt, steps in ((1.5, 0.125, (0, 8, 16, 24)),
                                     (-0.75, 0.1875, (5, 11, 26, 38))):
            a_plus, a_minus = history(amplitude + da, dt), history(amplitude - da, dt)
            h_plus, h_minus = history(amplitude, dt + dh), history(amplitude, dt - dh)
            for n in steps:
                for i, energy in enumerate(wave_energy(n, amplitude, dt)):
                    with self.subTest(amplitude=amplitude, step=n, field=("E2", "B3")[i]):
                        d_amp = (a_plus[n][i] - a_minus[n][i]) / (2 * da)
                        d_dt = (h_plus[n][i] - h_minus[n][i]) / (2 * dh)
                        self.assertAlmostEqual(energy.d_amplitude, d_amp, delta=1e-4)
                        self.assertAlmostEqual(energy.d_dt, d_dt, delta=0.01)

    def test_wave_sensitivity_limits(self):
        for field in wave_energy(32, amplitude=0.0, dt=0.25):
            self.assertEqual(field, (0.0, 0.0, 0.0))
        for args in ((-1, 1, 0.125), (1, 1, 0), (1, 1, 0.251),
                     (8, math.nan, 0.125), (8, 1e154, 0.125), (8, 1e200, 0.125)):
            with self.subTest(args=args), self.assertRaises(ValueError):
                wave_energy(*args)

    def test_negative_density(self):
        deck = (DECKS / "base-1d").read_text()
        (self.directory / "invalid").write_text("simulation\n{\n n0 = -1.0,\n}\n" + deck)
        self.run_case(BIN / "osiris-1D.e", self.directory, ["-t", "invalid"],
                      "Invalid value for n0", expect_success=False)

    def test_missing_input(self):
        self.run_case(BIN / "osiris-1D.e", self.directory, ["-t", "missing"],
                      "Unable to read input file", expect_success=False)

    def test_zero_time_step(self):
        deck = (DECKS / "base-1d").read_text()
        invalid, count = re.subn(r"(?m)^\s*dt\s*=[^,\n]+", "  dt = 0.0", deck)
        self.assertEqual(count, 1)
        (self.directory / "invalid").write_text(invalid)
        self.run_case(BIN / "osiris-1D.e", self.directory, ["-t", "invalid"],
                      "Error: dt = 0.0", expect_success=False)

    def test_invalid_physics_inputs(self):
        deck = (DECKS / "base-1d").read_text()
        cases = [
            ('ext_fld = "none"', 'type_init_e(1) = "bad"', "Invalid value for the type_init_e"),
            ('interpolation = "linear"', 'interpolation = "bad"', "invalid interpolation"),
            ("num_par_x(1:1) = 2", "num_par_x(1:1) = 0", "Number of particles per cell"),
            ('type="5pass"', 'type="bad"', "Invalid smooth type"),
        ]
        for original, replacement, message in cases:
            with self.subTest(setting=replacement):
                self.assertIn(original, deck)
                (self.directory / "invalid").write_text(deck.replace(original, replacement, 1))
                self.run_case(BIN / "osiris-1D.e", self.directory, ["-t", "invalid"],
                              message, expect_success=False)

    def test_extra_arguments(self):
        self.run_case(BIN / "osiris-1D.e", self.directory, ["first", "second"],
                      "Only one input file may be specified", expect_success=False)


if __name__ == "__main__":
    unittest.main(verbosity=2)
