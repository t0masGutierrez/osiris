"""Run the OSIRIS examples and check input handling on one process."""

import io
import math
import os
from contextlib import redirect_stdout
from pathlib import Path
import re
import subprocess
import tempfile
import unittest

from charge import check_charge, check_charge_3d, read_grid
from conservation import ConservationTests  # Include these cases in unittest discovery.
from optimize import measure, search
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

    def test_custom_solver_without_filtering(self):
        # A custom solver with no current filter or correction needs no FFTW.
        for dim in (2, 3):
            with self.subTest(dim=dim):
                directory = self.directory / str(dim)
                directory.mkdir()
                deck = (DECKS / f"base-{dim}d").read_text()
                grid = deck.split("el_mag_fld", 1)[0]
                grid = re.sub(r"tmax\s*=[^,\n]+", "tmax = 0.1", grid)
                (directory / "os-stdin").write_text(
                    grid + 'el_mag_fld { solver = "custom", }\n'
                    'emf_bound {}\n'
                    'emf_solver { type = "standard", }\n'
                    'particles { num_species = 0, }\n'
                )
                output = self.run_case(BIN / f"osiris-{dim}D.e", directory, [],
                                       "Osiris run completed normally")
                self.assertIn("Customized (Fei) solver", output)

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

    def test_cold_plasma_oscillation(self):
        # For cold electrons and immobile ions, dJ/dt = density * E and
        # dE/dt = -J. The small field keeps the electron speeds nonrelativistic.
        deck = (DECKS / "plasma-1d").read_text()
        amplitude, dt = 1e-4, 1 / 32
        for density in (1, 4):
            with self.subTest(density=density):
                directory = self.directory / str(density)
                directory.mkdir()
                case = deck.replace("density = 1.0", f"density = {density}.0")
                (directory / "os-stdin").write_text(case)
                self.run_case(BIN / "osiris-1D.e", directory, [],
                              "Osiris run completed normally")
                # The initial field is at step zero and the initial current
                # is zero half a step earlier. Solve the leapfrog recurrence.
                omega = math.sqrt(density)
                phase = 2 * math.asin(omega * dt / 2)
                scale = amplitude / math.cos(phase / 2)
                for sample in range(17):
                    step = sample * 16
                    electric = scale * math.cos((step + 0.5) * phase)
                    current = scale * omega * math.sin(step * phase)
                    for name, expected in (("e2", electric), ("j2", current)):
                        path = directory / "MS/FLD" / name / f"{name}-{sample:06d}.zdf"
                        for i, value in enumerate(read_grid(path, (16,))):
                            self.assertAlmostEqual(value, expected, delta=amplitude * 2e-5,
                                                   msg=f"{name}, step {step}, cell {i}")

    def test_stationary_electrons_in_strong_field(self):
        # A magnetic field alone cannot move a stationary electron.
        deck = (DECKS / "gyro-1d").read_text().replace("4.898979485566356", "0.0")
        deck = deck.replace("ndump = 16", "ndump = 1").replace("tmax = 8.0", "tmax = 0.03125")
        for solver in ("vay", "cary"):
            for power in (20, 34):
                with self.subTest(solver=solver, power=power):
                    directory = self.directory / f"{solver}-{power}"
                    directory.mkdir()
                    case = deck.replace("init_b0(1) = 5.0", f"init_b0(1) = {2**power}.0")
                    case = case.replace("rqm = -1.0,", f'rqm = -1.0, push_type = "{solver}",')
                    (directory / "os-stdin").write_text(case)
                    self.run_case(BIN / "osiris-1D.e", directory, [], "Osiris run completed normally")
                    for j in ("j2", "j3"):
                        values = read_grid(directory / f"MS/FLD/{j}/{j}-000001.zdf", (16,))
                        self.assertTrue(all(x == 0 for x in values), j)

    def test_relativistic_gyromotion(self):
        # The electrons have the same momentum. Their transverse current
        # divided by their charge density gives their signed velocity.
        deck = (DECKS / "gyro-1d").read_text()
        density, momentum, dt = 1e-8, math.sqrt(24), 1 / 32
        gamma = math.sqrt(1 + momentum**2)
        speed = momentum / gamma
        for field in (5, -5):
            with self.subTest(field=field):
                directory = self.directory / str(field)
                directory.mkdir()
                case = deck.replace("init_b0(1) = 5.0", f"init_b0(1) = {field}.0")
                (directory / "os-stdin").write_text(case)
                self.run_case(BIN / "osiris-1D.e", directory, [],
                              "Osiris run completed normally")
                # The Boris method rotates u2 toward u3 for electrons in
                # positive B1. Current is first deposited after the first push.
                phase = 2 * math.atan(field * dt / (2 * gamma))
                for sample in range(1, 17):
                    step = sample * 16
                    for name, component in (("j2", math.cos), ("j3", math.sin)):
                        expected = speed * component(step * phase)
                        path = directory / "MS/FLD" / name / f"{name}-{sample:06d}.zdf"
                        for i, value in enumerate(read_grid(path, (16,))):
                            self.assertAlmostEqual(-value / density, expected, delta=2e-5,
                                                   msg=f"{name}, step {step}, cell {i}")

    def test_gyro_frequency_convergence(self):
        # The physical angular frequency is B1/gamma = 5/5 = 1.
        # Measure the angle at t = 2, before it reaches pi.
        deck = (DECKS / "gyro-1d").read_text()
        errors = []
        for steps in (32, 64, 128):
            directory = self.directory / str(steps)
            directory.mkdir()
            case = deck.replace("dt = 0.03125", f"dt = {2 / steps}")
            case = case.replace("ndump = 16", f"ndump = {steps}")
            case = case.replace("tmax = 8.0", "tmax = 2.0")
            (directory / "os-stdin").write_text(case)
            self.run_case(BIN / "osiris-1D.e", directory, [],
                          "Osiris run completed normally")
            # The electron charge reverses both current components.
            components = []
            for name in ("j2", "j3"):
                path = directory / "MS/FLD" / name / f"{name}-000001.zdf"
                components.append(-sum(read_grid(path, (16,))))
            omega = math.atan2(components[1], components[0]) / 2
            errors.append(abs(omega - 1))
        self.assertLess(errors[-1], 2.5e-5)
        for coarse, fine in zip(errors, errors[1:]):
            self.assertAlmostEqual(coarse, 4 * fine, delta=0.2 * fine)

    def test_charge_conservation(self):
        check_charge(self)

    def test_wave_refinement(self):
        from refine import refine

        # The discrete wave gives estimated and exact errors of
        # 0.013279 and 0.013255 at 32 cells, then 0.003314 and 0.003326 at 64.
        # Set each limit between the two errors so each check must reject once.
        with redirect_stdout(io.StringIO()):
            self.assertIsNone(refine(BIN / "osiris-1D.e", 0.013266, 32))
            self.assertIsNone(refine(BIN / "osiris-1D.e", 0.00332, 64))
            self.assertEqual(refine(BIN / "osiris-1D.e", 0.002, 256), 128)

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

    def test_wave_design(self):
        def trial(amplitude):
            return measure(BIN / "osiris-1D.e", amplitude)

        # Use the discrete wave frequency to predict the energy independently.
        phase = 16 * math.asin(0.5 * math.sin(math.pi / 32))
        unit = 2 * math.cos(phase)**2
        for expected in (0.0, 1.25, 2.0):
            # Stay just inside the upper bound to allow for rounding.
            target = unit * expected**2 - (0.00005 if expected == 2 else 0)
            with self.subTest(target=target):
                amplitude, energy = search(target, trial)
                self.assertEqual(amplitude, expected)
                self.assertAlmostEqual(energy, unit * amplitude**2, delta=1e-5)
                self.assertAlmostEqual(energy, target, delta=0.0001)

        amplitude, energy = search(1.5, trial)
        self.assertAlmostEqual(energy, 1.5, delta=0.0001)
        self.assertAlmostEqual(unit * amplitude**2, 1.5, delta=0.0001)
        with self.assertRaises(ValueError):
            search(5.0, trial)

    def test_lehe_stability(self):
        # Each grid has 16 cells per axis. In 3D both transverse axes
        # contribute even when dt is smaller than every cell width.
        cases = (
            ((1, 0.25), 0.0375, False),
            ((1, 0.25), 0.015625, True),
            ((1, 4), 0.07, False),  # Keep the longitudinal limit.
            ((4, 4, 4), 0.2, False),
            ((4, 4, 4), 0.175, True),  # Above the Yee limit.
            ((4, 8, 2), 0.122, False),
        )
        for lengths, dt, stable in cases:
            dim = len(lengths)
            with self.subTest(lengths=lengths, dt=dt):
                directory = self.directory / str(dt)
                directory.mkdir()
                xmax = ", ".join(map(str, lengths))
                # Alternate the sign of E1 in each transverse direction.
                field = "*".join(f"sin({16 * math.pi / length}*x{i})"
                                 for i, length in enumerate(lengths[1:], 2))
                (directory / "os-stdin").write_text(
                    f"node_conf {{ node_number(1:{dim}) = {dim}*1, "
                    f"if_periodic(1:{dim}) = {dim}*.true., }}\n"
                    f"grid {{ nx_p(1:{dim}) = {dim}*16, }}\n"
                    f"time_step {{ dt = {dt}, ndump = 1, }}\n"
                    f"space {{ xmin(1:{dim}) = {dim}*0.0, xmax(1:{dim}) = {xmax}, }}\n"
                    f"time {{ tmin = 0.0, tmax = {4 * dt}, }}\n"
                    'el_mag_fld { solver = "lehe", type_init_e(1) = "math func", '
                    f'init_e_mfunc(1) = "{field}", }}\n'
                    "emf_bound {}\n"
                    "diag_emf { ndump_fac_ene_int = 1, }\n"
                    "particles { num_species = 0, }\n"
                )
                expected = ("Osiris run completed normally" if stable else
                            "Lehe solver stability condition violated")
                self.run_case(BIN / f"osiris-{dim}D.e", directory, [], expected,
                              expect_success=stable)

                if stable:
                    # For this mode the first step multiplies E1 by 1 - 2T.
                    transverse = sum((16 * dt / length)**2 for length in lengths[1:])
                    rows = (directory / "HIST" / "fld_ene").read_text().splitlines()[2:]
                    initial, first = (float(row.split()[5]) for row in rows[:2])
                    self.assertGreater(initial, 0)
                    self.assertAlmostEqual(first / initial, (1 - 2 * transverse)**2,
                                           delta=1e-5)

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

    def test_vacuum_pulse(self):
        from pulse import DISTANCES, measure_pulse

        # Compare the measured envelope position with x = ct at each sample.
        # The Yee error is second order. The dual solver targets wave speed.
        binary = BIN / "osiris-2D.e"
        coarse, _ = measure_pulse(binary, "yee", 16)
        fine, _ = measure_pulse(binary, "yee", 32)
        dual, _ = measure_pulse(binary, "dual", 16)
        for distance, a, b, c in zip(DISTANCES, coarse, fine, dual):
            with self.subTest(distance=distance):
                self.assertAlmostEqual(a / distance, 0.01254, delta=0.0001)
                self.assertAlmostEqual(b / distance, 0.00312, delta=0.00005)
                self.assertAlmostEqual(a / b, 4, delta=0.1)
                self.assertLess(abs(c), 0.0001)

    def test_cylindrical_fields(self):
        from cylindrical import check_cylindrical

        check_cylindrical(self, BIN / "osiris-2D.e", DECKS / "cylindrical-2d")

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

    def test_wave_error_scaling(self):
        import discovery

        binary = BIN / "osiris-1D.e"
        samples = [(a, 8 / cells, discovery.measure(binary, a, cells))
                   for a in (0.5, 1.0) for cells in (16, 32, 64)]
        _, coefficient, p, q = discovery.fit(samples)
        self.assertEqual((p, q), (2, 2))

        # At 96 cells the history rounds dt = 1/24. A very coarse grid
        # also tests where the 5% prediction bound stops holding.
        amplitude = 1.25
        for cells, within_bound in ((96, True), (7, False)):
            with self.subTest(cells=cells):
                error = discovery.measure(binary, amplitude, cells)
                predicted = coefficient * amplitude**p * (8 / cells)**q
                self.assertEqual(abs(predicted / error - 1) <= 0.05, within_bound)

    def test_zero_time_step(self):
        deck = (DECKS / "base-1d").read_text()
        invalid, count = re.subn(r"(?m)^\s*dt\s*=[^,\n]+", "  dt = 0.0", deck)
        self.assertEqual(count, 1)
        (self.directory / "invalid").write_text(invalid)
        self.run_case(BIN / "osiris-1D.e", self.directory, ["-t", "invalid"],
                      "Error: dt = 0.0", expect_success=False)

    def test_invalid_time_and_fields(self):
        deck = (DECKS / "uniform-1d").read_text()
        cases = [
            ("dt = 0.125", "dt = -0.125", "dt must be finite and positive"),
            ("dt = 0.125", "dt = NaN", "dt must be finite and positive"),
            ("dt = 0.125", "dt = Infinity", "dt must be finite and positive"),
            ("tmax = 0.5", "tmax = NaN", "time limits must be finite"),
            ("tmin = 0.0", "tmin = -Infinity", "time limits must be finite"),
            ("init_e0(2) = 2.0", "init_e0(2) = NaN", "field parameters must be finite"),
            ("init_b0(1) = 1.0", "init_b0(1) = Infinity", "field parameters must be finite"),
            ("init_b0(1) = 1.0", "ext_b0(1) = NaN", "field parameters must be finite"),
        ]
        for original, replacement, message in cases:
            with self.subTest(setting=replacement):
                self.assertIn(original, deck)
                (self.directory / "invalid").write_text(deck.replace(original, replacement))
                self.run_case(BIN / "osiris-1D.e", self.directory, ["-t", "invalid"],
                              message, expect_success=False)

    def test_smoothing_input_limits(self):
        deck = (DECKS / "base-1d").read_text()
        self.assertIn('type="5pass"', deck)
        digital = 'type="digital", order=2, digital_A=40.0, digital_fc='
        cases = [(digital + value, "Invalid digital filter parameters")
                 for value in ("0.0", "1.0", "-0.1", "NaN", "Infinity")]
        cases.extend([
            ('type="laserkdx", laserkdx_omega0=NaN', "Invalid laserkdx_omega0"),
            (digital.replace("40.0", "NaN") + "0.25", "Invalid digital filter parameters"),
            ('type="custom", order=1, swfj(:,1,1)=1.,-2.,1.', "Invalid custom filter"),
            ('type="custom", order=1, swfj(:,1,1)=1.,NaN,1.', "Invalid custom filter"),
        ])
        for settings, message in cases:
            with self.subTest(settings=settings):
                (self.directory / "invalid").write_text(deck.replace('type="5pass"', settings))
                self.run_case(BIN / "osiris-1D.e", self.directory, ["-t", "invalid"],
                              message, expect_success=False)
        for settings in (digital + "0.25", 'type="custom", order=1, swfj(:,1,1)=1.,2.,1.'):
            with self.subTest(settings=settings):
                (self.directory / "valid").write_text(deck.replace('type="5pass"', settings))
                self.run_case(BIN / "osiris-1D.e", self.directory, ["valid"],
                              "Osiris run completed normally")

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

    def test_laserkdx_axes(self):
        from smoothing import binomial

        source = (DECKS / "charge-3d").read_text().replace("tmax = 0.5", "tmax = 0.125")
        shape = (12, 14, 16)

        def current(axis):
            folder = self.directory / str(axis)
            folder.mkdir()
            smooth = (f'smooth {{ type = "laserkdx", laserkdx_dir = {axis}, '
                      'laserkdx_omega0 = 4.0, }\n') if axis else ""
            (folder / "os-stdin").write_text(source.replace("diag_current", smooth + "diag_current"))
            self.run_case(BIN / "osiris-3D.e", folder, [], "Osiris run completed normally")
            return read_grid(folder / "MS/FLD/j1/j1-000001.zdf", shape)

        raw = current(0)
        # With dx = 0.25 and gamma = 1, the compensation angle is 1 radian.
        scale = 4 / (2 + 2 * math.cos(1))
        for axis, stride in enumerate((1, 12, 12 * 14), start=1):
            with self.subTest(axis=axis):
                first = binomial(raw, stride, shape[axis - 1])
                second = binomial(first, stride, shape[axis - 1])
                for value, a, b in zip(current(axis), first, second):
                    self.assertAlmostEqual(value, a + scale * (a - b), delta=2e-6)

    def test_invalid_laserkdx(self):
        source = (DECKS / "charge-3d").read_text()
        for setting, message in (
            ('type(2) = "laserkdx"', "Set type(1) to laserkdx"),
            ('type(1:2) = "laserkdx", "binomial"', "Cannot combine laserkdx"),
            ('type = "laserkdx", laserkdx_dir = 4', "laserkdx_dir must be between"),
        ):
            with self.subTest(setting=setting):
                smooth = f"smooth {{ {setting}, laserkdx_omega0 = 4.0, }}\n"
                (self.directory / "invalid").write_text(source.replace("diag_current", smooth + "diag_current"))
                self.run_case(BIN / "osiris-3D.e", self.directory, ["-t", "invalid"],
                              message, expect_success=False)

    def test_compensated_order_limit(self):
        source = (DECKS / "charge-3d").read_text()
        smooth = 'smooth { type(3) = "compensated", order(3) = 16, }\n'
        (self.directory / "invalid").write_text(source.replace("diag_current", smooth + "diag_current"))
        self.run_case(BIN / "osiris-3D.e", self.directory, ["-t", "invalid"],
                      "Compensated smoothing order must be", expect_success=False)

    def test_extra_arguments(self):
        self.run_case(BIN / "osiris-1D.e", self.directory, ["first", "second"],
                      "Only one input file may be specified", expect_success=False)


if __name__ == "__main__":
    unittest.main(verbosity=2)
