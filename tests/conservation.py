"""Check Gauss's law reports and the current sum for two particle species."""

import math
import os
from pathlib import Path
import re
import subprocess
import tempfile
import unittest

from charge import read_grid

DECKS = Path(__file__).resolve().parents[1] / "decks/test"
BIN = Path.cwd() / "bin"


class ConservationTests(unittest.TestCase):
    def simulate(self, deck, dim=1, threads=1):
        temp = tempfile.TemporaryDirectory(prefix="osiris-conservation-")
        self.addCleanup(temp.cleanup)
        directory = Path(temp.name)
        deck = deck.replace("node_conf\n{", f"node_conf\n{{\n  n_threads = {threads},")
        (directory / "os-stdin").write_text(deck)
        env = os.environ.copy()
        for key in ("OSIRIS_WDIR", "OSIRIS_TEST", "OSIRIS_RESTART"):
            env.pop(key, None)
        env["OMP_NUM_THREADS"] = str(threads)
        result = subprocess.run([BIN / f"osiris-{dim}D.e"], cwd=directory, env=env,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                timeout=120, text=True)
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertIn("Osiris run completed normally", result.stdout)
        if threads > 1:
            self.assertIn(f"{threads} thread(s) per process", result.stdout)
        peaks = re.findall(r"Maximum \|div\(E\) - rho\| =\s*(\S+)", result.stdout)
        return directory / "MS", list(map(float, peaks))

    def test_charge_report(self):
        for dim, shape in [(1, (32,)), (3, (12, 14, 16))]:
            with self.subTest(dim=dim):
                deck = (DECKS / f"charge-{dim}d").read_text()
                report = 'diag_emf\n{\n  ndump_fac = 1, ndump_fac_charge_cons = 2,\n'
                report += '  reports = "chargecons", "div_e",\n}\n'
                if dim == 1:
                    deck = deck.replace("\nparticles", "\n" + report + "particles")
                else:
                    deck = deck[:deck.index("diag_emf")] + report + deck[deck.index("particles"):]
                output, peaks = self.simulate(deck, dim)
                files = sorted((output / "CHARGECONS/chargecons").glob("*.zdf"))
                steps = range(0, 9 if dim == 1 else 5, 2)
                self.assertEqual(len(files), len(steps))
                self.assertEqual(len(peaks), len(steps))
                for step, path, peak in zip(steps, files, peaks):
                    self.assertEqual(path.name, f"chargecons-{step:06d}.zdf")
                    rho = read_grid(output / f"DENSITY/electrons/charge/charge-electrons-{step:06d}.zdf", shape)
                    div = read_grid(output / f"FLD/div_e/div_e-{step:06d}.zdf", shape)
                    residual = read_grid(path, shape)
                    self.assertGreater(peak, 0.1)
                    self.assertAlmostEqual(peak, max(map(abs, residual)), delta=2e-6)
                    for actual, field, charge in zip(residual, div, rho):
                        self.assertAlmostEqual(actual, field - charge, delta=2e-6)

    def test_cylindrical_charge(self):
        deck = (DECKS / "charge-rz").read_text()
        output, peaks = self.simulate(deck, dim=2)
        self.assertEqual(len(peaks), 3)
        for step, peak in enumerate(peaks):
            rho = read_grid(output / f"DENSITY/electrons/charge/charge-electrons-{step:06d}.zdf",
                            (32, 32))
            residual = read_grid(output / f"CHARGECONS/chargecons/chargecons-{step:06d}.zdf",
                                 (32, 32))
            self.assertGreater(peak, 0.5)
            for actual, charge in zip(residual, rho):
                self.assertAlmostEqual(actual, -charge, delta=2e-6)

        # In vacuum E_r = r has divergence 2, including next to the axis.
        vacuum = deck[:deck.index("\nspecies\n")].replace("num_species = 1", "num_species = 0")
        vacuum = vacuum.replace("el_mag_fld\n{", 'el_mag_fld\n{\n  type_init_e(2) = "math func",'
                                '\n  init_e_mfunc(2) = "x2",')
        output, _ = self.simulate(vacuum, dim=2)
        residual = read_grid(output / "CHARGECONS/chargecons/chargecons-000000.zdf", (32, 32))
        for value in residual:
            self.assertAlmostEqual(value, 2.0, delta=2e-6)

    def test_stdout_only(self):
        deck = (DECKS / "uniform-1d").read_text()
        deck = deck.replace("ndump_fac_ene_int = 1", "ndump_fac_charge_cons = 2")
        output, peaks = self.simulate(deck)
        self.assertEqual(peaks, [0.0] * 3)
        self.assertFalse((output / "CHARGECONS").exists())

    def test_threaded_current(self):
        deck = (DECKS / "charge-1d").read_text()
        deck = deck.replace("tmax = 1.0", "tmax = 0.125")
        deck = deck.replace("num_par_x(1) = 4", "num_par_x(1) = 128")
        deck = deck.replace("num_par_max = 256", "num_par_max = 8192")
        deck = deck.replace("num_species = 1", "num_species = 2,\n  low_jay_roundoff = .true.")
        second = deck[deck.index("\nspecies\n"):deck.index("\ndiag_current")]
        second = second.replace("electrons", "second")
        for threads in (1, 2):
            for opposite in (False, True):
                with self.subTest(threads=threads, opposite=opposite):
                    species = second.replace("rqm = -1", "rqm = 1") if opposite else second
                    case = deck.replace("\ndiag_current", species + "\ndiag_current")
                    output, _ = self.simulate(case, threads=threads)
                    current = read_grid(output / "FLD/j1/j1-000001.zdf", (32,))
                    self.assertTrue(all(map(math.isfinite, current)))
                    if opposite:
                        self.assertEqual(max(map(abs, current)), 0.0)
                    else:
                        # Each cloud has integrated charge -1.5 and velocity 1/sqrt(2).
                        self.assertAlmostEqual(sum(current) * 0.25, -3 / math.sqrt(2),
                                               delta=2e-5)


if __name__ == "__main__":
    unittest.main(verbosity=2)
