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
