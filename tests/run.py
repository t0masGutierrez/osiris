"""Run the OSIRIS examples and check input handling on one process."""

import os
from pathlib import Path
import subprocess
import tempfile
import unittest


BIN = Path.cwd() / "bin"
DECKS = Path(__file__).resolve().parents[1] / "decks" / "test"


class OsirisTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory(prefix="osiris-")
        self.addCleanup(temp.cleanup)
        self.directory = Path(temp.name)

    def run_case(self, exe, directory, arguments, expected_text):
        env = os.environ.copy()
        for key in ("OSIRIS_WDIR", "OSIRIS_TEST", "OSIRIS_RESTART"):
            env.pop(key, None)
        env["OMP_NUM_THREADS"] = "1"
        result = subprocess.run(
            [str(exe), *arguments], cwd=str(directory), env=env, timeout=300,
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True,
        )
        self.assertEqual(result.returncode, 0, result.stdout)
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

    def test_valid_input(self):
        (self.directory / "input").write_bytes((DECKS / "base-1d").read_bytes())
        self.run_case(BIN / "osiris-1D.e", self.directory, ["-t", "input"],
                      "Input file reads ok!")


if __name__ == "__main__":
    unittest.main(verbosity=2)
