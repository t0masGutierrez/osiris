"""Compare two 3D programs with the same precision on one CPU thread."""

import argparse
import math
import os
from pathlib import Path
from statistics import median
import subprocess
import tempfile
import unittest

from benchmark import measure
from charge import check_charge_output, read_grid
from particle_state import particle_state

DECKS = Path(__file__).resolve().parents[1] / "decks/test"
ORDERS = ("linear", "quadratic", "cubic", "quartic")


def snapshot(binary, order, partial=False):
    deck = (DECKS / "charge-3d").read_text().replace('"linear"', f'"{order}"')
    deck = deck.replace("space\n", "restart { ndump_fac = 4, }\nspace\n")
    shape, count = (12, 14, 16), 7680
    if partial:
        # The three ramps cover 43 x 3 x 1 cells. One particle is left
        # after a full group of 128 particles.
        shape, count = (44, 14, 16), 129
        deck = deck.replace("12, 14, 16", "44, 14, 16")
        deck = deck.replace("3.0, 3.5, 4.0", "11.0, 3.5, 4.0")
        deck = deck.replace("2, 2, 2", "1, 1, 1")
        deck = deck.replace("1.0, 3.0", "0.25, 11.0")
        deck = deck.replace("2.5, 3.5", "0.75, 3.5")
        deck = deck.replace("1.0, 4.0", "3.75, 4.0")
    env = os.environ.copy()
    for key in ("OSIRIS_WDIR", "OSIRIS_TEST", "OSIRIS_RESTART"):
        env.pop(key, None)
    env["OMP_NUM_THREADS"] = "1"
    with tempfile.TemporaryDirectory(prefix="osiris-state-") as tmp:
        directory = Path(tmp)
        (directory / "os-stdin").write_text(deck)
        run = subprocess.run([binary], cwd=directory, env=env, timeout=120,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if run.returncode or "Osiris run completed normally" not in run.stdout:
            raise RuntimeError(run.stdout[-2000:])
        data = {"particle records": particle_state(directory, shape, count)}
        fields = ["DENSITY/electrons/charge/charge-electrons"]
        fields.extend(f"FLD/{k}/{k}" for k in ("e1", "e2", "e3", "b1", "b2", "b3", "j1", "j2", "j3"))
        for field in fields:
            for step in range(5):
                name = f"{field}-{step:06d}.zdf"
                grid = read_grid(directory / "MS" / name, shape)
                if not all(map(math.isfinite, grid)):
                    raise ValueError(f"Nonfinite value in {name}")
                data[name] = grid
        if partial:
            # Each linear ramp has a mean density of one half.
            check_charge_output(unittest.TestCase(), directory / "MS", shape, -129 * (0.25 / 2)**3)
        else:
            check_charge_output(unittest.TestCase(), directory / "MS")
        return data


def compare(reference, candidate, order):
    for name, values in reference.items():
        if candidate[name] != values:
            raise ValueError(f"{order} mismatch in {name}")


def timings(binaries, deck, pairs):
    for exe in binaries:
        measure(exe, deck)
    ratios = []
    for i in range(pairs):
        result = {}
        for k in ((0, 1) if i % 2 == 0 else (1, 0)):
            wall, _, events = measure(binaries[k], deck)
            result[k] = (wall, events["loop"], events["advance deposit"],
                         events["particle momentum"], events["current deposition"])
        if any(not math.isfinite(v) or v <= 0 for row in result.values() for v in row):
            raise ValueError(f"Missing or invalid timing in pair {i + 1}")
        ratios.append([a / b for a, b in zip(result[0], result[1])])
        print(f"Pair {i+1} loop seconds {result[0][1]:.6g} -> {result[1][1]:.6g}", flush=True)
    for label, values in zip(("wall", "loop", "advance deposit", "momentum", "deposition"),
                             zip(*ratios)):
        print(f"{label:16} median {median(values):.4f}x  range {min(values):.4f} to {max(values):.4f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--pairs", type=int, default=5)
    parser.add_argument("--check-only", action="store_true")
    args = parser.parse_args()
    if args.pairs < 1:
        parser.error("--pairs must be positive")
    programs = [args.reference.resolve(), args.candidate.resolve()]
    for order in ORDERS:
        for partial, count in ((False, 7680), (True, 129)):
            reference = snapshot(programs[0], order, partial)
            candidate = snapshot(programs[1], order, partial)
            compare(reference, candidate, f"{order} with {count} particles")
            print(f"{order} {count} particle records and 50 grids match", flush=True)
    if not args.check_only:
        timings(programs, (DECKS / "base-3d").read_bytes(), args.pairs)


if __name__ == "__main__":
    main()
