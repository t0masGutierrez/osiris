"""Find a power law for the maximum electric energy error of a 1D wave."""

import argparse
from itertools import product
import math
import os
from pathlib import Path
from statistics import mean
import subprocess
import tempfile


DECK = Path(__file__).resolve().parents[1] / "decks/test/wave-1d"


def measure(binary, amplitude, cells):
    dt = 4 / cells
    deck = DECK.read_text()
    for old, new in (("nx_p(1) = 32", f"nx_p(1) = {cells}"),
                     ("dt = 0.125", f"dt = {dt}"),
                     ('"sin(', f'"{amplitude}*sin(')):
        if deck.count(old) != 1:
            raise ValueError(f"Expected one occurrence of {old} in {DECK}")
        deck = deck.replace(old, new)

    env = os.environ.copy()
    for key in ("OSIRIS_WDIR", "OSIRIS_TEST", "OSIRIS_RESTART"):
        env.pop(key, None)
    env["OMP_NUM_THREADS"] = "1"
    with tempfile.TemporaryDirectory(prefix="osiris-wave-") as tmp:
        (Path(tmp) / "os-stdin").write_text(deck)
        run = subprocess.run([str(binary)], cwd=tmp, env=env, timeout=300,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                             universal_newlines=True)
        if run.returncode or "Osiris run completed normally" not in run.stdout:
            raise RuntimeError(run.stdout[-2000:])
        rows = (Path(tmp) / "HIST/fld_ene").read_text().splitlines()[2:]

    if len(rows) != 2 * cells + 1:
        raise ValueError("Incomplete wave history")
    errors = []
    for step, row in enumerate(rows):
        n, time, _, _, _, _, energy, _ = map(float, row.split())
        # fld_ene writes time with eight significant digits (G15.8).
        expected_time = step * dt
        if (n != step or not math.isclose(time, expected_time, rel_tol=5e-8)
                or not math.isfinite(energy)):
            raise ValueError(f"Invalid wave history at step {step}")
        exact = 2 * (amplitude * math.cos(math.pi * expected_time / 4)) ** 2
        errors.append(abs(energy - exact))
    if max(errors) == 0:
        raise ValueError("The power law requires a positive error")
    return max(errors)


def fit(samples):
    """Select the integer powers that minimize squared errors in log space."""
    candidates = []
    for p, q in product(range(5), repeat=2):
        offsets = [math.log(error) - p * math.log(a) - q * math.log(dx)
                   for a, dx, error in samples]
        center = mean(offsets)
        score = sum((value - center) ** 2 for value in offsets)
        candidates.append((score, math.exp(center), p, q))
    return min(candidates)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=Path("bin/osiris-1D.e"))
    binary = parser.parse_args().binary.resolve()
    print(f"Program  {binary}")
    samples = []
    for a, cells in product((0.5, 1.0), (16, 32, 64)):
        error = measure(binary, a, cells)
        samples.append((a, 8 / cells, error))
        print(f"Fit    A={a:4g}  cells={cells:3}  measured={error:.8g}")

    _, coefficient, p, q = fit(samples)
    print(f"Maximum electric energy error = {coefficient:.8g} * A^{p} * dx^{q}")
    worst = 0
    for a, cells in ((2.0, 128), (0.75, 256)):
        predicted = coefficient * a ** p * (8 / cells) ** q
        measured = measure(binary, a, cells)
        relative = abs(predicted - measured) / measured
        print(f"Check  A={a:4g}  cells={cells:3}  measured={measured:.8g}  "
              f"predicted={predicted:.8g}  difference={relative:.3%}")
        worst = max(worst, relative)
    if worst > 0.05:
        raise SystemExit("Prediction error exceeds 5%")


if __name__ == "__main__":
    main()
