"""Find a standing wave amplitude that gives the requested E2 energy at t = 1."""

import argparse
import math
import os
from pathlib import Path
import subprocess
import tempfile


DECK = Path(__file__).resolve().parents[1] / "decks" / "test" / "wave-1d"
TOLERANCE = 0.0001


def measure(executable, amplitude):
    deck = DECK.read_text()
    start = 'init_e_mfunc(2) = "'
    if deck.count(start) != 1:
        raise ValueError("Expected one E2 initialization in wave-1d")
    case = deck.replace(start, f'{start}{amplitude}*')
    env = dict(os.environ, OMP_NUM_THREADS="1")
    for key in ("OSIRIS_WDIR", "OSIRIS_TEST", "OSIRIS_RESTART"):
        env.pop(key, None)
    with tempfile.TemporaryDirectory(prefix="wave-") as directory:
        path = Path(directory)
        (path / "os-stdin").write_text(case)
        run = subprocess.run(
            [str(executable.resolve())], cwd=directory, env=env, timeout=60,
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True,
        )
        if run.returncode or "Osiris run completed normally" not in run.stdout:
            raise RuntimeError(run.stdout)
        rows = (path / "HIST" / "fld_ene").read_text().splitlines()[2:]
        for row in rows:
            step, time, _, _, _, _, energy, _ = map(float, row.split())
            if step == 8 and time == 1 and math.isfinite(energy) and energy >= 0:
                return energy
        raise ValueError("Missing or invalid E2 energy at step 8, t = 1")


def search(target, evaluate):
    """Bisect the interval [0, 2] for this monotone vacuum response."""
    if not math.isfinite(target) or target < 0:
        raise ValueError("Target energy must be finite and nonnegative")
    low, high = 0.0, 2.0
    if target == 0:
        energy = evaluate(low)
        if energy > TOLERANCE:
            raise RuntimeError("Unexpected energy at zero amplitude")
        return low, energy
    maximum = evaluate(high)
    if target > maximum:
        raise ValueError("Target exceeds the energy at amplitude 2")
    if maximum - target <= TOLERANCE:
        return high, maximum
    for _ in range(19):
        amplitude = (low + high) / 2
        energy = evaluate(amplitude)
        if abs(energy - target) <= TOLERANCE:
            return amplitude, energy
        if energy > target:
            high = amplitude
        else:
            low = amplitude
    raise RuntimeError("No match after 20 runs")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=Path("bin/osiris-1D.e"))
    parser.add_argument("--target", type=float, default=1.5)
    args = parser.parse_args()

    def trial(amplitude):
        energy = measure(args.exe, amplitude)
        print(f"{amplitude:.9f}  {energy:.9f}  {abs(energy - args.target):.9f}")
        return energy

    print("amplitude    E2 energy    absolute error")
    try:
        amplitude, energy = search(args.target, trial)
    except (OSError, ValueError, RuntimeError, subprocess.TimeoutExpired) as error:
        parser.error(str(error))
    print(f"Selected amplitude {amplitude} for E2 energy {energy:.9f}")


if __name__ == "__main__":
    main()
