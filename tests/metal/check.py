"""Compare CPU and Metal smoothing in the same OSIRIS program."""

import argparse
import math
import os
from pathlib import Path
from statistics import median
import subprocess
import sys
import tempfile
from time import perf_counter

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from charge import read_grid
from smoothing import binomial


def run(binary, deck, gpu, check):
    env = dict(os.environ, OSIRIS_METAL=str(int(gpu)), OMP_NUM_THREADS="1")
    for key in ("OSIRIS_WDIR", "OSIRIS_TEST", "OSIRIS_RESTART"):
        env.pop(key, None)
    with tempfile.TemporaryDirectory(prefix="osiris-metal-") as tmp:
        folder = Path(tmp)
        (folder / "os-stdin").write_text(deck)
        start = perf_counter()
        result = subprocess.run([str(binary)], cwd=tmp, env=env, timeout=300,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                universal_newlines=True)
        elapsed = perf_counter() - start
        log = result.stdout
        if result.returncode or "Osiris run completed normally" not in log:
            raise RuntimeError(log)
        marker = "Metal 3D smoothing completed on "
        if (marker in log) != gpu or "Using CPU." in log:
            raise RuntimeError("Unexpected smoothing device or CPU fallback.\n" + log)
        times = {}
        for line in (folder / "TIMINGS/timings-final").read_text().splitlines()[2:]:
            if line.strip():
                name, seconds = line.rsplit(None, 1)
                times[name.strip()] = float(seconds)
        values = []
        if check:
            for step in range(1, 5):
                for j in ("j1", "j2", "j3"):
                    path = folder / "MS" / "FLD" / j / f"{j}-{step:06d}.zdf"
                    values.extend(read_grid(path, (12, 14, 16)))
        return values, (elapsed, times["loop"], times["current smooth"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=Path("bin/osiris-3D.e"))
    parser.add_argument("--runs", type=int, default=3, help="Timed runs per device")
    parser.add_argument("--deck", type=Path, help="Optional 3D input with current smoothing for timing")
    args = parser.parse_args()
    if args.runs < 1:
        parser.error("--runs must be positive")
    binary = args.binary.resolve()
    base = (Path(__file__).resolve().parents[2] / "decks/test/charge-3d").read_text()
    raw, _ = run(binary, base, False, True)
    # Only the first step has the same initial particle trajectories.
    # On later steps, filtered currents change the electric field.
    first = raw[:3 * 12 * 14 * 16]
    if not all(map(math.isfinite, first)) or not any(first):
        raise ValueError("Invalid unfiltered current")
    for orders in ((1, 0, 0), (0, 1, 0), (0, 0, 1), (2, 0, 1), (1, 1, 1), (1, 2, 3)):
        types = ", ".join('"binomial"' if n else '"none"' for n in orders)
        widths = ", ".join(map(str, orders))
        settings = f"smooth\n{{\n  type(1:3) = {types},\n  order(1:3) = {widths},\n}}\n"
        deck = base.replace("diag_current", settings + "diag_current")
        cpu, _ = run(binary, deck, False, True)
        gpu, _ = run(binary, deck, True, True)
        if not all(math.isfinite(x) for x in cpu + gpu):
            raise ValueError("Nonfinite current")
        error = max(abs(a - b) for a, b in zip(cpu, gpu))
        expected = first
        stride = 1
        for size, passes in zip((12, 14, 16), orders):
            for _ in range(passes):
                expected = binomial(expected, stride, size)
            stride *= size
        reference_error = max(abs(a - b) for a, b in zip(expected, gpu))
        print(f"Orders {orders}  {len(cpu)} currents  CPU difference {error:.3g}  "
              f"first step reference difference {reference_error:.3g}")
        if reference_error > 2e-6:
            raise ValueError("Metal differs from the periodic binomial average")
        if error > 2e-6:
            raise ValueError("Current difference exceeds 0.000002")

    if args.deck:
        deck = args.deck.read_text()
    data = {False: [], True: []}
    for i in range(args.runs):
        for gpu in ((True, False) if i % 2 else (False, True)):
            _, times = run(binary, deck, gpu, False)
            data[gpu].append(times)
    print(f"Median of {args.runs} runs per device in seconds")
    print("Device     Wall      Loop      Current smoothing")
    for gpu, label in ((False, "CPU"), (True, "Metal")):
        wall, loop, smooth = map(median, zip(*data[gpu]))
        print(f"{label:7} {wall:9.6f} {loop:9.6f} {smooth:12.6f}")


if __name__ == "__main__":
    main()
