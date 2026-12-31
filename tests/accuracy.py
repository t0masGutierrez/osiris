"""Choose a solver and grid by measuring a 2D vacuum pulse on this machine."""

import argparse
import math
from pathlib import Path
from statistics import median
import sys

from pulse import DISTANCES, measure_pulse


def compare(binary, solvers, grids, runs, limit):
    """Require every sampled position in every repeat to meet the limit."""
    print("Signed position error in wavelengths (positive means behind)")
    print("Solver  Cells  " + "".join(f"{x:>10}" for x in DISTANCES) +
          "    Worst    Loop (s)  Meets limit")
    best = None
    for solver in solvers:
        for cells in grids:
            results = [measure_pulse(binary, solver, cells) for _ in range(runs)]
            histories, times = zip(*results)
            if any(not math.isfinite(t) or t <= 0 for t in times):
                raise ValueError("OSIRIS reported an invalid loop time")
            elapsed = median(times)
            worst = max(abs(x) for row in histories for x in row)
            passed = worst <= limit
            if passed and (best is None or elapsed < best[0]):
                best = elapsed, solver, cells
            samples = "".join(f"{median(col):10.3g}" for col in zip(*histories))
            print(f"{solver:7} {cells:5}  {samples} {worst:9.3g} {elapsed:10.5g}  "
                  f"{'yes' if passed else 'no'}", flush=True)
    return best


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-error", type=float, required=True,
                        help="Maximum absolute position error in wavelengths")
    parser.add_argument("--cells", type=int, nargs="+", default=[16, 24, 32],
                        help="Longitudinal cells per wavelength (at least 12)")
    parser.add_argument("--solvers", nargs="+", choices=("yee", "dual"),
                        default=["yee", "dual"])
    parser.add_argument("--runs", type=int, default=3, help="Runs per setting")
    parser.add_argument("--binary", type=Path, default=Path("bin/osiris-2D.e"))
    args = parser.parse_args()
    if not math.isfinite(args.max_error) or args.max_error <= 0:
        parser.error("--max-error must be positive and finite")
    if min(args.cells) < 12 or args.runs < 1:
        parser.error("Use at least 12 cells per wavelength and at least one run")
    if not args.binary.is_file():
        parser.error(f"Cannot find {args.binary}. Build the 2D program first.")
    best = compare(args.binary, args.solvers, args.cells, args.runs, args.max_error)
    if best is None:
        print("No tested setting met the limit.", file=sys.stderr)
        return 1
    elapsed, solver, cells = best
    print(f"Fastest passing setting for this pulse: {solver}, {cells} cells per "
          f"wavelength, dt = {0.6 / cells:.8g} periods, median loop {elapsed:.5g} s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
