"""Refine the OSIRIS standing wave until its electric energy meets a tolerance."""

import argparse
import math
from pathlib import Path
import os
import subprocess
import tempfile

DECKS = Path(__file__).resolve().parents[1] / "decks/test"


def energies(binary, cells):
    env = {k: v for k, v in os.environ.items() if k not in
           ("OSIRIS_WDIR", "OSIRIS_TEST", "OSIRIS_RESTART")}
    env["OMP_NUM_THREADS"] = "1"
    with tempfile.TemporaryDirectory(prefix="osiris-refine-") as tmp:
        directory = Path(tmp)
        deck = (DECKS / "wave-1d").read_text()
        deck = deck.replace("nx_p(1) = 32", f"nx_p(1) = {cells}")
        deck = deck.replace("dt = 0.125", f"dt = {4 / cells}")
        (directory / "os-stdin").write_text(deck)
        run = subprocess.run([str(binary)], cwd=tmp, env=env, timeout=300,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                             universal_newlines=True)
        if run.returncode or "Osiris run completed normally" not in run.stdout:
            raise RuntimeError(run.stdout[-1000:])
        lines = (directory / "HIST/fld_ene").read_text().splitlines()[2:]
        values = [float(row.split()[6]) for row in lines]
        if len(values) != 2 * cells + 1 or not all(map(math.isfinite, values)):
            raise ValueError("Incomplete or invalid energy history")
        return values


def refine(binary, tolerance, max_cells):
    coarse = energies(binary, 16)
    cells = 32
    print("Cells    Time step    Estimated error    Exact error")
    while cells <= max_cells:
        fine = energies(binary, cells)
        # For second order convergence the coarse error is four times
        # the fine error. Compare only times present on both grids.
        estimate = max(abs(a-b) for a, b in zip(coarse, fine[::2])) / 3
        exact = max(abs(value - 2 * math.cos(math.pi * i / cells)**2)
                    for i, value in enumerate(fine))
        print(f"{cells:5} {4/cells:12.6g} {estimate:18.7g} {exact:14.7g}")
        if max(estimate, exact) <= tolerance:
            return cells
        cells *= 2
        coarse = fine
    return None


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=Path("bin/osiris-1D.e"))
    parser.add_argument("--tolerance", type=float, default=0.002)
    parser.add_argument("--max-cells", type=int, default=512)
    args = parser.parse_args()
    if not math.isfinite(args.tolerance) or args.tolerance <= 0 or args.max_cells < 32:
        parser.error("Use a finite positive tolerance and at least 32 cells")
    chosen = refine(args.binary.resolve(), args.tolerance, args.max_cells)
    if chosen is None:
        raise SystemExit("No grid met the requested tolerance")
    print(f"First passing grid has {chosen} cells")
