"""Measure accumulated position error of a plane laser pulse in 2D vacuum."""

import math
import os
from pathlib import Path
import subprocess
import tempfile

from charge import read_grid


# Lengths are in carrier wavelengths, times in optical periods, c = 1.
# The initial electric field splits into two pulses. Measure the right one
# after separation, before either pulse reaches the periodic boundary.
DISTANCES = (6, 9, 12, 15, 18)


def pulse_deck(solver, cells):
    if solver not in ("yee", "dual") or cells < 12:
        raise ValueError("Use yee or dual and at least 12 cells per wavelength")
    custom = "" if solver == "yee" else """emf_solver
{
  type = "dual",
  solver_ord = 2,
  n_coef = 16,
  weight_n = 10,
  weight_w = 0.3,
}
"""
    return f"""simulation
{{
  file_format = "zdf",
}}
node_conf
{{
  node_number(1:2) = 1, 1,
  if_periodic(1:2) = .true., .true.,
}}
grid
{{
  nx_p(1:2) = {48 * cells}, 8,
}}
time_step
{{
  dt = {0.6 / cells:.17g},
  ndump = {5 * cells},
}}
space
{{
  xmin(1:2) = 0.0, 0.0,
  xmax(1:2) = 48.0, 2.0,
}}
time
{{
  tmin = 0.0,
  tmax = {18 + 0.15 / cells:.17g},
}}
el_mag_fld
{{
  solver = "{'yee' if solver == 'yee' else 'custom'}",
  type_init_e(2) = "math func",
  init_e_mfunc(2) = "cos(6.283185307179586*(x1-24))*exp(-0.34657359027997265*(x1-24)^2)",
}}
emf_bound
{{
}}
{custom}diag_emf
{{
  ndump_fac = 1,
  reports = "e2",
}}
particles
{{
  num_species = 0,
}}
"""


def lag_history(directory, cells):
    """Return exact minus measured distance in wavelengths at each sample."""
    nx = 48 * cells
    errors = []
    for distance in DISTANCES:
        path = directory / "MS/FLD/e2" / f"e2-{distance // 3:06d}.zdf"
        grid = read_grid(path, (nx, 8))
        # Every row has the same plane wave. E2 is at the x1 cell centre.
        weights = [v * v for v in grid[nx // 2:nx]]
        total = sum(weights)
        if not math.isfinite(total) or total <= 0:
            raise ValueError(f"Invalid pulse intensity at {path}")
        centre = sum((i + 0.5) * w for i, w in enumerate(weights)) / (cells * total)
        errors.append(distance - centre)
    return errors


def measure_pulse(binary, solver, cells):
    """Return the position errors and the time OSIRIS spent in its main loop."""
    env = os.environ.copy()
    for key in ("OSIRIS_WDIR", "OSIRIS_TEST", "OSIRIS_RESTART"):
        env.pop(key, None)
    env["OMP_NUM_THREADS"] = "1"
    with tempfile.TemporaryDirectory(prefix="osiris-pulse-") as tmp:
        directory = Path(tmp)
        (directory / "os-stdin").write_text(pulse_deck(solver, cells))
        result = subprocess.run([str(Path(binary).resolve())], cwd=tmp, env=env,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                universal_newlines=True, timeout=300)
        if result.returncode or "Osiris run completed normally" not in result.stdout:
            raise RuntimeError(f"{solver} at {cells} cells failed\n{result.stdout[-1200:]}")
        timings = (directory / "TIMINGS/timings-final").read_text().splitlines()
        for line in timings:
            fields = line.split()
            if len(fields) == 2 and fields[0] == "loop":
                return lag_history(directory, cells), float(fields[1])
        raise ValueError("Missing loop time in timings-final")
