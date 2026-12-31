# Automatic grid selection

Build the 1D program and run `python3 tests/refine.py --tolerance 0.002`.
This experiment refines the whole grid between runs of the periodic standing
wave. It doubles the cell count and halves the time step. It does not change
the grid inside a run.

The error estimate assumes second order convergence. The exact energy
provides a separate check at all saved times. Both maximum absolute errors
must meet the limit in normalized energy units. A 128-cell grid should pass
the example. With `--max-cells 32` the command should exit with status 1.
