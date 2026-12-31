# Find a scaling relation

Build the 1D program. Run the following command from the build directory.
Use `--binary PATH` to select another 1D program.

```sh
python3 tests/discovery.py
```

The script runs `wave-1d` with initial electric field amplitudes A of 0.5 and 1.
For each amplitude, it uses 16, 32 and 64 cells. The cell width is dx = 8 / cells.
The time step is always dx / 2.

At each time from 0 to 8, the script compares the electric energy in `HIST/fld_ene`
with `2 * A^2 * cos(pi * t / 4)^2`. It takes the largest absolute difference in each run.
It fits `C * A^p * dx^q` to these six values. It tries all integer powers from 0 to 4
for both p and q. It selects the powers and coefficient that give the smallest sum
of squared differences between the logarithms of measured and predicted errors.

The script then checks two new cases, A = 2 with 128 cells and A = 0.75 with 256 cells.
It fails if either prediction differs from the measured error by more than 5%.
The fit describes this wave and time step ratio. It cannot separate errors from the
time step and the cell width.

Run `python3 tests/run.py OsirisTests.test_wave_error_scaling` to check two
other grids at A = 1.25. The prediction is within 5% for 96 cells. It differs
by more than 5% for seven cells. The test uses the step number times dt
for the exact solution because the history records time to eight significant digits.
