# Measure the position error of a laser pulse

Build the 2D program and run this command from the build directory.

```sh
python3 tests/accuracy.py --max-error 0.01 --cells 16 24 32 --runs 3
```

The command compares Yee with the custom dual solver on one process and
one thread. Each candidate uses the same physical problem. The limit is
the maximum absolute error in wavelengths at **all** five saved times and
across **all** repeats. The table shows the median signed errors and the
worst absolute error. A positive error means the pulse is behind.
The tool selects the lowest median OSIRIS loop time among passing settings.
It returns status 1 if no setting passes. Use an idle machine for timing.

The periodic box spans 48 wavelengths by 2 wavelengths. The second
direction has eight cells. For N longitudinal cells per wavelength,
the time step is 0.6/N optical periods. An initial cosine with a Gaussian
envelope and zero magnetic field splits into two counterpropagating pulses.
The intensity width at half height is two wavelengths. The right pulse
starts at x = 24. Its exact centre in vacuum is x = 24 + t.
The tool measures the centre of the squared transverse electric field on
one row of the right half at 6, 9, 12, 15 and 18 optical periods.
This excludes the initial overlap and the periodic boundary crossing.

The recommendation applies only to this test. It does not establish
accuracy in plasma, for oblique waves, or for a different propagation time.
The reported time excludes startup and includes field output. The saved
grid has single precision even when the solver uses double precision.
