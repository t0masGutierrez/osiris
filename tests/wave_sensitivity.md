# Standing wave sensitivity

From the repository root, run this Python tool without building OSIRIS.

```sh
python3 tests/wave_sensitivity.py --step 8 --amplitude 1 --dt 0.125
```

For the 32 cells in `wave-1d`, the tool gives the E2 and B3 energies and
their derivatives with respect to the initial E2 amplitude and the time step.
It uses the exact discrete Yee solution for one wavelength in a periodic vacuum.
The B3 derivative includes the change in the average of the two half steps.

The step index stays fixed. A change in `dt` also changes the observation
time `step * dt`. Use a positive `dt` of at most 0.25, the cell width.
The calculation applies only to this wave. It does not differentiate the
OSIRIS program or particle motion.

After a 1D build, run `python3 tests/run.py OsirisTests.test_wave_sensitivity`.
The test uses four OSIRIS runs per case to calculate both derivatives by
centered differences. It checks a positive amplitude (1.5 at dt = 0.125)
and a negative amplitude (−0.75 at dt = 0.1875).
