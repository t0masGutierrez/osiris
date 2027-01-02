# Experimental 3D smoothing on Apple silicon

From the repository root, run the following commands.

```sh
./configure -s macosx-m1.gnu -d 3 -t production -x ""
make METAL=1 PRECISION=SINGLE
python3 tests/metal/check.py
```

Set `OSIRIS_METAL=1` when running this build to request GPU smoothing.
The default uses the CPU. The program falls back to the CPU if Metal fails.
The check requires actual GPU execution. It compares all three current
components with the CPU and times both paths. Small grids can be slower
on the GPU because each call transfers data. This option only changes
3D smoothing in single precision.

The check uses six filter settings. It compares each first step with
independent periodic binomial averages of the unfiltered current.
It compares all four steps with CPU results. The absolute tolerance
is 0.000002.

Use this command to time a larger grid with 96 cells per axis.

```sh
python3 tests/metal/check.py --deck tests/metal/large-3d --runs 5
```

The larger case disables field output for timing. The numerical checks
still use the small grid. Compare total run time as well as smoothing time.

The filter keeps one pair of shared buffers between calls. The pair can
retain twice the largest grid size in bytes until the process ends.
Each call waits for completion before it returns data to the CPU.
To check equal, larger and smaller grids in one process, run these commands.

```sh
clang -fobjc-arc -O2 -framework Foundation -framework Metal \
  tests/metal/reuse.c source/vdf/os-vdf-metal.m -o bin/check-reuse
OSIRIS_METAL=1 bin/check-reuse
```

## Standalone 3D particle position test

On Apple silicon with macOS 15 or later, run these commands from the repository root.

```sh
mkdir -p bin
gfortran -O2 -mcpu=native -c tests/metal/position_reference.f90 -o bin/position_reference.o
clang -O2 -fobjc-arc -framework Metal -framework Foundation tests/metal/particles.m \
  bin/position_reference.o -o bin/check-positions
bin/check-positions
```

This experiment compares a single position update for 524,288 synthetic particles
with the single precision Fortran equations from `advance_deposit_3d`.
It checks every coordinate bit and each cell shift. It includes the two
half-cell limits. The GPU and CPU must use the same rounding for multiply
and add operations. The program returns an error if any value differs.

The test uses shared buffers. It includes GPU submission and the wait for
completion. It excludes allocation, data transfer from an OSIRIS run, field
interpolation, momentum updates and current deposition. It does not change
the simulation or enable GPU particle movement in OSIRIS.
