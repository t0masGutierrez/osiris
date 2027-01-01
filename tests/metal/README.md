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
