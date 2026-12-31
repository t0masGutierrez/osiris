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
