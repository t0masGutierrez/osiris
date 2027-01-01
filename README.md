# OSIRIS

OSIRIS is a particle-in-cell simulation code. These instructions use GNU Fortran,
Open MPI, serial HDF5 and Python 3.6 or later. Run the commands from the repository root.

## Ubuntu 24.04

```sh
sudo apt-get update
sudo apt-get install -y make git python3 gfortran libopenmpi-dev openmpi-bin libhdf5-dev pkg-config
./configure -s linux.gnu -d 1 -t production -x ""
```

The Linux configuration uses the MPI compilers on your PATH.
It uses pkg-config to find HDF5. The default precision is single.

## macOS on Apple silicon

Install the Xcode command line tools and Homebrew first.

```sh
brew install gcc open-mpi hdf5 python
./configure -s macosx-m1.gnu -d 1 -t production -x ""
```

The Mac configuration uses Homebrew to find Open MPI and HDF5.
The default precision is double.

## Build and test

Both examples select one spatial dimension. Use `-d 2` or `-d 3` for other dimensions.
The option `-x ""` clears any previous settings file. To keep your settings, omit this option.

```sh
make check-deps
make
make test
```

- `make check-deps` checks Python and compiles small C and Fortran programs to check the libraries.
- `make` builds the selected program, for example `bin/osiris-1D.e`.
- `make test` updates all three test programs and runs the tests in temporary directories.
  The first test run compiles all three programs in separate build directories.
- `make test-rebuild` forces a full rebuild before the tests.

The build compiles Fortran files in order. It recompiles the full set when source files,
headers or build settings change. This prevents incompatible module files from previous builds.
An unchanged build reuses compiled files.

The tests run 1D, 2D and 3D examples with one process and one thread.
They check field energy in a uniform vacuum and the exit codes for valid and invalid inputs.
After `make test`, run `python3 tests/parallel.py` with `mpiexec` on your path.
This check needs two MPI processes and up to two OpenMP threads per process.
It compares 65 energy records from a 1D wave and 50 grids from a 3D electron cloud.
The maximum absolute difference is `2e-6` in simulation units.
The 3D test also stops after step 2, resumes from a checkpoint, and compares the
results through step 4 with an uninterrupted run. Each restart uses the same
number of processes and threads as the first part of the run.

GitHub Actions runs both test scripts on Linux on pushes and pull requests.

## Custom installations

Set `H5_ROOT` to the HDF5 installation directory if discovery fails.
For Open MPI, set `OPENMPI_ROOT` to its installation directory.
Export these variables before the checks and keep them set for the build.
To use double precision on Linux, run `make PRECISION=DOUBLE test`.

## Numerical checks

The tests use normalized units. The 1D cases below have periodic boundaries.

- `wave-1d` starts with a sinusoidal electric field in vacuum.
  The test checks the electric and magnetic energies at 65 times against the
  discrete Yee solution. It accounts for the half-step offset of the magnetic field.
  It also checks the sign and location of the saved field samples.
  A second run doubles the cell count from 32 to 64 and halves the time step.
  The maximum error in electric energy relative to the continuous solution
  must decrease by a factor of 3.8 to 4.2.
- `plasma-1d` starts with cold electrons at rest in a small uniform electric field.
  The test checks the signed field and current against the linear leapfrog
  solution at 17 times. Increasing the density from 1 to 4 must double the
  plasma frequency before the correction for the finite time step.
- `gyro-1d` starts with electrons at a Lorentz factor of 5. Their density
  is 1e-8 to keep the electric field from their current small. The test
  compares both transverse velocity components with the relativistic Boris
  rotation at 16 times. Reversing the field must reverse the rotation.
  A separate check measures the angular frequency at time 2. For time steps
  of 1/16, 1/32 and 1/64, each reduction must decrease the error relative
  to the physical frequency of 1 by a factor of 3.8 to 4.2.
  This tests velocity, not the position of individual particles.
- `charge-1d` moves an electron cloud across the boundary.
  The test checks the total charge and the local continuity equation in all
  32 cells over eight steps. It uses the saved charge density and current
  directly. The absolute tolerance is 0.000002 for the single precision output.
- `charge-3d` tests linear, quadratic, cubic and quartic current deposition.
  The electron cloud moves along all three axes of a periodic 12 by 14 by 16 grid.
  The test checks total charge and the continuity equation in every cell over four steps.
- The 3D smoothing test compares all three current components after the first
  step with independent binomial averages of the unfiltered current.
  It checks each axis separately for Y and Z, then checks equal and unequal
  filter widths on those axes.

For runtime array checks, repeat the configuration command with `-t debug`
and run `make test`. Select `-t production` again for normal use.

## Measure performance

Build the programs first. From the build directory, run the benchmark on macOS or Linux.

```sh
make test
python3 tests/benchmark.py --dim 3 --runs 3
```

The benchmark runs one process with one thread in a new temporary directory for each run.
It reports elapsed time, simulation loop time and peak resident memory in MiB.
The final table lists the five operations with the longest median times.
Their times can overlap. The standard Fortran particle solver includes
`particle momentum` (field interpolation and momentum update) and
`current deposition` in `advance deposit`. The rest includes position
updates and loop overhead. With multiple threads, the two inner timers
measure only thread zero on each process. Other solvers, including the
combined SIMD routines, can leave these timers at zero.

Use `--binary PATH` to measure another executable and `--deck PATH` to use a
self-contained input file. For a comparison, use the same input, precision and
compiler options. Alternate the two programs on an idle machine.

### Compare particle calculations

Build two 3D programs with the same compiler, flags and precision. Use the
standard Fortran solver and native restart files with four-byte record lengths.
Run the following command once per precision. Replace the two paths with
the reference program and the changed program.

```sh
python3 tests/particle_performance.py /path/to/reference /path/to/candidate
```

The command first runs `charge-3d` with all four interpolation orders.
It checks total charge and local charge continuity. For each order, it
requires equal values in 50 grids and identical bytes for positions, cell
indices, momenta and charges at step 4. The two cases use 7,680 and 129 untagged
electrons in their original order. The smaller case checks a partial group. It does not support spin, particle tags
or custom checkpoint layouts. Use `--check-only` to stop here.

The timing run uses `base-3d` with linear interpolation, one process and one
thread. Each program runs once before measurement. The next five pairs
alternate the run order. Use `--pairs N` to change the number of pairs.
A ratio above 1 means the changed program was faster. Check the range
as well as the median. Compare times on an idle machine.

## Select a wave amplitude

Build the 1D program. Run this command from the build directory.

```sh
python3 tests/optimize.py --target 1.5
```

Use `--exe PATH` to select another 1D program. Each trial runs the
`wave-1d` example in a new temporary directory. The script changes the
initial electric field to `A*sin(pi*x1/4)`. It reads the E2 energy at
time 1 from `HIST/fld_ene` and prints the absolute error in normalized units.

In this vacuum example, energy increases with amplitude squared for
nonnegative amplitudes. The script halves the search interval from 0 to 2
until the absolute error is at most 0.0001. It stops with an error if the
target is outside the range or if 20 runs fail to give a match.
For a target of 1.5, expect an amplitude near 1.22357 on this grid.
