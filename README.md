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
GitHub Actions runs the Linux configuration on pushes and pull requests.

## Custom installations

Set `H5_ROOT` to the HDF5 installation directory if discovery fails.
For Open MPI, set `OPENMPI_ROOT` to its installation directory.
Export these variables before the checks and keep them set for the build.
To use double precision on Linux, run `make PRECISION=DOUBLE test`.
