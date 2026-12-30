# osiris
OSIRIS Particle-In-Cell code

## Run the tests

Use Python 3.6 or later. After configuration, run `make test` from your build directory.
This builds any missing programs in `bin`. After you change the code or build settings,
run `make test-rebuild` to compile all three programs again and run the tests.

The tests run the 1D, 2D and 3D examples in `decks/test` with one process and one thread.
The 1D vacuum test checks the energy of each field component at five times.
They also check that valid input passes and invalid input returns an error.
Each test uses a temporary directory. The test program removes it after the test.

## Test on Ubuntu 24.04

Install the build tools and libraries. Run these commands from the repository root.

```sh
sudo apt-get update
sudo apt-get install -y make git python3 gfortran libopenmpi-dev openmpi-bin libhdf5-dev pkg-config
./configure -s linux.gnu -d 1 -x "$PWD/config/ubuntu-ci.mk"
make test-rebuild
```

GitHub Actions runs the tests on each push and pull request. The Ubuntu build uses
double precision, Open MPI and serial HDF5. It does not use FFTW.
