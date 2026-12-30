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
