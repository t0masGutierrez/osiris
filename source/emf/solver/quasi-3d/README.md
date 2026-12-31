# Cylindrical vacuum fields

Run `make -C source/emf/solver/quasi-3d test` with GNU Fortran.
The standalone test checks modes 0, 1 and 2 against cylindrical waves,
reconstruction at a given angle and rejection of an excessive time step.
It compares two resolutions. Second order accuracy gives an error ratio near four.

This experiment evolves vacuum fields only. It has no particle or current
coupling and does not change the simulation options in OSIRIS.
