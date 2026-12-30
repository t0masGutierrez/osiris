# Build with the Ubuntu packages for Open MPI and serial HDF5.
PRECISION = DOUBLE
F90 = mpif90
F03 = $(F90)
cc = mpicc
CC = mpicc
FPP = mpicc -ffreestanding -C -E -x assembler-with-cpp -D_OPENMP -D__HAS_MPI_IN_PLACE__
F90FLAGS_all = -pipe -ffree-line-length-none -fno-range-check -fopenmp
F90FLAGS_production = $(F90FLAGS_all) -O1
CFLAGS_production = -O1 -std=gnu99
MPI_FCOMPILEFLAGS =
MPI_FLINKFLAGS =
H5_FCOMPILEFLAGS = $(shell pkg-config --cflags hdf5)
H5_FLINKFLAGS = -lhdf5_fortran $(shell pkg-config --libs hdf5)
FFTW_ROOT =
