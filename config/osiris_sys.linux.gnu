# Linux with GNU Fortran and the MPI compiler wrappers.
PRECISION = SINGLE
UNDERSCORE = FORTRANSINGLEUNDERSCORE

# Use the wrappers on PATH unless an MPI installation directory was given.
MPI_ROOT ?= $(or $(OPENMPI_ROOT),$(MPICH_HOME))
MPI_BIN = $(if $(MPI_ROOT),$(MPI_ROOT)/bin/)
F90 = $(MPI_BIN)mpifort
F03 = $(F90)
cc = $(MPI_BIN)mpicc
CC = $(cc)

# Keep Fortran comments. Do not insert the system C header stdc-predef.h.
FPP = $(cc) -ffreestanding -C -E -x assembler-with-cpp -D__HAS_MPI_IN_PLACE__ -D_OPENMP

# The random number generator needs -fno-range-check for the minimum int32 value.
F90FLAGS_all = -pipe -ffree-line-length-none -fno-range-check -fopenmp
F90FLAGS_production = $(F90FLAGS_all) -O2
F90FLAGS_debug = $(F90FLAGS_all) -g -Og -fbacktrace -fbounds-check \
                 -Wall -fimplicit-none -pedantic -Wimplicit-interface \
                 -Wconversion -Wsurprising -Wunderflow -ffpe-trap=invalid,zero,overflow
F90FLAGS_profile = -g $(F90FLAGS_production)

CFLAGS_production = -O2 -std=gnu99
CFLAGS_debug = -Og -g -Wall -pedantic -std=gnu99
CFLAGS_profile = -g $(CFLAGS_production)

# Ubuntu provides hdf5.pc with the library path but omits the Fortran library.
# Read pkg-config once per build. Keep H5_ROOT available for local overrides.
PKG_CONFIG ?= pkg-config
H5_CFLAGS := $(shell $(PKG_CONFIG) --cflags hdf5 2>/dev/null)
H5_LIBS := $(shell $(PKG_CONFIG) --libs hdf5 2>/dev/null)
H5_FCOMPILEFLAGS = $(if $(H5_ROOT),-I$(H5_ROOT)/include,$(H5_CFLAGS))
H5_FLINKFLAGS = $(if $(H5_ROOT),-L$(H5_ROOT)/lib -lhdf5_fortran -lhdf5 -lz -lm,\
                $(if $(H5_LIBS),-lhdf5_fortran $(H5_LIBS),\
                $(error Install pkg-config and the HDF5 development files or set H5_ROOT)))

# To build without HDF5, clear both H5_FCOMPILEFLAGS and H5_FLINKFLAGS.
# Set H5_HAVE_PARALLEL = 1 only for a parallel HDF5 installation.

# Set FFTW_ROOT to enable FFTW. Select the library for the simulation precision.
FFTW_FCOMPILEFLAGS = -I$(FFTW_ROOT)/include
FFTW_FLINKFLAGS = -L$(FFTW_ROOT)/lib $(if $(filter SINGLE,$(PRECISION)),-lfftw3f,-lfftw3)
