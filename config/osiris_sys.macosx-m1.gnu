##########################################################################################
# System specific configuration for OSIRIS
#   System:    macOS on Apple silicon
#   Compilers: Open MPI with GNU Fortran and Apple Clang
##########################################################################################

##########################################################################################
# OSIRIS configuration
# DISABLE_QED = 1
# DISABLE_QEDCYL = 1
# DISABLE_PGC = 1
# DISABLE_SHEAR = 1
# DISABLE_TILES = 1
# DISABLE_RAD = 1
# DISABLE_RADCYL = 1
# DISABLE_XXFEL = 1
# DISABLE_NEUTRAL_SPIN = 1
# DISABLE_GR = 1
# DISABLE_CYLMODES = 1
# DISABLE_OVERDENSE = 1
# DISABLE_OVERDENSE_CYL = 1

# Set the following to a system optimized timer, or leave commented to use a default one
TIMER = __MACH_TIMER__

# PRECISION
# PRECISION = SINGLE
PRECISION = DOUBLE

# Homebrew sets HOMEBREW_PREFIX through brew shellenv.
# Override OPENMPI_ROOT or H5_ROOT for installations outside Homebrew.
ifndef HOMEBREW_PREFIX
  HOMEBREW_PREFIX := $(shell brew --prefix)
endif
OPENMPI_ROOT ?= $(HOMEBREW_PREFIX)/opt/open-mpi
H5_ROOT ?= $(HOMEBREW_PREFIX)/opt/hdf5

##########################################################################################
# Open MPI compiler wrappers supply the MPI include and link flags.

F90 = $(OPENMPI_ROOT)/bin/mpifort
F03 = $(F90)
cc = $(OPENMPI_ROOT)/bin/mpicc
CC = $(cc)
FPP = $(cc) -C -E -x assembler-with-cpp -D__HAS_MPI_IN_PLACE__

##########################################################################################
# Fortran flags

# External name mangling
UNDERSCORE = FORTRANSINGLEUNDERSCORE

# Flag to enable compilation of .f03 files (not needed for gfortran)
# F03_EXTENSION_FLAG =

# ------------------------------- Compilation Targets ------------------------------------

# -fno-range-check is required because of the random module.
# gfortran has a bug that considers -2147483648 to be outside the valid
# int32 range

# -pipe makes gfortran use pipes for internal process communication (instead of files)
#       which speeds up the ocmpilation process significantly

# -ffree-line-length-none removes all constraints on line size

F90FLAGS_all = -pipe -ffree-line-length-none -fno-range-check

# OpenMP Support
F90FLAGS_all += -fopenmp
FPP += -D_OPENMP

# Production

F90FLAGS_production = $(F90FLAGS_all) -O2 -mcpu=native

# Debug

# -std=f95 is too picky

F90FLAGS_debug      = $(F90FLAGS_all) -g -Og -fbacktrace -fbounds-check \
                      -Wall -fimplicit-none -pedantic \
                      -Wimplicit-interface -Wconversion  -Wsurprising \
                      -Wunderflow # -ffpe-trap=invalid,zero,overflow

#-ffpe-trap=underflow,denormal is usually too picky. For example, it may raise an exception when
# converting double precision values to single precision for diagnostics output if the
# value is outside of valid single precision range (e.g. 1e-40). It may also raise
# an exception if a wave amplitude gets very low in a PML region. Note that in these
# situations the value is (correctly) rounded to 0.

# Profile with Shark
F90FLAGS_profile    = -g $(F90FLAGS_production)


##########################################################################################
# C flags

CFLAGS_production = -O2 -mcpu=native -std=c99

CFLAGS_debug      = -Og -g -Wall -pedantic -mcpu=native -std=c99
#-fsanitize=address

CFLAGS_profile    = -g $(CFLAGS_production)

##########################################################################################
# Libraries

H5_FCOMPILEFLAGS = -I$(H5_ROOT)/include
H5_FLINKFLAGS    = -L$(H5_ROOT)/lib -lhdf5_fortran -lhdf5 -lz -lm

# FFTW_ROOT = $(FFTW_DIR)
# FFTW_FCOMPILEFLAGS = -I$(FFTW_ROOT)/include
# # # flags for single precision
# # FFTW_FLINKFLAGS = -L$(FFTW_ROOT)/lib -lfftw3f
# # flags for double precision
# FFTW_FLINKFLAGS = -L$(FFTW_ROOT)/lib -lfftw3

# ENABLE_PY_UTIL = 1
# CONDA_ROOT = /Users/kmill/anaconda3
# PY_FCOMPILEFLAGS = -I$(CONDA_ROOT)/include/python3.9
# PY_FLINKFLAGS = -L$(CONDA_ROOT)/lib -lpython3.9 -Wl,-rpath,$(CONDA_ROOT)/lib

CP_OP = ditto

# H5_HAVE_PARALLEL = 1
