# VS3DT. make            MPI + OpenMP program (bin/vs3dt)
#        make serial     no MPI library needed  (bin/vs3dt_serial, OpenMP threads only)
#        make debug      run-time checks        (bin/vs3dt_debug)
FC   := $(shell command -v /opt/homebrew/bin/mpif90 || command -v mpif90)
SFC  := $(shell command -v /opt/homebrew/bin/gfortran || command -v gfortran)
ARCH := -mcpu=native
ifneq ($(shell uname -m),arm64)
ARCH := -march=native
endif
# Homebrew gfortran may point at an SDK folder that is not installed; ask Xcode for the real one
ifeq ($(shell uname -s),Darwin)
export SDKROOT := $(or $(SDKROOT),$(shell xcrun --show-sdk-path))
endif
OPT  := -O3 $(ARCH) -fopenmp -ffree-line-length-none -std=f2018 -Wall -Wno-maybe-uninitialized -Wno-compare-reals -Wno-unused-function -Wno-unused-dummy-argument
DBG  := -O0 -g -fcheck=all -ffpe-trap=invalid,zero -fbacktrace -ffree-line-length-none -std=f2018
SRC  := vs3dt_par.F90 vs3dt_data.f90 vs3dt_soil.f90 vs3dt_vor.f90 vs3dt_linsol.f90 vs3dt_input.f90 vs3dt_surf.f90 vs3dt_flow.f90 vs3dt_tran.f90 vs3dt_qual.f90 vs3dt_out.f90 vs3dt_main.f90
SRCS := $(addprefix src/,$(SRC))

all: bin/vs3dt
serial: bin/vs3dt_serial
debug: bin/vs3dt_debug
bin/vs3dt: $(SRCS)
	@mkdir -p build/mpi bin
	$(FC) $(OPT) -Jbuild/mpi -o $@ $(SRCS)
bin/vs3dt_serial: $(SRCS)
	@mkdir -p build/ser bin
	$(SFC) $(OPT) -DNO_MPI -Jbuild/ser -o $@ $(SRCS)
bin/vs3dt_debug: $(SRCS)
	@mkdir -p build/dbg bin
	$(FC) $(DBG) -Jbuild/dbg -o $@ $(SRCS)
clean:
	rm -rf build bin/vs3dt bin/vs3dt_serial bin/vs3dt_debug
.PHONY: all serial debug clean
