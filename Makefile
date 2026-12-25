FC     = gfortran
FFLAGS = -Wall -fcheck=all -g -Jbuild
LIBS   = -llapack -lblas

SRC  = src/kinds.f90 src/lagrange.f90 src/solvers.f90
APPS = poisson_1element

all: $(addprefix build/, $(APPS))

build/%: examples/%.f90 $(SRC) | build
	$(FC) $(FFLAGS) $(SRC) $< -o $@ $(LIBS)

build:
	mkdir -p build results

clean:
	rm -rf build