# HomeCat
Fortran spectral element solver

To compile and run the code, in the terminal run:
```bash
gfortran main.f90 -o main
./main
```
To compile with the imported solver code:
```bash
gfortran -Wall -fcheck=all -g main.f90 -o main -llapack
```

```bash
make                         # build everything
./build/step5_poisson_1elem  # run one step
make clean                   # remove compiled files
```

If you add any other scripts, remember to modify the `Makefile`!