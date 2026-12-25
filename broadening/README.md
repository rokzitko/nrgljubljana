# Adaptive broadening examples

The script `run.sh` runs the examples with the installed programs in `PATH`. Its
arguments are the model, the preset, the magnetic field and the temperature. `NRGINIT=nrginit`
selects the Mathematica initializer, `NRG_MATH_KERNEL` its Wolfram kernel. To use the programs of a
build directory, set `NRGINIT`, `NRG`, and `BROADEN` to their paths.

```sh
bash /path/to/nrgljubljana/broadening/run.sh resonant-level quick 0
bash /path/to/nrgljubljana/broadening/run.sh resonant-level quick 0.001
bash /path/to/nrgljubljana/broadening/run.sh siam quick 0
bash /path/to/nrgljubljana/broadening/run.sh siam quick 0.001
bash /path/to/nrgljubljana/broadening/run.sh siam converged 0.001 1e-4
```

Each output directory contains the numbered runs for different $z$, a common plotting mesh, and `adaptive-u.dat`, `adaptive-d.dat`, `fixed-u.dat`, and `fixed-d.dat`. The quick preset uses $\Lambda=2.5$, four twists, and 256 kept states. The converged preset uses $\Lambda=2$, 16 twists, and 768 kept states. To test convergence, change one of `LAMBDA`, `NZ`, `KEEP`, `ALPHA`, or `GAMMA_T` at a time and use a new `WORK` directory.

The SIAM parameters are in units of the half-bandwidth. At zero field, the width is calibrated with the low-temperature plateau of the impurity contribution to the spin susceptibility, i.e. after subtraction of the result for the model `CLEAN` with the same bath. See the [manual](../docs/docs/adaptive-broadening.md) for the calibration and broadening conventions.

The convergence check compares the low-frequency spin spectra at the same
temperature, magnetic field, and linear width. Set `examples` to the path of
this directory, then run the two cases and compare them on their shared mesh.

```sh
COMPARE_FIXED=0 WORK=siam-16 bash "$examples/run.sh" siam converged 0.001 1e-4
COMPARE_FIXED=0 WORK=siam-24 NZ=24 KEEP=1024 bash "$examples/run.sh" siam converged 0.001 1e-4
python3 -B "$examples/validation/check_physics.py" --siam siam-16 siam-24 0.001
```

With `TEST_SCIENTIFIC=ON`, tests cover the resonant level,
the calibration for the SIAM, and the derivatives with respect to $z$. Select them with
`ctest -L '^nrginit-cpp$' -L '^adaptive-broadening$'`. If CMake has found
Mathematica, the same tests also run with `nrginit`.
