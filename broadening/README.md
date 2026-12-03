# Adaptive broadening examples

From a directory where you want the results, run the script with the installed NRG Ljubljana tools on `PATH`.
Set `NRGINIT=nrginit++` to prepare the inputs with the native initializer.
The script also accepts absolute paths in `NRGINIT`, `NRG`, and `BROADEN` for a build-tree run.

```sh
NRGINIT=nrginit++ bash /path/to/nrgljubljana/broadening/run.sh resonant-level quick 0
bash /path/to/nrgljubljana/broadening/run.sh resonant-level quick 0.001
bash /path/to/nrgljubljana/broadening/run.sh siam quick 0
bash /path/to/nrgljubljana/broadening/run.sh siam quick 0.001
bash /path/to/nrgljubljana/broadening/run.sh siam converged 0.001 1e-4
```

Each output directory contains the numbered z runs, a common plotting mesh, and `adaptive-u.dat`, `adaptive-d.dat`, `fixed-u.dat`, and `fixed-d.dat`. The quick preset uses \(\Lambda=2.5\), four twists, and 256 kept states. The converged preset uses \(\Lambda=2\), 16 twists, and 768 kept states. To explore convergence, change one of `LAMBDA`, `NZ`, `KEEP`, `ALPHA`, or `GAMMA_T` at a time and choose a fresh `WORK` directory.

The SIAM parameters are in half-bandwidth units. At zero field, the calibration uses the low-temperature plateau of the total-spin susceptibility with the susceptibility of the matched `CLEAN` bath subtracted. See the [manual](../docs/docs/adaptive-broadening.md) for the calibration and broadening conventions.

The convergence check compares the low-frequency spin spectra at the same
temperature, magnetic field, and linear width. Set `examples` to the path of
this directory, then run the two cases and compare them on their shared mesh.

```sh
COMPARE_FIXED=0 WORK=siam-16 bash "$examples/run.sh" siam converged 0.001 1e-4
COMPARE_FIXED=0 WORK=siam-24 NZ=24 KEEP=1024 bash "$examples/run.sh" siam converged 0.001 1e-4
python3 -B "$examples/validation/check_physics.py" --siam siam-16 siam-24 0.001
```

With `TEST_SCIENTIFIC=ON`, the native CTests cover the resonant level,
SIAM calibration, and z derivatives. Select them with
`ctest -L '^nrginit-cpp$' -L '^adaptive-broadening$'`.
A detected Mathematica kernel also enables the legacy runs.
`run.sh` is the example to read or modify for an interactive calculation.
