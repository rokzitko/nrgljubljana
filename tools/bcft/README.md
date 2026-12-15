# nrg-bcft

The [user guide](../../docs/docs/kondo-bcft.md) gives installation commands,
a reproducible two-channel spin Kondo calculation, and the conventions for
fusion, shell parity, strip normalization, and fits.

Run the package tests from this directory:

```sh
python -B -m unittest discover -s tests -v
```

The exact tests require only the Python standard library. The numerical
tests use SciPy and NumPy. To also compare the archived spin-one conformal
table, set `BCFT_BENCHMARK` to the directory containing `bcft-levels.tsv`
and the `bcft/` runs of the QSpace-Kondo benchmark. The archive is not
required to install or use the package.
