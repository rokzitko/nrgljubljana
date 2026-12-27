# paramupdate: adapting `param` files of earlier versions

`paramupdate` changes a `param` file written for an earlier version of NRG Ljubljana so that the
present programs accept it, and lists the settings that you have to decide. It is a Python 3 script without further dependencies.

```sh
paramupdate -n              # show what would change in ./param
paramupdate                 # change ./param; the original is saved as param.orig
paramupdate --reproduce     # also restore the default values of earlier versions
paramupdate */param         # several files
```

| Option | Meaning |
| --- | --- |
| `-n`, `--dry-run` | Show the changes and messages, but do not write any file |
| `--reproduce` | Write the default values of earlier versions explicitly, see [below](#reproducing-earlier-results) |

The original file is kept as `param.orig`, or `param.orig1`, `param.orig2`, … if this name is taken. Comments, order and spacing of the
remaining lines are preserved. A file that needs no change is not written. A second run finds nothing more to repair.

The exit status is 0 if nothing remains to be done, 1 if a message `ERROR` remains (with `-n` also if the file has to be changed), and 2 if a file cannot
be processed, for example because a parameter is given twice.

## Example

The file

```ini
[param]
symtype=QS
# Anderson model
U=0.5
Gamma=0.05

band=flat
Lambda=2
Nmax=40
keepenergy=10
fdm=true
specd=A_d-A_d
ops=A_d
```

relies on the earlier defaults of `model`, `delta` and `T`. `paramupdate` moves the model parameters with their comment,

```ini
[extra]
# Anderson model
U=0.5
Gamma=0.05

[param]
symtype=QS

band=flat
Lambda=2
Nmax=40
...
```

and prints

```text
param:
  moved to [extra]: U=0.5, Gamma=0.05
  ERROR: model is not set. The initializers require it; earlier versions used SIAM. instantiate does not need it.
  ERROR: not set in [extra]: delta. model=SIAM requires them; earlier versions used delta=0.
  ERROR: T is not set, and fdm=true requires it; earlier versions used 0.001.
  warning: keep is not set. With keepenergy=10 it is the largest number of multiplets: now 10000, earlier 100.
  warning: the broadened spectra extend to T/10 or lower. The mesh of earlier versions ended at three times the scale of the last shell.
  The original file is param.orig.
```

## Repairs

These changes do not affect the results:

- `U`, `Gamma`, `delta` and `t` move from `[param]` to `[extra]`. If a parameter is in both sections, the one in `[param]` is removed, because earlier versions used the
  value in `[extra]`. A comment moves with the parameters below it if no other setting follows it in the same paragraph.
- `restart`, `restartfactor`, `noimag` and `options=MPVCSLOW`, which no longer exist, are removed.
- Blanks around a section header and Windows line endings are removed.

## Messages

`ERROR` marks a setting with which an initializer, a tool or `nrg` stops:

- a required setting is missing: `model`, the parameters of the model, `T`, `bcsgap`, `boundary`, `bulkh` or `band`;
- a setting has no effect: `bcsgap`, `globalB`, `globalh`, `bulkh`, `dos`, or `Nmax` together with `T` and `Tmin_ratio`;
- settings exclude each other or are incomplete, for example `accumulation` without `linstep`, or spectra without an algorithm;
- the feature has been removed, see [Removed features](../../REMOVED_FEATURES.md).

`warning` marks a file that the programs accept, but with a result that differs from that of earlier versions, because a default value or a convention
has changed. It is also used if `paramupdate` cannot decide whether a parameter is needed: for a model file (`model=NAME.m`) it searches the text of the file for
`U`, `delta`, `t`, the hybridization `gammaPol...` and the standard terms `H1` and `Hc`.

## Reproducing earlier results

With `--reproduce` the settings that were missing are added with their earlier default values, for example `model=SIAM`, `delta=0`, `T=0.001`, `keep=100`,
`broaden_min_ratio=3` and `f_method=ode`, and settings that had no effect are commented out. Use it to repeat an old calculation, not as a
starting point for a new one: several of these values gave [poor results](../../docs/docs/release-2026-12.md#changed-conventions-and-corrected-results).

Some differences remain:

- The defaults of `tri`, `tridiag_method`, `mMAX`, `emax` and `fdmexpvn` are not restored. The present ones give the same results within the accuracy of the
  earlier ones, or correct them. The sign of a hopping coefficient or the basis in a degenerate subspace of `data` can differ.
- Errors of earlier versions are not reproduced. The [release notes](../../docs/docs/release-2026-12.md#changed-conventions-and-corrected-results) list the corrected results.

## Limits

`paramupdate` knows the settings whose meaning or default changed. It does not check the names and values of other settings; the programs do this when they
start. It does not change `data`, templates, tables or model files. `nrg` accepts `U`, `Gamma`, `delta` and `t` in `[param]`, so an
existing `data` can be used without this change.
