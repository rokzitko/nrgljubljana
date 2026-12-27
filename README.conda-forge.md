# Installing NRG Ljubljana with Conda

The conda-forge package `nrgljubljana` contains the solver `nrg`, the
initializer `nrginit++`, the numerical tools, and the scripts of the
Mathematica initializer `nrginit`. `nrginit++` is included from version `2026.12`.
Packages exist for Linux x86-64, Linux aarch64, macOS x86-64, and macOS arm64.

## Installation

If Conda, Mamba, or Miniforge is already installed, create a separate environment
that uses only conda-forge, so that packages of different channels are not mixed:

```bash
conda create -n nrg --override-channels -c conda-forge nrgljubljana
conda activate nrg
```

Activate the environment in every new terminal. `conda deactivate` leaves it.

### Without an existing Conda installation

Install **Miniforge**, a minimal Conda distribution that uses conda-forge by
default. Download the installer for your system from the
[Miniforge releases](https://github.com/conda-forge/miniforge/releases):

| System | Installer |
| --- | --- |
| Linux x86-64 | `Miniforge3-Linux-x86_64.sh` |
| Linux ARM64 | `Miniforge3-Linux-aarch64.sh` |
| macOS, Apple silicon | `Miniforge3-MacOSX-arm64.sh` |
| macOS, Intel | `Miniforge3-MacOSX-x86_64.sh` |

Run it, for example

```bash
bash Miniforge3-Linux-x86_64.sh
```

Answer **yes** when asked whether Conda should initialize your shell. Open a new
terminal, check the installation with `conda --version`, and create the environment:

```bash
conda create -n nrg nrgljubljana
conda activate nrg
```

### Using conda-forge by default

To use conda-forge for all environments of an existing installation:

```bash
conda config --add channels conda-forge
conda config --set channel_priority strict
```

The options `--override-channels -c conda-forge` are then not needed.

## Checking the installation

In the active environment:

```bash
conda list nrgljubljana
command -v nrg
nrginit++ --version
echo "$NRGLJUBLJANA_ROOT"
```

The last command prints the directory of the active environment.

`autotune`, `paramupdate`, `nrgflow` and `nrg-hook-build` need Python 3, which the package does not install:

```bash
conda install python
```

`nrg-hook-build` also needs a compiler, CMake, Make and the development packages listed in the
[hook manual](https://github.com/rokzitko/nrgljubljana/blob/master/hooks/README.md).

Continue with the [first calculation](README.md#first-calculation).

## Updating

```bash
conda activate nrg
conda update --override-channels -c conda-forge nrgljubljana
```

## Mathematica

`nrginit++` and `nrg` do not need Mathematica. The included `nrginit` scripts, for models and hooks
outside the subset supported by `nrginit++`, use a separately installed Wolfram
kernel. You can run `nrginit` on one machine and copy the generated `data` to
another one for the calculation with `nrg`.

## Troubleshooting

- **`nrginit++` is missing.** The installed version is older than `2026.12`. List the versions available for your platform:

  ```bash
  conda search --override-channels -c conda-forge nrgljubljana
  ```

  If conda-forge has no newer version, [build from source](docs/docs/getting-started.md#build).
- **Conflicts with other packages or channels.** Create a new environment with `--override-channels -c conda-forge`, as above.
- **Which environment and platform are active?** `conda info` shows both.
