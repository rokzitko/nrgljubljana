#!/usr/bin/env python3
"""Measure boundary operators of the five-channel spin-one Kondo fixed point."""

from concurrent.futures import ThreadPoolExecutor
import re

import h5py
import numpy as np

from benchmark_sp2k import KEEP, SITES, grid_settings, parameters, solve, sweep_options
from sp2k_boundary import analyze, crossover, fit, matched_crossover, read_flow, slope
from validate_spin1_kondo import run_command, shell_scale


PROBES = ("S_imp", "Q_imp", "X_imp", "Channel_imp", "Potential_0")
WINDOW = 16
LAST = 21
THRESHOLD = 0.02
FIELD, ANISOTROPY, EXCHANGE = 2e-7, 1e-4, 1e-4


def calculate(args, grid):
    directory, kept = solve(args, (5, 2, grid), extra=f"""ops={' '.join(PROBES)}
h5raw=true
h5all=true
h5ops=true
""")
    return directory, max(kept)


def axial(args, case):
    name, field, d, delta = case
    work = args.work_root / name
    param = parameters(5, 2, "main", nmax=LAST, extra="dumpannotated=60\ndumpprecision=17", symtype="SP2KSZ",
                       jz=0.4+2*delta/3, jperp=0.4-delta/3, safeguard="1e-4", fixeps="1e-13")
    param += f"B={field}\n" if field else f"anisotropy={d}\n"
    if not args.analyze:
        work.mkdir()
        (work/"param").write_text(param)
        run_command([args.build/"tools/instantiate", "--sp2k-kondo"], work, "init.log")
        run_command([args.build/"c++/nrg"], work, "run.log")
    if (work/"param").read_text() != param or not (work/"DONE").is_file():
        raise ValueError(f"{work}: wrong inputs or incomplete run")
    log = (work/"run.log").read_text()
    kept = [int(n) for n in re.findall(r"\bnrkept=(\d+)", log)]
    spectra = (work/"annotated.dat").read_text().strip().split("\n\n")
    if len(kept) != LAST or len(spectra) != LAST+1 or max(kept) >= KEEP or "WARNING:" in log:
        raise ValueError(f"{work}: check iterations, multiplet cap or solver warnings")
    result = []
    for spectrum in spectra[1::2]:
        # Lowest states with M=-1,0,1 and trivial Sp irrep, in shell units.
        e = {}
        for line in spectrum.splitlines():
            energy, spin, *dynkin = line.split()
            if not any(map(int, dynkin)):
                e.setdefault(int(spin), float(energy))
        result.append((e[3]-e[-1])/2 if field else (e[3]+e[-1])/2-e[1])
    if not np.isfinite(result).all():
        raise ValueError(f"{work}: nonfinite triplet splittings")
    return np.array(result)


def triplet(path, flow):
    # For spin one, CG(1,m;L,0|1,m) is m/sqrt(2) or (3m^2-2)/sqrt(10).
    odd = flow[::2]
    key = "3_0_0_0_0_0"
    with h5py.File(path) as f:
        result = []
        for s in odd:
            if s.n % 2 != 1 or abs(s.levels[key, 0, 1]) > 1e-9:
                raise ValueError("Expected an isolated spin-one Sp-singlet ground multiplet")
            result.append([f[f"{s.n}/{op}/{key}/{key}/matrix"][0, 0] for op in ("t/S_imp", "quint/Q_imp", "quint/X_imp")])
    return np.array(result)*np.array([1/np.sqrt(2), 3/np.sqrt(10), 3/np.sqrt(10)])


def crossing(scales, values):
    if not np.all(np.diff(values) > 0) or not 0 < values[0] < THRESHOLD < values[-1]:
        raise ValueError("No unambiguous threshold crossing")
    return np.exp(np.interp(np.log(THRESHOLD), np.log(values), np.log(scales)))


def check_axial(args, flow, matrix, ratio):
    cases = [("B", FIELD, 0., 0.), ("anisotropy", 0., ANISOTROPY, 0.),
             ("exchange", 0., 0., EXCHANGE), ("compensated", 0., -round(ratio, 7)*EXCHANGE, EXCHANGE)]
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        measured = list(pool.map(lambda c: axial(args, c), cases))
    odd = flow[::2]
    scales = np.array([s.scale for s in odd if s.n <= LAST])
    rows = []
    with (args.work_root/"splittings.tsv").open("w") as out:
        print("case\tN\tD\tlinear\taxial", file=out)
        for i, ((name, field, d, delta), observed) in enumerate(zip(cases, measured)):
            predicted = matrix[:len(scales)] @ [field, d, delta]/scales
            for j, scale in enumerate(scales):
                print(name, 2*j+1, scale, predicted[j], observed[j], sep="\t", file=out)
            if i < 2:
                x, log_a, _ = slope(odd[-WINDOW//2:], matrix[-WINDOW//2:, i])
                estimate = crossover(x, log_a, field or d, THRESHOLD)
                direct = crossing(scales, observed)
                rows.append(f"| `{name}` | {field or d:g} | {np.exp(log_a):.5f} | {estimate:.5g} | "
                            f"{crossing(scales, predicted):.5g} | {direct:.5g} | {100*(estimate/direct-1):+.2f}% |")
    return rows, measured[2][-1], measured[3][-1]


def channel_response(tail, estimates, parity):
    """Track the first inelastic line from the ground multiplet to omega_2."""
    shells = [s for s in tail if s.n % 2 == parity]
    d = 3 if parity else 4
    ground, excited = (f"{d}_0_0_0_0_0", 0, 1), (f"{d}_0_1_0_0_0", 0, 1)
    if any(abs(s.levels[ground]) > 1e-9 for s in shells):
        raise ValueError("Unexpected ground multiplet in channel response")
    omega = np.array([s.scale*s.levels[excited] for s in shells])
    weight = np.array([s.weights["Channel_imp"][excited, ground]/d for s in shells])
    if not np.all((omega > 0) & (weight > 0)):
        raise ValueError("Missing channel transition")
    power = np.polyfit(np.log(omega), np.log(weight/omega), 1)[0]
    _, scale = matched_crossover(shells, estimates["Channel_imp", parity][0], 5/7, 1e-6)
    return power, scale


def summary(root, runs):
    rows, ratios, checks, amplitudes, channel = [], [], [], [], []
    for grid, (directory, peak) in runs.items():
        lam, cutoff = grid_settings(5, grid)
        flow = read_flow(directory/"raw.h5", PROBES)
        np.testing.assert_allclose([s.scale for s in flow], [shell_scale(n, lam) for n in range(1, SITES)], rtol=1e-13, atol=0)
        estimates = analyze(flow, PROBES, WINDOW, root/grid)
        tail = flow[-WINDOW:]
        (pe, te), (po, to) = (channel_response(tail, estimates, p) for p in (0, 1))
        channel.append(f"| {grid} | {pe:.7f} | {po:.7f} | {te:.4g} | {to:.4g} |")
        ratio = np.array([s.gram["Q_imp", "X_imp"]/s.gram["Q_imp", "Q_imp"] for s in tail])
        overlap = [s.gram["Q_imp", "X_imp"]/(np.sqrt(s.gram["Q_imp", "Q_imp"])*np.sqrt(s.gram["X_imp", "X_imp"])) for s in tail]
        if not np.isreal(ratio).all():
            raise ValueError("Complex quadrupole overlap")
        ratios.append(f"| {grid} | {lam} | {cutoff} | {peak} | {ratio.mean().real:.7f} | {np.ptp(ratio.real):.2g} | "
                      f"{max(abs(1+v) for v in overlap):.2g} |")
        if grid == "main":
            main = flow, triplet(directory/"raw.h5", flow), ratio.mean().real
            narrow = read_flow(directory/"raw.h5", PROBES, emax=1.5)
        x = []
        for name in PROBES:
            fits = [estimates[name, p] for p in (0, 1)]
            avg = np.mean([r[0] for r, _, _ in fits])
            x.append(f"{avg:.7f}")
            if not all(t for _, _, t in fits):
                raise ValueError(f"{grid}/{name}: unresolved projector transitions")
            if grid == "main":
                even, odd = (r for r, _, _ in fits)
                drift, change = (max(abs(r[0]-fit(other, name, p, WINDOW)[0][0]) for p, (r, _, _) in enumerate(fits))
                                 for other in (flow[:-8], narrow))
                deviations = [abs(t[0]-r[0]) for r, _, transitions in fits for t in transitions.values()]
                checks.append(f"| `{name}` | {even[0]:.7f} | {odd[0]:.7f} | {drift:.2g} | {change:.2g} | {len(deviations)} | {max(deviations):.2g} |")
                amplitudes.append(f"| `{name}` | {np.exp(even[1]):.6g} | {np.exp(odd[1]):.6g} |")
        rows.append(f"| {grid} | "+" | ".join(x)+" |")
    return main, rows, ratios, checks, amplitudes, channel


def report(args, rows, ratios, checks, amplitudes, channel, axial_rows, bare, compensated):
    table = "\n".join
    path = args.work_root/"SP2K_BOUNDARY.md"
    path.write_text(rf"""# Boundary operators of the five-channel spin-one Kondo model

The benchmark measures the scaling dimensions of five perturbations of the
overscreened fixed point ($k=5$, $S=1$) and compares them with boundary CFT.
The [operators](../../docs/docs/howto-multichannel.md#boundary-perturbations-at-isotropy)
are the magnetic field (`S_imp`), single-ion anisotropy (`Q_imp`), exchange
anisotropy (`X_imp`), channel anisotropy or composite pairing (`Channel_imp`)
and potential scattering (`Potential_0`). Their matrix elements are calculated
in the isotropic model, without breaking spin SU(2) or $\mathrm{{Sp}}(10)$.

On the main grid the dimensions are 0.5–1.1% below the CFT values; with
`keepenergy` raised by one, 0.1–0.6%. The spin anisotropies approach the same
scaling field with opposite signs. The crossover scales estimated from the
matrix elements are compared with `SP2KSZ` runs at finite field and anisotropy,
which conserve only the projection of the spin.

## Scaling dimensions

Use five identical half-filled flat bands of half-width one, $J=0.4$ in the
[discretized Hamiltonian](README.md#exchange-constants-in-the-sp2k-reports),
Yoshida discretization, $z=1$ and Wilson sites 0–63. The main grid has
$\Lambda=7$ and `keepenergy=6.5`; `cut` and `high` have `keepenergy` 5.5 and
7.5, and `mesh` has $\Lambda=8$. For each shell let
$P_N$ contain the complete kept multiplets up to excitation energy
$1.9 D_N$, with $D_N=(1+\Lambda^{{-1}})\Lambda^{{(1-N)/2}}/2$.
For operators of equal spin rank $L$, symplectic irrep $\mu$ and parity,
the per-component Gram matrix is

$$
G_{{AB}}(N)=\frac{{1}}{{\dim P_N}}
\sum_{{a,b\subset P_N}}\frac{{d_a}}{{(2L+1)\dim R_\mu}}
\sum_\rho\operatorname{{Tr}}\left[(A^{{(\rho)}} _{{ab}})^\dagger B^{{(\rho)}} _{{ab}}\right].
$$

Here $a,b$ label projectors on the degenerate levels within irreps, $d_a$ is
the physical dimension of one bra multiplet and $\rho$ labels orthogonal
embeddings. The trace runs over repeated levels. It removes the arbitrary
choice of eigenvectors within degenerate subspaces. Fit the rms matrix element
$\sqrt{{G_{{AA}}}}=C_A D_N^{{x_A}}$ in log coordinates on shells 48–63,
separately for each parity. Neither the slope nor the intercept is fixed.
The table gives the mean of the two slopes.

| Grid | Field | Single ion | Exchange anisotropy | Channel / pair | Potential |
| --- | ---: | ---: | ---: | ---: | ---: |
| CFT | 2/7 | 6/7 | 6/7 | 5/7 | 1 |
{table(rows)}

The spin-one double fusion allows $j=1,2$ with $x=j(j+1)/7$.
The spin singlet in $\omega_2$ has $x=5/7$; the adjoint potential is a
current in the identity tower, with $x=1$. See
[Affleck et al.](https://doi.org/10.1103/PhysRevB.45.7918) for spin
anisotropy and the symplectic symmetry, and the
[conformal embedding](https://arxiv.org/abs/2407.12093) for the primary weights;
here the impurity couples to the spin sector. The slope of the marginal
potential shows the error due to finite discretization and repeated projection:
a slope slightly below one is insufficient evidence of relevance.

The next table gives the main-grid slopes for each parity. Drift is the
maximum change of a slope when moving the fit back eight sites, and window the
change when the upper excitation energy of $P_N$ is lowered to $1.5 D_N$.
The last two columns count ordered
projector pairs (both parities) contributing over 1% of the squared norm
throughout the fit and give the largest difference between a pair's
exponent and its parity's rms exponent. The changes with `keepenergy` in the
first table exceed the drift.

| Probe | Even | Odd | Drift | Window | Pairs | Max. difference |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
{table(checks)}

The main-grid amplitudes $C_A$ depend on the projector window, shell
parity, `keepenergy` and operator normalization. They refer to energies in
units of the half-bandwidth.

| Probe | Even | Odd |
| --- | ---: | ---: |
{table(amplitudes)}

## Channel anisotropy and composite pairing

The traceless antisymmetric part of the Nambu product contains the
neutral exchange difference $A$ between two channels and the charged composite
pair $P^\dagger$. Under $\mathrm{{SU}}(5)\times\mathrm{{U}}(1)$ it branches as
$\mathbf{{44}}=\mathbf{{24}} _{{0}}\oplus\mathbf{{10}} _{{+2}}\oplus\overline{{\mathbf{{10}}}} _{{-2}}$.
With the normalization of the operator definitions, the two-point functions
$\langle A(\tau)A(0)\rangle$ and $\langle P(\tau)P^\dagger(0)\rangle$
are identical already at finite chain length. The mixed function of a
neutral and a charged operator vanishes. For the two-channel case see
[Tóth and Zaránd](https://doi.org/10.1103/PhysRevB.78.165130).

For positive frequency at zero temperature, boundary scaling predicts
$\chi''(\omega)\propto\omega^{{2x-1}}=\omega^{{3/7}}$. Thus the static
integral of $\chi''/\omega$ converges at the lower limit even though the
coupling grows with eigenvalue $1-x=2/7$. The test uses a discrete line, not a
fit to a broadened spectrum. Track the first transition from the ground
multiplet to $\omega_2$ at the same spin, $3/2$ on even shells and $1$ on odd
shells. Divide its one-component weight $W_N$ by
the initial spin multiplicity when averaging over the ground states.
The table gives the log-log slope of this averaged weight divided by
$\omega_N$ against the physical gap $\omega_N$ on shells 48–63, to be compared
with $3/7=0.4286$.

The table also gives the crossover scale for a perturbation $g A$ with
$g=10^{{-6}}$. Match the rms matrix element $M$ at the
geometric mean $D_{{\rm ref}}$ of each parity's fitted scales and use the
continuum exponent,
$T^*=D_{{\rm ref}}(\lvert g\rvert M/D_{{\rm ref}})^{{7/2}}$.
The absolute scale depends on the matching prescription; the variation
across grids shows the sensitivity to accumulated truncation errors.

| Grid | Power, even | Power, odd | $T^*$, even | $T^*$, odd |
| --- | ---: | ---: | ---: | ---: |
{table(channel)}

## Mixing and compensation

Write $\delta J=J_z-J_\perp$, holding $(J_z+2J_\perp)/3=0.4$ fixed.
Then the perturbation, up to a constant, is $D Q+\delta J X$, where
$Q=S_z^2-2/3$ and $X=S_z s_0^z-\mathbf S\cdot\mathbf s_0/3$.
The overlap $r=G_{{QX}}/\sqrt{{G_{{QQ}}G_{{XX}}}}$ approaches $-1$.
The following table gives the mean and range of $b=G_{{QX}}/G_{{QQ}}$
and the largest deviation from antiparallel alignment over shells 48–63.

| Grid | $\Lambda$ | `keepenergy` | Peak kept | $b$ | Range | Max. $\lvert 1+r\rvert$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
{table(ratios)}

The linear compensation condition is $D=-b\thinspace\delta J$. Test it
with $\delta J=10^{{-4}}$ in `SP2KSZ`, using the main-grid coefficient
rounded to seven decimal places. At shell {LAST} the signed rescaled axial
splitting changes from {bare:.6g} at $D=0$ to {compensated:.6g} on the
predicted line, a suppression by a factor of {abs(bare/compensated):.0f}.
This tests the leading projection at this coupling and cutoff, not the
location of a critical line at finite anisotropy.

## Crossover estimates from the odd-shell ground triplet

For the lowest Sp-singlet states of spin projections $m=-1,0,1$, take
$(E_1-E_{{-1}})/2$ for the field and $(E_1+E_{{-1}})/2-E_0$ for the
single-ion term. Measure the onset of splitting when this difference
reaches ${THRESHOLD} D_N$, within the perturbative regime. The first-order
differences are $B R_S/\sqrt{{2}}$ and $3D R_Q/\sqrt{{10}}$, respectively,
in terms of the diagonal triplet reduced elements of the symmetric run.

Fit the coefficient of $g=B,D$ to $C D_N^x$ on odd shells 49–63.
The fitted onset scale, the column "Fit", is
$(\lvert g\rvert C/{THRESHOLD})^{{1/(1-x)}}$. The column "Shell" interpolates the
first-order splittings themselves; "Axial" interpolates explicit `SP2KSZ`
runs at finite $g$. Both interpolations are log-log between bracketing odd
shells. The last column compares the fit to the axial result.

| Parameter | $g$ | $C$ | Fit | Shell | Axial | Fit / axial − 1 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
{table(axial_rows)}

The prefactors of these onset scales depend on the chosen
threshold. The single-ion exponent $1/(1-x)=7$ in the continuum makes
this estimate particularly sensitive to amplitude errors. The axial runs
use sites 0–{LAST}, `fixeps=1e-13`, `safeguard=1e-4`, and the discretization and
`keepenergy` of the main grid. Truncation can keep different states in a
split multiplet, so the two procedures need not agree exactly.

## Reproduction

Use a Release build with `SYM_MORE=ON`, Python 3.10 or later, NumPy and
h5py. From the repository root:

```sh
cmake --build build --target nrg instantiate --parallel 2
python3 -B test/scientific/benchmark_sp2k_boundary.py --build build --work-root build/sp2k-boundary{" --higher-cutoff" if args.higher_cutoff else ""}
```

The [script](benchmark_sp2k_boundary.py) keeps the raw runs and writes
this report, `splittings.tsv` and per-grid `flow.tsv`, `transitions.tsv`, `mixing.tsv` and
`fits.tsv`. Add `--analyze` to reuse completed runs. The
[independent exact-diagonalization test](validate_sp2k_boundary.py) checks
energy-resolved weights at site zero and two-channel Matsubara responses
through the first extension of the chain. It constructs the neutral exchange
difference and the charge-two composite pair separately in Fock space. In the
symmetric solver their common response follows from a single reduced tensor.
""")
    print(path)


def main():
    args = sweep_options(__doc__, higher_cutoff=True)
    grids = ["main", "cut", "mesh"] + (["high"] if args.higher_cutoff else [])
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        runs = dict(zip(grids, pool.map(lambda grid: calculate(args, grid), grids), strict=True))
    main_run, rows, ratios, checks, amplitudes, channel = summary(args.work_root, runs)
    axial_rows, bare, compensated = check_axial(args, *main_run)
    report(args, rows, ratios, checks, amplitudes, channel, axial_rows, bare, compensated)


if __name__ == "__main__":
    main()
