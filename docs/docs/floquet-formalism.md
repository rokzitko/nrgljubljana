# Floquet Formalism

Use Floquet NRG for an impurity with one periodic drive. The drive is
represented in a finite Fourier, or Sambe, space, and `nrg` calculates the
quasienergies and averages over one period. For the evolution after a sudden
change, which needs no assumption about the occupation, use
[time-dependent NRG](tdnrg.md).

> **Warning.** Floquet NRG does not calculate the steady state of the driven impurity.
> The averages in `td` and `custom` and the spectral functions use Boltzmann weights of the
> quasienergies: they are properties of the calculated spectrum, not predictions for an experiment.
> For expectation values use the file [`customfloquet`](#averages-over-one-period), which counts each
> Floquet state once; its weights are also an assumption. See [what can be used](#what-can-be-used).

Units are $\hbar=k_B=1$. On this page $T$ in formulas is the period of the drive and
$\beta$ the inverse temperature.

## Periodic Hamiltonian

For a Hamiltonian with period $T$,

$$
H(t+T)=H(t), \qquad \Omega=\frac{2\pi}{T}.
$$

Write its Fourier components as

$$
H(t)=\sum_k H_k e^{ik\Omega t}.
$$

Set the positive angular frequency $\Omega$ as `Omega` in `[extra]`, in the
[unit of energy](parameter-reference.md#energy-units).

## Floquet States

A Floquet state is written as

$$
|\Psi_\alpha(t)\rangle
  =e^{-i\epsilon_\alpha t}|u_\alpha(t)\rangle,
\qquad
|u_\alpha(t+T)\rangle=|u_\alpha(t)\rangle.
$$

The periodic part obeys

$$
\left[H(t)-i\partial_t\right]|u_\alpha(t)\rangle
  =\epsilon_\alpha|u_\alpha(t)\rangle.
$$

Expanding

$$
|u_\alpha(t)\rangle=\sum_m e^{im\Omega t}|u_{\alpha m}\rangle
$$

gives the time-independent Sambe-space equation

$$
\sum_n\left[H_{m-n}+m\Omega\delta_{mn}\right]
  |u_{\alpha n}\rangle
  =\epsilon_\alpha|u_{\alpha m}\rangle.
$$

The corresponding inner product averages over one period:

$$
\langle\negthinspace\langle u|v\rangle\negthinspace\rangle
  =\frac{1}{T}\int_0^T dt\thinspace\langle u(t)|v(t)\rangle.
$$

## Quasienergy Replicas

Multiplying the periodic part by $e^{i\ell\Omega t}$ produces another
representation of the same time-dependent state:

$$
|u_{\alpha,\ell}(t)\rangle=e^{i\ell\Omega t}|u_\alpha(t)\rangle,
\qquad
\epsilon_{\alpha,\ell}=\epsilon_\alpha+\ell\Omega.
$$

`nrg` works with the energies of all replicas (*extended zone*) and does not
fold them into one quasienergy zone. A [separate criterion](floquet-truncation.md)
orders the states for truncation.

## Finite Mode Window

The Fourier index is restricted to

$$
m=-N_{\mathrm{cut}},\ldots,N_{\mathrm{cut}},
$$

so the Floquet factor has dimension $2N_{\mathrm{cut}}+1$. The finite-space
shift is the projected operator

$$
S_k=\sum_{\substack{m=-N_{\mathrm{cut}}\\
                    m+k\in[-N_{\mathrm{cut}},N_{\mathrm{cut}}]}}^{N_{\mathrm{cut}}}
  |m+k\rangle\langle m|.
$$

Terms crossing either edge are absent. The two edges are not connected.

## Notation In NRG Ljubljana

| Symbol or name | Meaning |
| --- | --- |
| $m$ | Integer Fourier-mode label. |
| $\hat M=\sum_m m\lvert m\rangle\langle m\rvert$ | Floquet number operator. |
| `m` | Name of the singlet operator $\hat M$ in `data`, `custom` and `customfloquet`. |
| `m^2` | Name of the optional observable $\hat M^2$. |
| $\mu_{Ii}$ | Expectation value of $\hat M$ in the eigenstate $i$ of the subspace $I$ of a shell; $\mu_\alpha$ in a Floquet state $\alpha$. |
| `Ncut` | Nonnegative mode cutoff $N_{\mathrm{cut}}$, set with `options=Ncut=...`. |

The drive mixes the modes, so $\mu_{Ii}$ need not be an integer.

## Meaning Of The Averages

The output describes two ensembles: `td`, `custom` and the spectral functions have
[Boltzmann weights of the quasienergies](#boltzmann-weights-of-the-quasienergies), `customfloquet` has
[Boltzmann weights of the period-averaged energies](#averages-over-one-period).

### What can be used

| Quantity | Interpretation |
| --- | --- |
| Quasienergies near the center of the window, differences of quasienergies modulo $\Omega$ | Properties of the driven system. Check them against `Ncut`, `keep` and `Lambda`. |
| Period averages in a single state | As above. |
| Level flow at $\omega_N\ll\Omega$ | Spectrum of the effective static Hamiltonian; the number of kept replicas must not change. |
| `m` in `custom` | Shows which replicas have the largest weight. A value near `-Ncut` means that the edge of the window dominates and that the other averages are not meaningful. |
| `m^2` in `custom` | Includes the spread between replicas and states, not only the harmonics of one state. |
| Entropy, heat capacity, $F$ in `td` | Quantities of the first ensemble, including the count of replicas. Not thermodynamic functions of the driven system. |
| `n_d` and other averages in `customfloquet` | Averages over one period with each Floquet state counted once and populated according to its period-averaged energy. |
| `m` in `customfloquet` | Zero if both replicas with $\lvert\mu\rvert<1$ of all populated states are kept. |
| `m^2` in `customfloquet` | Variance of $\hat M$ in a state plus $\mu(1-\mu)$ with the fractional part $\mu$, averaged over the states. |
| `n_d` and other averages in `custom`, spectral functions | With $\Omega$ large compared with all other energies: approximately those of the effective static Hamiltonian in equilibrium. Otherwise no direct interpretation. |

`custom` and the `FT` and `DMNRG` spectra are calculated with the kept states. As the energy scale
$\omega_N$ decreases, the [truncation](floquet-truncation.md) discards the outer replicas, which include the states with the lowest
quasienergies. The ensemble then starts at the lowest kept state, and the averages can change
abruptly between two shells. The last change can occur long after $\omega_N$ has become smaller than
$\Omega$: the replicas with $\mu\approx\pm\tfrac12$ have almost equal [costs](floquet-truncation.md), and the lower one is
discarded only when the difference exceeds the cutoff. The solver lists the affected shells in a warning at the end of the first sweep:

```text
Warning: the states with the lowest quasienergies were discarded at N=2,3,4,8. custom and the FT and DMNRG spectra contain only the remaining replicas and can change abruptly at these shells.
```

The averages in `customfloquet` are affected only if one of the replicas with $\lvert\mu\rvert<1$ is missing. The `m` column then differs from zero.

### A single Floquet state

Expectation values in one eigenstate of the Sambe matrix do not depend on the
assumption about the weights.

- For an operator $O$ that does not act on the mode index, such as `n_d`,
  the expectation value is the average over one period,

$$
\langle\negthinspace\langle u_\alpha|O|u_\alpha\rangle\negthinspace\rangle
  =\frac{1}{T}\int_0^T dt\thinspace\langle u_\alpha(t)|O|u_\alpha(t)\rangle .
$$

  It is the same for all replicas $\ell$ of the state.

- The mean mode number $\mu_\alpha=\langle\hat M\rangle_\alpha$ relates the
  quasienergy to the period-averaged energy,

$$
\bar E_\alpha=\frac{1}{T}\int_0^T dt\thinspace\langle u_\alpha(t)|H(t)|u_\alpha(t)\rangle
  =\epsilon_\alpha-\mu_\alpha\Omega .
$$

  $\bar E_\alpha$ is the same for all replicas, while
  $\mu_{\alpha,\ell}=\mu_\alpha+\ell$. The value of $\mu$ itself therefore depends on the
  choice of the replica; its fractional part is a property of the state. If the drive is described as a
  quantized field with a large mean number of quanta, $\mu$ is the
  change of this number.

- The variance $\langle\hat M^2\rangle_\alpha-\mu_\alpha^2$ does not depend on the
  replica. It measures how many harmonics the state contains; it is zero for a state without
  time dependence in $|u_\alpha(t)\rangle$.

### Boltzmann weights of the quasienergies

The program treats the Sambe matrix as if it were a static Hamiltonian and
uses the density matrix

$$
\rho=\frac{1}{Z}\sum_{\alpha,\ell}e^{-\beta(\epsilon_\alpha+\ell\Omega)}
  |u_{\alpha,\ell}\rangle\langle u_{\alpha,\ell}| .
$$

This has three consequences.

1. Without a mode cutoff the sum over $\ell$ diverges. With a cutoff the lowest replicas, with
   $\mu\approx-N_{\mathrm{cut}}$, have the largest weight. Their coupling to the mode
   $-N_{\mathrm{cut}}-1$ is missing, and this error does not decrease with $N_{\mathrm{cut}}$. For
   an isolated level with $H_{\pm1}=g\thinspace n$ the quasienergies in the
   center of the window do not depend on $g$, but the lowest one is shifted by about
   $-g^2/\Omega$ for every $N_{\mathrm{cut}}$. The occupation of a spinless level at the Fermi energy
   is then larger than the exact $1/2$.
2. The [truncation criterion](floquet-truncation.md) favors states with
   $\mu\approx0$. The replicas at the edge are discarded once $\Omega$ is large compared with the kept energy
   range, roughly at shells with $\omega_N\lesssim\Omega/\mathtt{keepenergy}$. The averages
   can change abruptly at this shell. Below it they belong to
   one replica of each state.
3. Even with one replica of each state the weights remain an assumption. Quasienergies are defined
   only up to multiples of $\Omega$, so the choice of the replica, here the one with the smallest
   $|\mu|$, decides the weights. The occupations in a steady state follow from the exchange of
   energy with the reservoirs, including the absorption of energy quanta $\Omega$. In general they are not a
   function of the quasienergy: see
   [Kohn (2001)](https://doi.org/10.1023/A:1010327828445) and
   [Breuer, Huber and Petruccione (2000)](https://www.huber.embl.de/pub/pdf/bhp-5.pdf).
   A Boltzmann distribution (Floquet–Gibbs state) emerges only under additional conditions; for a small system weakly
   coupled to a reservoir these include a frequency much larger than the energies of the system, see
   [Shirai, Mori and Miyashita (2015)](https://arxiv.org/abs/1410.0464).

The noninteracting level shows the size of the effect. For $U=0$ and a wide flat
band the exact period average of the occupation is

$$
\bar n=\sum_k J_k^2\left(\frac{2g}{\Omega}\right)n_0(\epsilon+k\Omega),
$$

where $J_k$ are Bessel functions and $n_0(\epsilon)$ is the occupation of the static level. For $\Gamma=0.02$, $g=0.08$,
$\Lambda=4$, `keepenergy=9` and temperatures far below $\Gamma$ (`n_d` for both spins; the
static calculation agrees with the exact value within 0.002, and the wide-band formula is accurate to about 0.01):

| $\epsilon$ | $\Omega$ | Without drive | Steady state | `n_d`, `Ncut=2` | `n_d`, `Ncut=3` | `n_d`, `Ncut=4` |
| --- | --- | --- | --- | --- | --- | --- |
| $-0.05$ | $0.1$ | 1.766 | 1.211 | 1.928 | 1.928 | 1.928 |
| $-0.05$ | $0.5$ | 1.766 | 1.720 | 1.717 | 1.803 | 1.723 |
| $-0.2$ | $0.5$ | 1.945 | 1.890 | 1.941 | 1.941 | 1.941 |

The values in the first row do not change up to `Ncut=5`, and `Ncut=8` gives 1.384. Agreement
between a few values of `Ncut` therefore does not show that the average is converged or physical.

### Averages over one period

In a run with `floquet=true` the solver also writes `customfloquet`, with the same
operators as `custom`. It uses the Boltzmann weights of the period-averaged energies and counts
each Floquet state once:

$$
\langle O\rangle_{\rm F}=\frac{1}{Z_{\rm F}}\sum_\alpha e^{-\beta\bar E_\alpha}\thinspace
  \frac{1}{T}\int_0^T dt\thinspace\langle u_\alpha(t)|O|u_\alpha(t)\rangle ,
\qquad Z_{\rm F}=\sum_\alpha e^{-\beta\bar E_\alpha} .
$$

The program does not need to know which eigenvectors are replicas of the same state. It
includes every eigenvector with the weight

$$
w_{\alpha,\ell}=\max(0,1-|\mu_{\alpha,\ell}|)\thinspace e^{-\beta(\epsilon_{\alpha,\ell}-\mu_{\alpha,\ell}\Omega)} .
$$

The exponential factor is the same for all replicas. The first factor is nonzero for the two replicas with
$|\mu_{\alpha,\ell}|<1$, and the two values add up to one. The result therefore does not depend on the number of replicas,
on the choice of the replica, or on the states at the edge of the window. In contrast to the
quasienergy, $\bar E_\alpha$ is unique and bounded from below, and it orders the Floquet states as
the energy orders the states of a static system, see
[Phys. Rev. A 105, 052213 (2022)](https://doi.org/10.1103/PhysRevA.105.052213).

Two limits are exact: without a drive, and for a drive that commutes with the static Hamiltonian,
$\langle O\rangle_{\rm F}$ is the equilibrium average of the static Hamiltonian. In general
$\langle O\rangle_{\rm F}$ is not the steady state, because the drive also lets the electrons of the bath
absorb and emit energy quanta. The noninteracting level at temperatures above the scale where the truncation leaves
one replica of each state ($\epsilon=-0.2$, $\Omega=0.5$, other parameters as above):

| Temperature | Steady state | `customfloquet`, `Ncut=2`, `3`, `4` | `custom`, `Ncut=2`, `3`, `4` |
| --- | --- | --- | --- |
| $0.271$ | 1.338 | 1.350, 1.349, 1.349 | 1.392, 1.423, 1.488 |
| $0.135$ | 1.575 | 1.609, 1.609, 1.609 | 1.852, 1.806, 1.800 |
| $0.068$ | 1.802 | 1.848, 1.848, 1.848 | 1.930, 1.935, 1.843 |
| $0.017$ | 1.898 | 1.940, 1.940, 1.940 | 1.940, 1.940, 1.940 |

At the lowest temperatures both files contain the same numbers if the truncation has kept one replica of each
state, with the smallest $|\mu|$. For $\epsilon=-0.05$ and $\Omega=0.1$ this gives 1.385, 1.381, 1.380 and 1.384 with
`Ncut=8`, `10`, `12` and `16`, while the steady state has 1.211: here the drive is slow and strong ($2g>\Omega$), and
the assumption about the weights fails although the result has converged.

Conditions for the use of `customfloquet`:

- The operator must not act on the mode index. For `m` and `m^2` see the [table](#what-can-be-used).
- `Ncut` must be so large that the replicas with $|\mu|<1$ are not affected by the edge of the
  window, i.e. larger than the number of harmonics in a state by at least one or two. For $\Omega=0.1$ in the
  example the results still change between `Ncut=4` and `Ncut=8`. Increase `Ncut` until they no longer change.
- Both replicas with $|\mu|<1$ should be kept. The column `m` shows this:
  their contributions cancel, and `m` is zero. If the truncation has discarded one of them, the state
  is counted with the weight $1-|\mu|$ instead of 1, and `m` is not zero. If no
  state with $|\mu|<1$ is left, the shell is omitted from the file and the solver prints `Skipping customfloquet`.
  This happens for $\epsilon=-0.05$, $\Omega=0.1$ and `Ncut` between 2 and 5: only the replicas at the
  edge of the window have survived.
- If $\Omega$ is commensurate with the level spacing, replicas of different states can be exactly
  degenerate. The diagonalization then returns arbitrary superpositions of them, and their
  $\mu$ and period averages are not those of single states. Change $\Omega$ or
  another parameter slightly.

### Spectral algorithms in Floquet mode

**`fdm`, `fdmmats`, `fdmgt`, `fdmls` and `fdmexpv` are not available in a Floquet run**: `nrg` stops with an error. The
full density matrix includes the states discarded at all shells with the Boltzmann weights of their
quasienergies. The outermost replicas have the lowest quasienergies and are discarded in the first iterations, so at low
temperature they would carry nearly all the weight. The results would describe the replica
$m=-N_{\rm cut}$ of a chain with a few sites, although the sum rule would be satisfied. A test with
this check disabled shows the size of the error (superconducting bath, `SPU1`, $\Omega=1$, temperature 0.002). The
drive amplitude is zero, so no result may depend on `Ncut`:

| `Ncut` | `q_d` in `custom` and `customfloquet` | `q_d` in `customfdm` | `m` in `customfdm` | Weight of `A_d-A_d-u` at $\omega>0$, CFS | Same, FDM |
| --- | --- | --- | --- | --- | --- |
| 0 | $-0.1614$ | $-0.1614$ | 0 | 0.5807 | 0.5807 |
| 2 | $-0.1614$ | $-0.1287$ | $-2$ | 0.5807 | 0.5643 |
| 3 | $-0.1614$ | $-0.0819$ | $-3$ | 0.5807 | 0.5409 |

- For expectation values use `customfloquet`.
- For spectra use `cfs` or `dmnrg`. Their density matrix contains only the replicas kept in the last shell,
  with Boltzmann weights of the quasienergies.
- `finite`, `specgt`, `speci1t`, `speci2t` and `specchit` also run, with the same kind of weights.
- The solver does not calculate spectra averaged over one period.
- Not available with `floquet=true`: `tdnrg`, `adaptive_broadening`, `impurity_entanglement`, the symplectic symmetry
  types, and partial diagonalization with `diagratio<1`.

## Related Pages

- [Floquet model construction with nrginit++](floquet-nrginit.md)
- [Floquet truncation](floquet-truncation.md)
- [Parameter reference](parameter-reference.md)
