# Floquet Truncation

With `floquet=true`, `nrg` selects the kept states by a cost instead of the
quasienergy. The cost is the energy averaged over one period plus the distance
$|\mu|\Omega$ of the state from the center of the mode window, where $\mu$ is the
mean mode number and $\Omega$ the frequency of the drive. Of the
[replicas of a Floquet state](floquet-formalism.md#quasienergy-replicas), those with
the smallest $|\mu|$ are therefore kept longest. `keep`, `keepenergy` and the other
truncation parameters act on the cost.

The cost affects only the truncation. The averages have weights that depend on the
quasienergies, see [the meaning of the averages](floquet-formalism.md#meaning-of-the-averages).

## Mean Energy And Ranking Criterion

Let $s_N$ be the energy unit of the shell: the shell scale $\omega_N$, or $1$ with
`absolute=true`. In this unit the frequency is

$$
\Omega_N=\frac{\Omega}{s_N}.
$$

Here $\Omega$ is the input value from `[extra]`, in the same [unit of energy](parameter-reference.md#energy-units) as `U` and `Gamma`.

Let $e_{Ii}$ be the quasienergy (*extended zone*, not folded) of the eigenstate $i$
in the subspace $I$, in units of $s_N$. Before the truncation `nrg` transforms the
mode number operator $\hat M$ to the eigenbasis of the shell and reads

$$
\mu_{Ii}=\langle\psi_{Ii}|\hat M|\psi_{Ii}\rangle.
$$

The drive mixes the modes, so $\mu_{Ii}$ need not be an integer. `nrg` stops if it
lies outside the interval of the eigenvalues of the operator `m` in the seed.
The mode energy, the mean energy and the cost are

$$
e_{\mathrm{mode},Ii}=\mu_{Ii}\Omega_N,
\qquad
\bar e_{Ii}=e_{Ii}-e_{\mathrm{mode},Ii},
$$

$$
c_{Ii}=\bar e_{Ii}+|e_{\mathrm{mode},Ii}|=e_{Ii}-\mu_{Ii}\Omega_N+|\mu_{Ii}\Omega_N|.
$$

Multiplication by $s_N$ gives the same expression in the unit of energy:

$$
C_{Ii}=E_{Ii}-\mu_{Ii}\Omega+|\mu_{Ii}\Omega|.
$$

## Replica Dependence

For a replica shift by integer $\ell$,

$$
(e,\mu)\longmapsto(e+\ell\Omega_N,\mu+\ell).
$$

The mean energy does not change,

$$
(e+\ell\Omega_N)-(\mu+\ell)\Omega_N=e-\mu\Omega_N,
$$

while the cost becomes

$$
c_\ell=\bar e+\Omega_N|\mu+\ell|.
$$

## Ordering And Reference Shifts

With the minima over all subspaces,

$$
e_{\min}=\min_{I,i} e_{Ii},
\qquad
c_{\min}=\min_{I,i} c_{Ii},
$$

the shifted values are

$$
\widetilde e_{Ii}=e_{Ii}-e_{\min},
\qquad
\widetilde c_{Ii}=c_{Ii}-c_{\min}.
$$

In each subspace the states are sorted by the cost, so their energies need not be in
ascending order.

## Selection Of The Kept States

The [rules for the number of kept multiplets](parameter-reference.md#how-the-number-of-states-is-determined)
apply to the values $\widetilde c$ of all subspaces together:

- with `keepenergy<=0`, `keep` is the number of kept multiplets;
- with `keepenergy>0`, the multiplets up to $\widetilde c$ equal to `keepenergy` in units of $\omega_N$
  are kept, and one more, within the limits `keepmin` and `keep`;
- `keepall` keeps all computed multiplets in the given iterations;
- `safeguard` and `safeguardmax` move the cut across a cluster of nearly equal costs;
- in the last shell of a CFS calculation all computed multiplets are kept unless
  `lastalloverride=true`.

## Worked Criterion Example

Consider three states with

$$
e=(10,4,7),\qquad \mu=(2,-1,0.5),\qquad \Omega_N=2.
$$

Their mode energies, mean energies, and costs are

$$
e_{\mathrm{mode}}=(4,-2,1),
\qquad
\bar e=(6,6,6),
\qquad
c=(10,8,7).
$$

Thus $e_{\min}=4$ and $c_{\min}=7$. Sorting by the cost gives

$$
\widetilde e=(3,0,6),\qquad \widetilde c=(0,1,3).
$$

The state with the lowest quasienergy is only the second in this order.

## Diagnostics

In each iteration the standard output contains `Egs`, the lowest quasienergy $e_{\min}$, and `Clw`, the
lowest cost $c_{\min}$, both in units of $s_N$. `Cmax` is the largest kept $\widetilde c$
in units of $\omega_N$.

With `dumpenergies=true`, [`energies.nrg`](output-formats.md#energiesnrg-and-statesnrg) contains $\widetilde e$.
`dumpcorr=true` adds the energies after `fixeps`, and `dumpcrit=true` adds $\widetilde c$. The seed block
contains the values from `data`, without a shift.

The letters `0` to `4` of the parameter [`log`](parameter-reference.md#letters-of-log) print the frequency
$\Omega_N$ (`0`), the mean mode numbers (`1`), the cost of each state in units of $s_N$ (`2`) and in the
unit of energy (`3`), and the sorted eigenvalues (`4`).

## Runtime Sequence

In each iteration, after the diagonalization, `nrg`

1. removes the roundoff splittings of degenerate levels (`fixeps`);
2. splits the eigenvectors into blocks that belong to the ancestor subspaces, without discarding them;
3. calculates `m` in the eigenbasis of the shell;
4. calculates the costs, sorts the states and applies the two shifts;
5. selects the kept states with `truncate_prepare(...)`;
6. later removes the others with `truncate_perform()`.

See the [iteration engine](iteration-engine.md) for the other steps.

## Related Pages

- [Floquet formalism](floquet-formalism.md)
- [Floquet model construction with nrginit++](floquet-nrginit.md)
