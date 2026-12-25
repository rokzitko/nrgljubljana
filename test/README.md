# Regression comparison tools

This directory contains the regression-test runners, reference results, and
comparison tools used by NRG Ljubljana. The central comparison path is:

```text
test runner
  -> clean-physical-output.pl
  -> program under test
  -> compare.pl
       -> mycomp.pl for text references
       -> built-in semantic validators for binary and structural outputs
```

The comparison tools are intended for numerical regression testing. They do
not perform byte-for-byte comparison unless a test runner explicitly invokes
`cmp` or `diff` instead.

Tests that run the full Mathematica initializer use `test/nrginit/run`, not an
installed launcher or `nrginit.local` override. It sets `NRG_INIT_NO_USER_MODULES=1`
so the initializer loads its bundled packages and fixture-local modules without
searching `~` or `~/nrg`. The kernel and its adaptive probes run with `-noinit`;
`HOME` is unchanged for license discovery. Stage any required model, operator,
or hook alongside the test's `param`.

## Native initializer

The `nrginit-cpp` label covers the Wolfram and SNEG subset, local models
and basis hooks, comparisons to existing seed references, and solver
regressions on freshly generated data across the supported symmetries.
The `nrginit_cpp_sneg_primitives` and `nrginit_cpp_legacy_sneg_hooks` tests
exercise operator algebra, hook behavior, and native observables. The
`nrginit3_QS_ops` and
`nrginit4_QS_ops_more` variants check the singlet, doublet, and triplet
seed matrices. The `legacy_parser` pair checks numeric Wolfram expressions
in the model parameters with a twisted Yoshida bath.
The solver cases cover real-frequency and Matsubara
spectra from direct generation and from a template containing tensors.
The `nrginit5_QSZ_ops` and `nrginit17_QSZ` variants compare QSZ seeds.
The QSZ solver cases include the `MAGFIELD` variant, spin-resolved
real-frequency and Matsubara spectra, and deferred tridiagonalization.
The boolean-option pairs check the accepted `polarized` spellings against
the canonical coefficient layouts and verify that invalid values preserve
the previous seed.
The chain-dispatch pairs compare full, deferred, and seed-only generation
and check the precedence of the full-chain backend selector.
The deferred flat-band tests also cover the archived `test40_tri`,
`test41_tri_mMAX40`, and `legacy_spectral_gtls-qsz-T1e-10` cases. They
exercise the default and shortened star meshes and low-temperature GTLS spectra.
The polarized and bulk-field variants compare the spin-dependent
coefficient tables and solver spectra, including deferred reconstruction
of a band with nonzero `bulkh`. The local model tests compare `globalB`
against an explicit site-zero spin term.
The `asymode` regressions compare spectra from tabulated densities and
both full and deferred Wilson chains. The `test46_adapt_regenerate`
variants generate the representative-energy tables with `adapt` before
running `nrginit++`. Local model checks cover `solpath`, the ungapped
tail, and the hybridization weights with and without a hard gap.
The `test48_adapt_tri=old` and `test50_ref1`, `test52_ref2`, and
`test54_ref3` preparation pairs also start from `Delta.dat`. They
regenerate the representative energies before writing a full chain.
For `test47_nrgchain_prepare`, `adapt` and `nrgchain` regenerate the
manual coefficient tables from the original `Delta.dat` before native
initialization and solver comparison.
The `test49_template1`, `test51_template2`, and `test53_template3`
preparation pairs generate fresh coefficient tables and native `data.in`
bundles before running `instantiate` and the solver.
The Mathematica preparation pairs use `GENERATE_TEMPLATE` and
`instantiate` with the original strict solver references. In the
`test53_template3` pair, the symbolic bundle is generated before the
bath tables. The `test49_template1_archived` pair also instantiates the
checked-in bundle with its archived coefficient tail.
The `test33_Delta` and `test34_bandrescale` variants preserve the
signs in the saved star inputs through full and deferred reconstruction.
The `nrginit-cpp-dmft` cases use the original Yoshida inputs with
asymmetric and semicircular densities, distinct channel and spin
profiles, interleaved iteration, and real pairing. Both backends
are tested with full and deferred chains.
The `legacy_discretization_d1cos` and `test30_cosine_band` cases cover
Yoshida and Z discretization of the semicircular density, respectively.
Both compare the full-chain seed and run the solver with full and
reconstructed chains on both backends.
The QS SIAM solver-option fixtures also start from regenerated seeds
on both backends. They check truncation and safeguard settings,
annotated and absolute energies, shell averaging, eigensolvers,
and DMNRG and FDM observables against the existing solver references.
They also cover short-chain thermodynamics, Matsubara and real-frequency
algorithms, broadening, final-shell state selection, charge projection,
and HDF5 output with and without density matrices.
The `test1_qs` variants compare the regenerated seed and strict solver
outputs. The two 100-site QS cases use `preccpp=4096` to retain the
Lanczos chain tail through the final site.
The `mpitest1_qs` variants regenerate the Anderson seed and run the FDM
solver on two MPI ranks against the original references.
The three checkpoint workflows also start with freshly generated Anderson
seeds and check restart, density-matrix reuse, and generation consistency.
The `test208_absolute_minimal` and `test209_absolute_truncation` pairs
regenerate the archived `PARAMPRE` inputs and compare absolute-energy
iteration and truncation results.
The four `regr2` pairs generate the local two-channel QS bath and compare
its DMNRG spectra for the archived last-shell and density-matrix settings.
The `nrginit-cpp-complex` cases check the original phase-dependent
hopping models and complex constant-gap fixtures with both backends.
They include baths of up to three channels, local isospin observables,
and complex pairing with deferred normal-chain reconstruction.
The `complex_U1_x` and `complex_U1_y` pairs check Cartesian SIAM fields
along the $x$ and $y$ axes. With `TEST_LONG=ON`, the `complex_SU2_*`
pairs also compare all three single-axis fields and the mixed field,
including the spin along the mixed field and the spin-resolved spectra.
With `SYM_MORE=ON`, the SPU1 cases check seed spin sectors, common and
channel-specific pairing, polarized chains, and anomalous spectra.
Deferred variants reconstruct the normal chain from its star and
use the full pairing block from the seed.
The SPSU2 cases check reduced spin matrices, pairing of both signs,
anomalous spectra, spin susceptibilities, and spin-parity projection.
`nrginit_delta1` compares the paired bath seed at explicit `Nmax=0`
on both backends, including its site-zero coefficient and observables.
The `phonons1_Nph=5` pair runs the archived SPSU2 Anderson model with
one phonon mode. It compares displacement, number, and occupation
projectors with the solver references.
The `template49_ref` pair regenerates the long-chain version of this seed
from the shared local model and compares its original solver outputs.
The `template50_template` pair instantiates the archived SPSU2 phonon
recipes with the native tool and compares its solver results.
The `template50_generate` pair builds a fresh symbolic SPSU2 bundle,
runs the solver, and compares re-instantiation after parameter changes
with a new direct seed.
The `phonons2_Nph1=1_Nph2=2` pair checks the number and displacement
observables for two modes with different cutoffs.
The native Floquet mode cases compare the single-mode and three-mode
SPU1 seeds to the analytic spectrum and check invalid cutoff options.
The `floquet_spu1` pair runs the archived driven Anderson model with
zero-cutoff auxiliary factors and checks its seed and solver results.
The real and complex runtime fixtures regenerate the seed before running
their original solver inputs. The complex pair rotates the drive harmonics
by conjugate phases to exercise complex Floquet matrices.
The four `spsu2_kappa` sign and onsite-energy cases import the archived
chain tables and compare the regenerated bath seed and solver results.
Three complex SPSU2 fixtures and the two `conv_pairing_kappa` cases
also compare the effects of complex normal hopping and pairing.
The eight `conv_rungs` cases import the original diagonal and mixing
coefficients for the QS, QSZ, and polarized QSZ Anderson models. They
compare the regenerated seed and strict solver results.
The `mixchain_spsu2_nrginit` pairs exercise `nrginit++` against the
`mixchain` BCS bath workflow, preserving the pairing-sign comparison.
The `CLEAN`, `ZERO`, and `ZERO/COUPLED` cases check bath-only seeds and
observables in both symmetries. The two-channel `ONE/SIAM` cases check
regular and interleaved iteration with full and deferred Wilson chains.
The long `zero_none` and `zero_p` cases compare the archived two-channel
ZERO seeds and check charge, pairing, and spin observables on both backends.
The `legacy_p_p2` initializer checks the two-channel parity Anderson seed,
including the occupation projectors and local spin matrices. The long
solver fixture exercises iteration from the archived seed.
The `nrginit100_SIDE` and `nrginit101_SIDE_MAGFIELD` cases compare the
side-coupled dot seeds and their occupation and spin correlation matrices
in QS and QSZ on both chain backends. A custom-model check verifies the
hopping parameter precedence and the field energy of the two decoupled dots.
The `legacy_globalop_Q1Q2-QS` and `legacy_globalop_Q1Q2-SPSU2` pairs
compare total and channel-resolved charge matrices and continuous
Fock-space correlations for the two-channel `ONE/SIAM` model. The SPSU2
seed comparison groups the matrix weights within `3.7e-6` to account
for near degeneracies split by the small gap. Individual energies use
the standard tolerance.
The `legacy_chit-SC-spsu2` cases check the total charge and isospin
susceptibilities with full and reconstructed chains. The full-chain
cases also compare the staggered isospin matrices in the seed.
With `TEST_LONG=ON`, `legacy_qs_qs4ch-1` verifies the four-channel
QS bath and the boundary-fermion matrices on both chain backends.
`test503_QS_ref` regenerates the zero-field QS SIAM with a deferred
chain. With `TEST_LONG=ON`, `test511_SPSU2_gap_more`, `legacy_spsu23`,
and `legacy_spsu25` cover the paired SIAM, including anomalous spectra and
finite-temperature observables.
The `nrginit10_calcopq_d2`, `nrginit13_calcopq_d5`, and
`nrginit37_calcopq_d6` seed tests check the local Hamiltonian parts,
the spin-specific NONE doublets, and the SPU1 anomalous `AC_d` doublet.
They compare `ref/data` using their checked-in parameters.
The operator suite also verifies `nrginit11_calcopq_d3`, with a retained
Wilson site and a local self-energy callback, and `nrginit9_calcopq_d1`,
with the recorded SPU1 normal and anomalous doublets.
The `nrginit12_calcopq_d4` seed checks the local double-dot model and its
normal and anomalous self-energy callbacks on both dots.
The paired `test402` cases use the original two-channel Anderson model
and compare its spin-resolved spectra with the archived solver results.
They exercise the local self-energy doublets and their anticommutators
in QSZ and, with `TEST_LONG=ON` and `SYM_ALL=ON`, in DBLQSZ.
The `test47_nrgchain` native case imports the archived `xi`, `zeta`, and
`theta` tables and compares both the QS seed and the solver outputs.
The `test49_template1`, `test51_template2`, and `test53_template3` cases
generate native `data.in` bundles, instantiate them with the archived
tables, and compare the resulting seeds and solver outputs. They set
`Gamma=-999` to use the physical hybridization weight from `theta.dat`.
The Mathematica `nrginit47_GENERATE_TEMPLATE` test compares `data.in` and
the Hamiltonian recipes it references. Three SPSU2 template cases check
the default layout and both external-matrix options.
The Mathematica seed checks for `LRSPIN`, `hook_basis`, and `band=manual_V`
verify exchange parity and singlet–triplet splitting, the sector dimensions
after adding a spin, and the scalar and spin-mixing hybridization spectra.
On both chain backends, the `COMPLEXSDS` and `SDS` (opposite gaps) tests compare the ground-state
energy and the excitation spectrum at each nonnegative spin projection with
those of an independent finite-cluster Hamiltonian.
`pairing_uniform_gaps` (`test/pairing`) runs untruncated NRG from both initializers
and compares the last-shell spectrum with exact diagonalization of a chain with the
same gap on every site: one-channel `bcsgap` and `bcsgap1`, two channels with gaps
of opposite sign, complex gaps, and `ONE/SDS` with `bcsgap2=-bcsgap1` against the
junction in the lead basis. It also checks the refusals (no `data`): `SDS` with
equal nonzero gaps, `bcsgap` with `bcsgap1`, ..., an incomplete set, and `SDSCORRECT`.
The `legacy_qsz2` pair regenerates the two-orbital `SU4` seed and
checks both spin-resolved impurity spectra and the spin and occupation
correlations. The `su4_polarized` checks give the two dots four distinct
spin-resolved bath weights and compare their one-particle levels and ground
energy with analytic results. There is also a Mathematica `MIXING` case.
The `legacy_sl3` pair compares the three-dot spinless seed, occupations,
and both the real-frequency and time-domain spectra of `A_d`.
The `legacy_Himp` pair checks the SIAM impurity and hybridization energy
expectation values. The custom-model test verifies that explicit local
Hamiltonian parts and their `[extra]` substitutions are used in the seed.
The `legacy_sigma_trick_siam_qs` pair compares the composite `B_d` seed
matrix and the self-energy spectra, including both cross correlations
with `A_d`.
The `legacy_conductance_{qs,qsz,spu1}` pairs regenerate the `MAJORANAUPDO`
inputs at zero anomalous hopping and compare the conductance spectra.
The custom-model test verifies a nonzero same-spin term in both parity
sectors. `legacy_conductance_i1_1` covers the SIAM's time-domain integrals,
and the long `legacy_majorana` case exercises explicit SNEG fermions in
a local model with nonzero anomalous hopping.
The ISO, ISO2, and ISOSZ seed cases compare energies and reduced matrix
magnitudes by sector. Their solver cases check the staggered two-channel
phases, the `B_d` self-energy correlator, and spin-resolved spectra in a
local field. `nrginit_cpp_iso_spin_*` compares the response of the sum
of the two site-zero spins along $z$ in QS, QSZ, ISO, ISO2 and ISOSZ,
adding ISOLR, ISO2LR and ISOSZLR with `SYM_ALL`. Two independent,
identical channels admit both isospin sign conventions. A single
untruncated step gives two free dimers, with analytic signed FDM weights,
Matsubara Green functions and shell `T*chi` values.
The model convention cases run the original `.m` inputs,
including an explicit impurity `nnop` in the coupled two-orbital ISO2
model. The two long Yoshida SIAM fixtures use `preccpp=4096` for their
Lanczos chain tails.
The two-channel local-model cases also run QS and QSZ counterparts of
the isospin and reflection fixtures. `conv_iso2lr_2ch_QS` and
`conv_iso2lr_2ch_ISO2` check the doublet callback and its sublattice
phase through the even impurity spectrum. `legacy_iso2` checks the
interdot charge and spin correlations.
With `SYM_ALL=ON`, the U1, NONE, P, and PP cases check the
spin-specific and creation/annihilation Wilson blocks, real pairing,
and per-channel parity. The QSZ4 and SPZ4 cases check spectral
components across the modulo-four spin sectors. Local U1 and QSZ4
models check the additive `SZtot` observable. Deferred cases check
star reconstruction with the same sector and operator conventions.
`conv_globalop_1ch_QSZ` checks the same longitudinal spin using the
archived local-field model. `legacy_spsu1lr4_ref=spsu1` regenerates the
two-channel paired bath that supplies the spin-projection reference.
The LR cases check bath and impurity seeds with mirror parity. The local
model fixtures exercise `lrchain`, `nnop`, and the even impurity
doublet `A_lr` in ISO2LR. The pairing cases check equal gaps on the
two channels and include a deferred normal chain with a full pairing block.
The SU2 and DBLSU2 cases check the two spin-specific isospinors in
each channel. DBLQSZ and DBLISOSZ exercise separate channel
charges and isospins. The local model checks use `lrchain` to
assign orbitals to each channel and check that invalid assignments
or interchannel charge transfer preserve the previous seed.
The spinless cases compare the SL Anderson seed and run the existing
SL and SL3 solver fixtures for one, two, and three channels. They
cover coupled baths, spectral operators, global charges, and
deferred chains. A local SL3 case checks the orbital grouping and
verifies that interchannel hopping preserves the previous seed
when validation fails.
The `test320_QS_ref` pair checks the legacy `spinless=true` projection
of a QS seed, including occupations and density correlations after
QS iteration.
The spinful three-channel cases run the existing QS, QSZ, and ISOSZ
Anderson models with their original Wolfram Language inputs. They
check hybridization to a single channel and unequal hybridizations
to all three channels. They also check the local `SZdz` operator from
`modeloperators.m` and deferred chain reconstruction.
The `QSTZ` and `QSZTZ` cases use the original `nrginit107` through
`nrginit109` model inputs and the three-channel solver convention
fixtures. They compare orbital sectors, the combined Wilson fermion
blocks, bath thermodynamics, and impurity spectra. They include a
local `mtTzDoubletOp` for `d[1]` and deferred chains in both symmetries.
The `nrginit_cpp_qsztz_one_step_*` tests check physical ladder blocks and
signed transverse spectra against the free dimer at zero field and under
field reversal. They also check a spin-resolved doublet callback. With
`TEST_SCIENTIFIC=ON`, `nrginit_cpp_qstz_spin_T02` and
`nrginit_cpp_qstz_spin_T07` generate their seeds from the archived QSTZ model
and compare the spin response against the independent free-fermion result.
The `nrginit_cpp_conv_orbital_3ch_QST_*` and
`nrginit_cpp_conv_orbital_3ch_QJ_*` cases generate the existing bath seeds
and compare their reduced fermion matrices and thermodynamics with the
references for Lanczos and RKPW. With `TEST_SCIENTIFIC=ON`, the
`nrginit_cpp_qst_tensor_spectrum` and `nrginit_cpp_qj_tensor_spectrum`
tests generate the original models and check the orbital-triplet and
fermionic quadruplet peaks against the free two-site bath.
The `nrginit_cpp_legacy_qst_benchmark1_seed_*` entries regenerate the
QST benchmark with spin-1 and orbital-1 impurity states. The
`nrginit_cpp_legacy_spsu2-3ch-*` entries regenerate the five exchange
models covering spin zero and spin one-half, with and without pairing.
Both backends compare the generated seed. The SPSU2 entries also
compare the solver outputs.
The two-channel Kondo tests cover `nrginit105_bcsgap12` with unequal gaps
and `test300_QS_ref`, `test305_SPSU2LR`, `test308_QSLR`,
`legacy_spsu2lr_gap`, and `legacy_spsu2lr_nogap`. Both backends compare
the seeds and run the solver for the five fixtures with solver references.
Eight further two-channel Kondo fixtures exercise U1, DBLSU2, DBLISOSZ,
P, PP, SPU1LR, SU2, and QSZLR. Each backend compares the seed and the
solver outputs, including the longitudinal impurity operator where present.
The custom-model test checks the reduced impurity spin matrix element,
spin-projection sectors, and mirror parity conservation.
The `legacy_sigma_trick_kondo`, `legacy_aniso-xz`, and
`legacy_su2_aniso3` native tests generate anisotropic Kondo seeds and
compare their solver outputs on both backends. The two SU2 cases set
`options=COMPLEX` in their test work directories and stage the archived
`modeloperators.m`. The seed comparison uses matrix norms within each
pair of energy eigenspaces for the real and complex operators.
The built-in `KONDO` cases pair Lanczos and RKPW for the archived
`legacy_model_kondo_*` seeds, longitudinal-field calculations,
`conv_aniso*` cases, and `legacy_chit_*xyz-*` field calculations.
The anisotropy cases check the QSZ4 and SPZ4 transverse spectra and
the U1 and P spin observables. The custom-model test verifies the
Yoshida exchange correction from the spin-half singlet ground energy.
The `legacy_one_jkondonew`, `legacy_one_jkondonew_substeps`,
`legacy_iso_iso2`, `test310_QS_ref`, and `test311_ISOLR` pairs compare
the singly occupied `ONE` Kondo seeds and solver results on Lanczos
and RKPW. The custom-model test checks the projection in QS and QSZ,
including the occupation and creation matrices in the retained basis.
The `legacy_qs_nrg3ch`, `legacy_qsz3`, and `legacy_iso_iso3` pairs
exercise projected three-channel Kondo exchange in QS, QSZ, and ISO.
The `legacy_qsz3` seed comparison groups levels within `2e-8` for
matrix norms and compares each energy with the standard tolerance.
The `legacy_iso2_kondo1` and `legacy_O_fxx` pairs cover the one-channel
projected model and its composite-fermion spectrum. The custom-model
test compares the signed `O_fxx` singlet transition with the boundary
fermion matrix element.
The `SDS_physical` tests run both the built-in `ONE/SDS` and a
[local model](test_long/supercurrent_SDS_physical/model.m) at phases
`0.3 Pi` and `0.5 Pi`, with opposite gaps on every site. For each enabled
full-chain backend they check the signed `jc2`, all 64 seed states, and
all 1,024 states after one solver step against an independent noninteracting
left/right-lead calculation. The `SDS_gap_inputs` cases separately check the
normal limit and reject inconsistent gaps. Native cases need no Wolfram kernel.
With `TEST_LONG=ON`, the `supercurrent_SDS_0.3Pi` and
`supercurrent_SDS_0.5Pi` pairs compare the phase-dependent seeds,
pairing tables (opposite gaps on every site), and signed Josephson
currents on both backends. The custom-model test checks `jc2` against the
ground-energy derivative.
The Mathematica `supercurrent_SDS_0.5Pi_prepare` pair also checks both
backends and that the generated tables hold opposite gaps on every site.
The `legacy_dblsu2_2` and `legacy_dblisosz2` pairs exercise `KONDO2CH`
with separate channel isospins. A separate check verifies unequal
exchange in the two channels. With `TEST_LONG=ON`, the native suite also
runs `legacy_isosz_isosz1`, `legacy_globalop_SZtot1`, `complex1`, and
`test304_PP_more` on both backends. These compare the ISOSZ `O_f` spectra,
the longitudinal global spin, the mixed-axis complex spin response, and
the spin-one `PP` Kondo model with their references.
The `test401*_model=ONE` and `legacy_spsu1lr3` pairs compare
`ONEKONDO2CH` seeds and solver results in QS, QSZ, DBLQSZ, and SPU1LR.
The last fixture includes equal superconducting gaps and channel reflection.
The custom-model test verifies spin-one anisotropy and the ground-state
spin in a complex `FULLBY` field.
The `legacy_model_twokondo1` pair compares QSZ seeds for two impurity
spins. The `legacy_su2_su2_3` and `legacy_su2_su2_4` pairs compare
`TWOKONDO2CH` seeds and solver results, including the first impurity's
composite fermion spectra. Their seed comparison groups levels within
`3.6e-6` for the matrix norms to account for the small transverse-field
splittings. It still compares each energy with the standard tolerance.
The custom-model test verifies that unequal impurity spin sizes both
contribute to the conserved projection and the `SZtot` operator.
The `test42_model_1orb`, `test43_model_2orb`, `test44_model_2orb_U`, and
`test45_model_2orb_JU` variants run the existing Wolfram models with
deferred chain reconstruction and `Tmin`-derived chain length. They compare
the generated seeds and the strict solver outputs. The two-orbital models
cover independent impurities, density coupling, and exchange coupling.
The `nrginit42_discY` and `nrginit43_discC` variants check Yoshida and
Campo–Oliveira seeds. Additional cases check
the Campo–Oliveira star at a fractional twist and the existing twisted
Yoshida cross-spectra from direct, deferred, and template initialization.
The `nrginit45_Ninit=1` and `nrginit45_Ninit=2`
variants compare larger seed clusters with the existing data references.
`test28_Ninit1` and `test29_Ninit2` use the generated clusters with full
and deferred Wilson-chain reconstruction. The `nrginit47_GENERATE_TEMPLATE` variants
reuse the legacy template fixture, check the bundle layout, and compare
`instantiate` and `nrg` results before and after changing model and chain
parameters. The `nrginit2_generate_template` variants also cover the
identity, impurity doublet,
and spin triplet. The seed and solver cases use the enabled Lanczos and RKPW test
backends in separate build-tree directories.
The tests are available with `NRGLJUBLJANA_ENABLE_MATHEMATICA=OFF`.

```sh
cmake --build build --parallel 2
ctest --test-dir build -L '^nrginit-cpp$' --output-on-failure --no-tests=error
```

With `TEST_SCIENTIFIC=ON`, also build the [scientific test tools](scientific/README.md#running-tests).
The native scalar adaptive lanes cover the SIAM calibration, resonant-level
line shape, and derivative inputs from both direct initialization and
template instantiation.

## Independent Chain Backends

Scalar-chain-producing cases are registered as `base_legacy` and `base_rkpw`,
with separate build-tree workdirs and explicit backend selection. Both use
the same immutable source inputs and references; a source directory name,
including a historical `legacy_*` name, does not select the test backend.
RKPW tests neither invoke the production legacy chain implementation nor read
another test's workdir or generated outputs. They remain runnable after legacy
test registrations are removed, provided the shared fixtures, references, and
staging helper are retained. References are not regenerated to obtain agreement.

| CMake option | Default | Effect |
| --- | --- | --- |
| `TEST_CHAIN_LEGACY` | `ON` | Register explicitly pinned legacy cases. |
| `TEST_CHAIN_RKPW` | `ON` | Register independently runnable RKPW cases. |
| `TEST_CHAIN_CROSSCHECK` | `OFF` | Add implementation-to-implementation comparisons only when both backend options are also enabled. |

`chain-legacy` and `chain-rkpw` label independent coverage of that backend.
Only crosschecks use `chain-crosscheck`, `chain-uses-legacy`, and
`chain-uses-rkpw`; they do **not** carry `chain-legacy` or `chain-rkpw`.
Neutral parser, symbolic-template, prepared-data consumer, and default-policy
checks are not duplicated as backend qualification. In particular,
`nrginit_chain_defaults` inspects dispatch without executing chain generation.
Test options do not change production defaults: `tri=old` and
`tridiag_method=lanczos` remain unchanged.

For RKPW-only coverage, add `-DTEST_CHAIN_LEGACY=OFF -DTEST_CHAIN_RKPW=ON`
to the normal configure command, build the affected targets, then inspect and
run the registered independent tests:

```sh
ctest --test-dir build -N -L '^chain-rkpw$'
ctest --test-dir build -L '^chain-rkpw$' --output-on-failure --no-tests=error
```

The source registration inventory below counts cases **per backend**, before
configuration gates; it is not a promised CTest total. Standalone numerical
backend tests, focused initializer contracts below, and the RKPW pipeline add
coverage beyond these paired fixture cases.

| Case group | Source cases per backend | Coverage and gates |
| --- | ---: | --- |
| Initializer producers | 109 | Initializer, model, and template workflows; Mathematica and `SYM_ALL`, with long cases additionally requiring `TEST_LONG`. |
| Tool and mixed workflows | 31 | Scalar-producing `adapt`, `nrgchain`, `instantiate`, `nrgspawn`, and mixed comparisons; symmetry and Mathematica gates apply where needed. |
| Fixed-seed runtime reconstruction | 17 | `chain-fixed-seed`; runtime backend selected independently, committed seed unchanged; symmetry gates apply. This is not matched-backend seed generation. |
| Fresh preparation workflows | 9 | `chain-preparation`; Mathematica required. `base_prepare_legacy` and `base_prepare_rkpw` regenerate `data` before the solver runs: 18 registrations when both backends are enabled. |
| Scientific fixture regeneration | 3 | `scientific` and `chain-generation`; `TEST_SCIENTIFIC`, Python/NumPy, Mathematica, and `SYM_ALL` required: six registrations with both backends enabled. |
| [AutoSym model regressions](scientific/AUTOSYM.md) | 18 | `TEST_SCIENTIFIC`; native initialization for each enabled symmetry, plus Mathematica initialization with `SYM_ALL` and a detected kernel. |
| [AutoSym longer Wilson chains](scientific/AUTOSYM.md#longer-wilson-chains) | 3 | Same initializer gates; basic symmetries suffice, `SYM_MORE` adds `ISO` to the truncated symmetry comparison. |

Use `ctest -N` for the actual enabled coverage. For example, the dedicated RKPW
pipeline is now `nrginit_pipeline_rkpw`, not `nrginit_rkpw_pipeline`; paired
cases use names such as `nrginit0_minimal_rkpw` and `test46_adapt_prepare_rkpw`.

### Staging Contract

`ChainBackendTests.cmake` registers paired cases from `CHAIN_TEST_BACKENDS`
and stages only their declared inputs, not whole result directories. Fixed
seeds and symbolic template inputs may be declared inputs; another backend's
generated data is never one. Source `ref/` directories remain shared and
read-only. `chain-backend.pl` replaces selector keys inside the correct
`[param]` block, inserting missing keys there rather than appending them after
an `[extra]` block. Duplicate selectors or repeated `[param]` blocks fail.

Initializer mode pins `tri=old`/`rkpw` and
`tridiag_method=lanczos`/`rkpw`, retaining an explicit `tri=cpp` or `none`
handoff when the fixture requires it. Tool and runtime modes replace only
`tridiag_method`. Parameter files are staged for inspection at configure time
and restaged before each run; the helper sets `CHAIN_TEST_BACKEND` and refuses
to run in the source fixture directory. Explicit source pins also make manual
runs of copied fixtures independent of future production-default changes.

Keep shared inputs, references, and this helper when deleting obsolete legacy
registrations. `chain_backend_contract` and `chain_registration_contract`
check staging and registration behavior; adding a backend test should not
require new golden output or relaxed tolerances.

### Scalar Star Contracts

`nrgchain21_star_ranges_legacy` and `nrgchain21_star_ranges_rkpw` each use
only their selected backend. They check analytic and table-based bounded
hard gaps, off-grid energy interpolation, retained weight, load mode,
`instantiate` scaling, and rejection of incomplete/unordered tables,
out-of-shell energies, collapsed intervals, and unsupported mesh modes.
Deep ungapped cases use `mMAX=800`, `Nmax=100`: flat densities include
uniform scaling by `1e-200` with linear and Steffen interpolation; a linear
pseudogap reaches down to the minimum positive normal sample without a
density floor in the retained mesh. A separate case checks retained
`theta=3*denorm_min`, combining branch roots before final mass rounding.
No golden files are added or regenerated.

The unit tests separate local root-amplitude arithmetic (`tabulated_density`)
from integral hard-gap mapping and checked atomic FSOL publication
(`adapt_high`). After test inputs are staged in an existing configured build,
build the affected targets and run these groups:

```sh
cmake --build build --target adapt_high tabulated_density adapt nrgchain instantiate --parallel 2
ctest --test-dir build -R '^(adapt_high|tabulated_density)$' \
  --output-on-failure --no-tests=error
ctest --test-dir build -R '^nrgchain(20_rkpw|21_star_ranges)_(legacy|rkpw)$' \
  --output-on-failure --no-tests=error
```

`nrgchain20_rkpw_*` tests calculate/save/load and tool consistency within
each selected backend, not one backend against the other. Exact support
termination remains RKPW-specific. The new Mathematica cases are also paired:

- `nrginit_dmft_empty_*`: normal `Y`/`C` zero-mass shells, inert midpoint energies, analytic moments, and backend-specific support limits.
- `nrginit_hardgap_mapping_*`: retained cutoff weight, physical scaling, energy interpolation, actual table coverage, and negative cases.
- `nrginit_serialization_*`: actual full/`cpp`/`none` writes at bandwidths `1e-20` and `1e-305`, preservation of tiny coefficients, RKPW `CHOP`/`EPSCLIP` rejection, and unchanged legacy clipping.

These registrations require Mathematica, `SYM_ALL`, and the selected backend
test option; they need no C++ solver build. Run the enabled variants with:

```sh
ctest --test-dir build -R '^nrginit_(dmft_empty|hardgap_mapping|serialization)_(legacy|rkpw)$' \
  --output-on-failure --no-tests=error
```

## Scalar Mapping Qualification

The compact `scalar_chain_qualification_legacy` and
`scalar_chain_qualification_rkpw` tests use precision-converged independent
oracles for non-flat stars, with separate cutoff and finite-resolvent checks.
`TEST_CHAIN_QUALIFICATION_EXTENDED=ON` enables an opt-in acceptance sweep,
independent of `TEST_LONG`. Only RKPW hop index 19 of the exact `gap_large_lambda`
case is advisory when it exceeds the unchanged `2e-12` target; all other
hops/onsites, finite/positive checks, and reference convergence remain fatal.
Legacy is unchanged. This provisional engineering target comes from earlier
tests, not theory/papers or a demonstrated physics requirement. The exception
is not a numerical fix, global tolerance relaxation, or `WILL_FAIL` inversion.
See [the qualification contract and measured limit](CHAIN_QUALIFICATION.md)
for `known_gap_hop` TSV rows and JSON `advisories`/`passed-with-advisories`.
Platform rounding may meet the target without an advisory; success neither
proves a universal `2e-12` bound nor recommends a default switch.

The optional scientific suite adds [asymmetric finite-star frontend checks](scientific/STAR.md)
with a nontrivial seed and a direct noninteracting impurity Green-function
reference. These complement, rather than replace, ordinary golden regressions.

## Scientific Validation

The [`scientific/` suite](scientific/README.md) is opt-in with
`-DTEST_SCIENTIFIC=ON` and requires Python >=3.10 and NumPy >=1.26,<3 in
CMake's selected interpreter. Its 12 untruncated SIAM comparisons use
prepared inputs and a model-driven NumPy ED reference. They need no Wolfram
kernel and do not exercise chain generation. The separately gated
`scientific_prepare_*_legacy` and
`scientific_prepare_*_rkpw` tests each generate a fresh candidate and run all
four temperature/mode comparisons against the same ED oracle. `--check`
does not modify committed data or historical provenance.

The [truncated-chain tests](scientific/README.md#truncated-chain-spectra-and-thermodynamics)
run `nrg` on prepared inputs and compare spectra and thermodynamics with
independent shell calculations and analytical identities. Select them with
`-R '^scientific_lehmann_'`.

After following the suite's setup instructions, run all enabled scientific
tests that do not generate chains with:

```sh
ctest --test-dir build -L '^scientific$' -LE '^chain-generation$' \
  --output-on-failure --no-tests=error
```

The suite guide documents model conventions, exact test names, tolerances,
preserved run artifacts, and validation limits. Omit `-LE` to include enabled
generation tests. The regression policies below do not apply to its ED
comparisons.

## Components

| File | Purpose |
| --- | --- |
| `mycomp.pl` | Compare two nonempty text files field by field, with absolute and relative numerical tolerances. |
| `compare.pl` | Compare a reference directory with an actual-results directory and dispatch semantic validators. |
| `mycomp-ignoresigns.pl` | Run `mycomp.pl` with sign-insensitive comparison enabled. |
| `compare-ignoresigns.pl` | Run `compare.pl` with sign-insensitive comparison enabled. |
| `PhysicalOutput.pm` | Define which result filenames are physical or spectral outputs. |
| `clean-physical-output.pl` | Remove stale classified outputs and `DONE` before a regression run. |
| `scripts/comparators.t` | Exercise the comparison tools as an executable contract test. |

## Regression workflow

The main NRG test runners use the following lifecycle:

1. Remove stale physical outputs and the previous `DONE` marker.
2. Run the executable in the test's build-directory working tree.
3. Require the executable to produce a fresh `DONE` marker.
4. Compare generated files with the source test's `ref/` directory using
   `compare.pl --strict`.

Tool tests usually invoke `compare.pl` without `--strict`. Initializer-only
tests use `compare-ignoresigns.pl` where basis-vector gauge choices can change
signs. Some specialized tests use direct `mycomp.pl`, `cmp`, or `diff` calls.
The two-orbital `nrginit++` fixtures, the QSTZ and QSZTZ `A_d` fixtures, and
the QSZTZ indexed-orbital fixture compare seed energies, chain coefficients,
and the Frobenius norm of each operator submatrix between degenerate
eigenspaces. The norm is invariant under a change of basis within either
eigenspace. The tests use the standard numeric comparison tolerances.

The solver-option tests reuse prepared seeds. They check the shell scale in
`energies.nrg` and `states.nrg`, the truncation cutoff for both `keepall`
parities, and the final-shell `n_d` matrix in `raw.h5`. The HDF5 control
keeps `h5raw=true` with `h5ops=false`.

## Text comparison

### Invocation

```sh
test/mycomp.pl [OPTIONS] EXPECTED ACTUAL
```

| Option | Meaning |
| --- | --- |
| `--atol VALUE` | Set the absolute tolerance for ordinary fields. Default: `1e-12`. |
| `--rtol VALUE` | Set the relative tolerance for ordinary fields. Default: `1e-5`. |
| `--first-atol VALUE` | Set a separate absolute tolerance for the first whitespace-separated field. By default it inherits `--atol`. |
| `--first-rtol VALUE` | Set a separate relative tolerance for the first whitespace-separated field. By default it inherits `--rtol`. |
| `--check-comments` | Compare comment records instead of ignoring them. |
| `--ignore-signs` | Permit the sign relaxations described below. |

All tolerance values must be finite, representable, and nonnegative.

### Records and fields

Blank lines are ignored. A line whose first non-whitespace character is `#`
is ignored unless `--check-comments` is active. Even when comments are checked,
each input must contain at least one noncomment data record.

Comparable records are paired in order. Each record is split into
whitespace-separated fields. The files must have the same number of records
and the paired records must have the same number of fields.

The supported field forms are:

| Form | Comparison |
| --- | --- |
| `1.25`, `-3e-8` | Finite real-number comparison. |
| `(1.25,-3e-8)` | Componentwise finite complex-number comparison. |
| `label=1.25` | The label must match exactly; the payload is compared numerically. |
| `label=(1,2)` | The label must match exactly; both components are compared numerically. |
| Other text | Exact text comparison after whitespace tokenization. |

NaN, infinity, overflow, nonzero values that silently underflow to zero, and
recognized malformed numeric or complex forms are input errors. They never
compare equal, even if the same invalid spelling occurs in both files. Tokens
that do not match a recognized numeric or invalid-numeric form are treated as
text and compared exactly.

### Numerical rule

For expected value `e` and actual value `a`, define

```text
difference = abs(a - e)
scale      = max(abs(a), abs(e))
limit      = atol + rtol * scale
```

The values match when `difference <= limit`. The rule is symmetric: exchanging
the expected and actual operands does not change the result. Complex values use
the same rule independently for their real and imaginary components.

The absolute term handles zero and near-zero values. If the expected value is
exactly zero and `rtol < 1`, the largest accepted actual magnitude is

```text
atol / (1 - rtol)
```

This is slightly larger than `atol` because the relative term uses the larger
operand. For example, the generic defaults accept approximately
`1.0000100001e-12` against zero.

There is no separate rule saying that any two individually small values are
equal. Their difference must still satisfy the formula. Thus `8e-13` and
`-8e-13` fail with the generic defaults because their difference is `1.6e-12`.
References for quantities that mathematically must vanish should use a literal
zero when possible.

The fixture-local [zero-U1 Matsubara contract](models/zero_u1/README.md) handles
two historical fermionic Matsubara tables whose real parts are analytically
zero. Both backends enforce the same `abs(Re G) <= 1e-12` bound rather than
reproduce old signed roundoff. Frequencies and imaginary parts retain their
usual golden comparisons and additionally pass an independent analytic
oracle. No golden files or `.tol` overrides change; this is not a general
relaxation of spectral tolerances.

### Sign-insensitive comparison

With `--ignore-signs`, real fields are compared using their absolute values.
For a complex field, either the original value or one whole-complex sign flip
may match:

```text
(real, imaginary) ~= (actual_real, actual_imaginary)
(real, imaginary) ~= (-actual_real, -actual_imaginary)
```

Independent component sign changes and arbitrary phase changes are not
accepted. Labels and textual fields still match exactly.

### Diagnostics and status

`mycomp.pl` reports at most the first ten differing fields, while retaining the
overall difference count.

| Status | Meaning |
| ---: | --- |
| `0` | The files match. |
| `1` | Valid inputs contain one or more differences. |
| `2` | Usage, file, or numeric-input error. |

## Directory comparison

### Invocation

```sh
test/compare.pl [OPTIONS] REF_DIR
```

| Option | Meaning |
| --- | --- |
| `--actual DIR` | Read actual results from `DIR`. Default: current directory. |
| `--exclude FILE` | Exclude one exact top-level filename. May be repeated. This is not a glob. |
| `--ignore-signs` | Forward sign-insensitive behavior to ordinary text comparisons. |
| `--strict` | Enable physical-output classification, strict comments, class-specific tolerances, and detection of unreferenced physical outputs. |

Reference directories are flat. Their entries must be regular files; nested
directories are rejected. Hidden files and filenames containing spaces or
shell metacharacters are supported.

Each ordinary reference file must have a same-named regular file in the actual
directory. Ordinary text references are passed to `mycomp.pl`. Golden `.bin`
and `.h5` references are prohibited because such outputs must use semantic
validation instead.

Without `--strict`, additional actual-side files are ignored. With `--strict`,
an additional actual-side file fails only if `PhysicalOutput.pm` classifies its
name as a physical output. Inputs, logs, and other unclassified files remain
outside that census.

### Built-in tolerance policies

`compare.pl` selects the following text-comparison policy before applying an
optional per-reference override:

| Mode | Fields | `atol` | `rtol` |
| --- | --- | ---: | ---: |
| Generic or non-strict | All | `1e-12` | `1e-5` |
| Strict, unclassified file | All | `1e-12` | `1e-5` |
| Strict, nonspectral physical output | All | `1e-9` | `1e-5` |
| Strict spectral text output | First field | `1e-12` | `1e-5` |
| Strict spectral text output | Remaining fields | `1e-12` | `2e-2` |

For spectral tables, the first field is normally the frequency or temperature
grid. It remains tightly checked while dependent values may vary by roughly two
percent. "First" means the first whitespace-separated field, not the first
field recognized as numeric.

Strict mode is structurally stricter but not numerically tighter in every
case. Compared with generic mode, it uses a larger absolute tolerance for
nonspectral physical outputs and a larger relative tolerance for spectral
dependent values.

## Per-reference tolerance files

An ordinary text reference may have a companion named `FILENAME.tol` in the
same reference directory:

```text
ref/FILENAME
ref/FILENAME.tol
```

The companion is reference metadata. It is not compared with an actual-side
file, and no `FILENAME.tol` should be generated in the actual directory.
Direct `mycomp.pl` calls do not discover companions; discovery belongs to
`compare.pl`.

### Format

A single number overrides only the absolute tolerance:

```text
# Permit platform-dependent residue around zero.
1e-9
```

Two numbers override the absolute and relative tolerances, in that order:

```text
# Absolute tolerance, then relative tolerance.
1e-11 5e-4
```

The two values may also occur on separate lines:

```text
# Absolute
1e-11

# Relative
5e-4
```

Blank lines and full-line comments whose first non-whitespace character is `#`
are ignored. Inline comments are not supported. After removing blank and
comment lines, the file must contain exactly one or two whitespace-separated
numeric tokens. The values obey the same finite, representable, nonnegative
requirements as command-line tolerances.

### Precedence

Tolerance policy is resolved in this order:

1. Start with the generic `mycomp.pl` defaults.
2. Apply strict physical or spectral defaults when applicable.
3. Replace `atol` with the first companion value.
4. Replace `rtol` only when the companion supplies a second value.

For a strict spectral text output, the companion applies to fields after the
first field. The first-field grid policy remains fixed at `atol=1e-12` and
`rtol=1e-5` and cannot be loosened by `FILENAME.tol`.

For generic and strict nonspectral physical comparisons, the effective
companion tolerances apply to every field. Sign-insensitive comparison and
strict comment checking remain active independently of tolerance overrides.

### Association and errors

The lowercase `.tol` suffix is reserved for comparison metadata in reference
directories. Every active companion must name an existing ordinary text
reference after removing one `.tol` suffix.

The following are configuration errors with status `2`:

- an empty or malformed companion;
- more than two values;
- invalid, negative, nonfinite, overflowing, or underflowing values;
- an orphan companion without a matching ordinary reference;
- a companion targeting an output declared in `.physical-outputs`;
- a companion targeting a `.bin` or `.h5` reference;
- recursive metadata names such as `FILENAME.tol.tol`.

An actual-side `.tol` file is never consulted and cannot change comparison
policy.

`--exclude FILENAME` excludes both the reference and its companion. Explicitly
excluding only `FILENAME.tol` disables the override while leaving `FILENAME` to
be compared with the normal policy. Excluded companions are not parsed.

## Physical-output classification

`PhysicalOutput.pm` recognizes these exact basenames:

```text
absolute_energies.dat
annotated.dat
custom
customfdm
customfloquet
dhdz-states.dat
energies.nrg
impurity_entanglement.dat
raw-dm.h5
raw.h5
report.nrg
states.nrg
subspaces.dat
td
tdfdm
tdnrg_echo.dat
tdnrg_work.bin
```

It also recognizes case-sensitive spectral basenames with one of these
prefixes and a `.bin`, `.h5`, or `.dat` suffix:

```text
chit_ corr_ gt_ i1t_ i2t_ orbspin_ spec_ specq_ spin_
```

The classifier controls four behaviors:

1. Strict text-comparison tolerances and comment checking.
2. Detection of unreferenced physical outputs under `--strict`.
3. Which filenames may be declared in `.physical-outputs`.
4. Which stale files `clean-physical-output.pl` removes.

When a new generated physical-output filename is introduced, update the
classifier and its contract tests rather than duplicating filename knowledge in
individual runners.

## Semantic output validation

Some outputs are unsuitable for checked-in golden bytes. A reference directory
can declare these in `.physical-outputs`. Each nonblank, noncomment line has the
form:

```text
VALIDATOR FILENAME
```

Example:

```text
# Native real spectral records and adaptive HDF5 spectral records
binary-real spec_FT_dens_d-d.bin
hdf5 spec_FDM_dens_d-d.h5

# HDF5 density-matrix output
hdf5 raw.h5
```

Manifest filenames must be classified physical-output basenames. A declaration
cannot duplicate an ordinary reference or another declaration. Excluded
filenames are not validated. Manifest processing is active with or without
`--strict`.

Semantic validators check that generated data is structurally usable; they do
not compare its numerical values against a reference dataset.

| Validator | Compatible output | Validation performed |
| --- | --- | --- |
| `binary-real` | Spectral `.bin` | Nonempty native records of two `double` values; complete records and finite values. |
| `binary-complex` | Spectral `.bin` | Nonempty native records of three `double` values; complete records and finite values. |
| `tdnrg-work` | `tdnrg_work.bin` | Two finite text columns, nondecreasing signed work and nonnegative probabilities summing to one within `1e-8`. |
| `hdf5` | `.h5` | `h5dump` can decode the file, at least one dataset exists, and the dump contains no NaN or infinity tokens. |
| `subspaces` | `subspaces.dat` | Iteration grammar, increasing iterations, row counts, invariant arity and uniqueness, and `kept <= total`. |
| `states` | `states.nrg` | Iteration and subspace grammar, finite energies and vectors, dimensions, vector counts, coefficient kind, and orthonormality. |

The state validator requires the printed `norm-1` magnitude to be at most
`1e-8`. Recomputed squared norms may differ from one by at most `1e-4`, and
pairwise inner-product magnitudes may be at most `1e-4`.

When an ordinary `energies.nrg` reference is active, the state validator also
requires the actual state dump to cover the same actual energy-dump iterations,
subspaces, eigenvalue counts, ordering, and canonicalized energies. The
ordinary `energies.nrg` file is independently compared with its reference using
the selected text tolerances. Excluding `energies.nrg` disables this additional
state-to-energy correlation.

The HDF5 validator requires an executable `h5dump` in `PATH`. Missing validator
tooling is a configuration/environment error, not a numerical mismatch.

## Stale-output cleanup

```sh
test/clean-physical-output.pl
```

The cleaner accepts no arguments and operates in the current directory. It
removes `DONE` and regular entries classified by `PhysicalOutput.pm`. It does
not remove `data`, `param`, logs, reference metadata, or arbitrary unclassified
files. It refuses to recursively remove an output-like directory.

Running cleanup before the executable prevents stale results or a stale `DONE`
marker from making a failed calculation appear successful.

## Wrapper scripts

`mycomp-ignoresigns.pl` and `compare-ignoresigns.pl` are thin wrappers. They add
`--ignore-signs`, forward all remaining arguments, and replace themselves with
the underlying comparator. They do not implement a separate parser or
tolerance policy.

## Adding a regression reference

For an ordinary deterministic text output:

1. Add the expected file under the case's `ref/` directory.
2. Use the standard tolerance policy unless the output has a demonstrated,
   domain-specific numerical requirement.
3. If needed, add `FILENAME.tol` with the narrowest suitable absolute and
   optional relative tolerance.
4. Prefer a literal zero in the reference for quantities that mathematically
   vanish.
5. Run the individual regression and the comparator contract test.

For binary, HDF5, or nondeterministic structural output, add an appropriate
`.physical-outputs` declaration instead of committing a golden binary file.
Add a new validator only when the existing validators cannot express the
required invariant.

When adding a new physical-output basename or spectral naming family, update
`PhysicalOutput.pm`, cleanup expectations, strict extra-output tests, and any
manifest compatibility rules together.

## Testing the comparison tools

The primary contract test is registered with CTest as `comparator_contract`.
From the repository root, run:

```sh
ctest --test-dir build -R '^comparator_contract$' --output-on-failure
```

It can also be run directly without a configured build tree:

```sh
perl test/scripts/comparators.t test
```

The contract covers text parsing, tolerance boundaries, nonfinite and
unrepresentable inputs, sign handling, companion tolerance files, strict-mode
policies, special filenames, exclusions, semantic manifests, state-vector
consistency, and stale-output cleanup.

Useful syntax checks are:

```sh
perl -c test/mycomp.pl
perl -c test/compare.pl
perl -c test/scripts/comparators.t
```

## Suite-local comparison helpers

`tools/integ/check_scalar.pl` is a specialized integration-test helper. It
requires explicit absolute and relative tolerances and exactly one finite
numeric scalar in each input. It uses the same combined tolerance formula but
does not provide the record grammar, first-field policy, sidecar discovery, or
directory semantics of the central comparators.

Tests that invoke system `cmp` or `diff` intentionally require exact bytes or
text and are not governed by the tolerance policies in this document.
