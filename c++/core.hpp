#ifndef _core_hpp_
#define _core_hpp_

#include <cstddef>
#include <set>
#include <algorithm>
#include <cmath>
#include <complex>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
#include <numeric>
#include <ostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <optional>

#include <range/v3/all.hpp>

#include "constants.hpp"
#include "traits.hpp"
#include "invar.hpp"
#include "eigen.hpp"
#include "operators.hpp"
#include "floquet.hpp"
#include "subspaces.hpp"
#include "store.hpp"
#include "step.hpp"
#include "stats.hpp"
#include "spectral.hpp"
#include "coef.hpp"
#include "tridiag.hpp"
#include "diag.hpp"
#include "symmetry.hpp"
#include "matrix.hpp"
#include "recalc.hpp"
#include "read-input.hpp"
#include "spectrum.hpp"
#include "algo.hpp"
#include "dmnrg.hpp"
#include "splitting.hpp"
#include "output.hpp"
#include "oprecalc.hpp"
#include "measurements.hpp"
#include "truncation.hpp"
#include "diag_mpi.hpp"
#include "diag_openmp.hpp"
#include "diag_serial.hpp"
#include "h5.hpp"
#include "io.hpp"
#include "z_derivative.hpp"

#include <fmt/format.h>
#include <fmt/color.h>

namespace NRG {

using std::string_literals::operator""s;

// Determine the ranges of index r
template<scalar S>
SubspaceDimensions::SubspaceDimensions(const Invar &I, const InvarVec &ancestors_, const DiagInfo<S> &diagprev,
                                       const Symmetry<S> &Sym, const bool ignore_inequality) : ancestors(ancestors_) {
  for (const auto &[i, anc] : ancestors_ | ranges::views::enumerate) {
    const bool coupled = Sym.triangle_inequality(I, anc, Sym.QN_subspace(i));
    append_dimension(coupled || ignore_inequality ? diagprev.size_subspace(anc) : 0);
  }
  // The triangle inequality test here is *required*. There are cases where a candidate subspace exists (as generated
  // from the In vector as one of the "combinations"), but it is actually decoupled from space I, because the
  // triangle inequality is not satisfied. [Set ignore_inequality=true to disable the check for testing purposes.]
}

// Determine the structure of matrices in the new NRG shell
template<scalar S>
SubspaceStructure::SubspaceStructure(const DiagInfo<S> &diagprev, const Symmetry<S> &Sym) {
  if (Sym.uses_explicit_fusion()) {
    for (const auto &[ancestor, eig] : diagprev) {
      const auto dim = eig.getnrstored();
      if (dim == 0) continue;
      for (const auto &[child, local, copy] : Sym.fusion_products(ancestor))
        (*this)[child].append({ancestor, local, copy}, dim);
    }
    return;
  }
  for (const auto &I : new_subspaces(diagprev, Sym))
    (*this)[I] = SubspaceDimensions{I, Sym.ancestors(I), diagprev, Sym};
}

// Subspaces for the new iteration
template<scalar S>
auto new_subspaces(const DiagInfo<S> &diagprev, const Symmetry<S> &Sym) {
  std::set<Invar> subspaces;
  for (const auto &I : diagprev.subspaces()) {
    const auto all = Sym.new_subspaces(I);
    const auto non_empty = all | ranges::views::filter([&Sym](const auto &In) { return Sym.Invar_allowed(In); }) | ranges::to<std::vector>();
    std::copy(non_empty.begin(), non_empty.end(), std::inserter(subspaces, subspaces.end()));
  }
  return subspaces;
}

template<scalar S>
auto hamiltonian(const Step &step, const Invar &I, const Opch<S> &opch, const Coef<S> &coef,
                 const DiagInfo<S> &diagprev, const Output<S> &output, const SubspaceDimensions &rm, const Symmetry<S> &Sym, const Params &P,
                 const bool write_h5 = true) {
  const auto &anc = rm.ancestor_labels();
  const auto dim = rm.total();
  nrglog('i', std::endl << "Subspace (" << I << ") dim=" << dim); // skip a line
  if (P.logletter('s')) {
    std::cout << "Ancestors of (" << I << "): ";
    rm.info();
  }
  auto h = zero_matrix<S>(dim);
  for (const auto i : range0(rm.combs())) {
    const auto range = rm.view(i);
    for (const auto & [n, r] : range | ranges::views::enumerate)
      h(r,r) = P.nrg_step_scale_factor() * diagprev.at(anc[i]).values.corr(n); // H_{N+1}=\lambda^{1/2} H_N+\xi_N (hopping terms)
  }
  Sym.make_matrix(h, step, rm, I, anc, opch, coef);  // Symmetry-type-specific matrix initialization steps
  if (P.logletter('m')) dump_matrix(h);
  if (write_h5 && P.h5raw && (P.h5all || (P.h5last && step.last())) && P.h5ham) {
#if NRG_ENABLE_APP_OPENMP
#pragma omp critical(nrgljubljana_h5raw)
#endif
    h5_dump_matrix(*output.h5raw, std::to_string(step.ndx()+1) + "/hamiltonian/" + I.name() + "/matrix", h);
  }
  return h;
}

template<scalar S>
auto load_or_compute_diag(const Step &step, const Operators<S> &operators, const Coef<S> &coef, Stats<S> &stats, const DiagInfo<S> &diagprev,
                          Output<S> &output, const TaskList &tasklist, const SubspaceStructure &substruct, const Symmetry<S> &Sym, DiagEngine<S> *eng, MemTime &mt,
                          const Params &P, const DiagParams &DP) {
  if (step.nrg()) {
    if (!P.resume_iteration(step.ndx())) {
      const auto section_timing = mt.time_it("diag");
      return eng->diagonalisations(step, operators.opch, coef, diagprev, output, tasklist, substruct, DP, Sym, P);
    }
    std::cout << "Loading checkpoint for iteration " << step.ndx() << '.' << std::endl;
    if (P.h5raw && P.h5ham && (P.h5all || (P.h5last && step.last())))
      for (const auto &[dim, I] : tasklist.get())
        static_cast<void>(hamiltonian(step, I, operators.opch, coef, diagprev, output, substruct.at(I), Sym, P));
    DiagInfo<S> diag(step.ndx(), P, false);
    for (const auto &[I, required] : DP.min_states)
      if (required && (!diag.contains(I) || diag.at(I).getnrstored() < required))
        throw std::runtime_error(fmt::format("Checkpoint for iteration {} has too few eigenvectors in sector {}; "
                                             "start with a fresh checkpoint directory", step.ndx(), I.str()));
    if (Sym.uses_explicit_fusion()) {
      if (diag.size() != tasklist.get().size())
        throw std::runtime_error("Checkpoint sectors disagree with the current fusion layout");
      for (const auto &[I, eig] : diag) {
        const auto &layout = substruct.at(I);
        if (eig.getdim() != layout.total() || eig.U.size() != layout.combs())
          throw std::runtime_error("Checkpoint blocks disagree with the fusion layout in sector " + I.name());
      }
    }
    return diag;
  }
  auto diag = DiagInfo<S>(step.ndx(), P, P.remove_consumed_files());
  for (auto &eig : diag.eigs()) eig.values.set_shell_offset(stats.shell_offsets[step.ndx()]);
  return diag;
}

template<scalar S>
void initialize_diag_energy_reference(const Params &P, Stats<S> &stats, DiagInfo<S> &diag) {
  if (P.floquet)
    stats.Egs = 0.0;
  else
    stats.Egs = diag.find_Egs();
  diag.set_shift_Egs(stats.Egs);
}

template<scalar S>
void fix_diag_splittings(DiagInfo<S> &diag, const Params &P) {
  Clusters<S>{diag, P.fixeps, P};
}

template<scalar S>
void prepare_floquet_for_truncation(const Step &step, Operators<S> &operators, Stats<S> &stats, DiagInfo<S> &diag,
                                    const SubspaceStructure &substruct, Oprecalc<S> &oprecalc, const Params &P) {
  split_in_blocks(diag, substruct, false); // false = don't discard
  const auto scale = step.scale();
  const auto physical_Omega = P.floquet_omega();
  const auto Omega = physical_Omega / scale;
  if (!std::isfinite(Omega) || Omega <= 0.0)
    throw std::invalid_argument("Scaled Floquet Omega must be finite and positive");
  nrglog('0' , "Omega=" << physical_Omega << " rescaled=" << Omega);
  const auto mnew = oprecalc.recalculate_operator_m(operators, step, diag, substruct);
  if (P.logletter('1'))
    dump_diagonal_op("m", mnew, 0);
  const auto prepared = calculate_floquet_criteria(diag, mnew, Omega, P.floquet_mode_bounds());
  for (auto &[I, eig] : diag) {
    if (P.logletter('2') || P.logletter('3'))
      std::cout << "Floquet: subspace " << I << std::endl;
    const auto &criteria = prepared.values.at(I);
    for (size_t i = 0; i < eig.values.size(); i++) {
      const auto e = eig.values.raw(i);
      const auto m = mnew.at(Twoinvar(I, I))(i, i);
      const auto mOmega = std::real(m) * Omega;
      const auto e0 = e - mOmega;
      const auto x = criteria[i];
      nrglog('2', "i=" << i << " e=" << e << " m=" << m << " e0=e-m*Omega=" << e0 << " x=" << x);
      nrglog('3', "rs i=" << i << " e=" << e*scale << " m=" << m << " e0=e-m*Omega=" << e0*scale << " x=" << x*scale);
      eig.values.set_crit(i, x);
    }
  }
  stats.Egs = prepared.minimum_energy;
  std::cout << "Egs=" << stats.Egs << std::endl;
  diag.sort_by_c();
  const auto Clw = diag.find_Clw();
  std::cout << "Clw=" << Clw << std::endl;
  diag.shift(stats.Egs, Clw);
  if (P.logletter('4'))
    diag.report(true);
}

// Parameters of the diagonalisation of this step. In the last step, all states are computed if they are all kept.
inline DiagParams diag_params_for_step(const Step &step, const Params &P) {
  return DiagParams(P, step.last() && P.keep_all_states_in_last_step() ? 1.0 : double(P.diagratio));
}

// First pass of a partial diagonalisation: compute all eigenvalues and determine the truncation, which gives the
// number of states required in each subspace. The second pass computes at least this many eigenpairs, so the
// truncation never needs states that were not computed. Returns the eigenvalues (without eigenvectors), which are
// also used for the thermodynamics (td) of the step.
template<scalar S>
DiagInfo<S> required_states_for_truncation(const Step &step, const Operators<S> &operators, const Coef<S> &coef, const DiagInfo<S> &diagprev,
                                           Output<S> &output, const TaskList &tasklist, const SubspaceStructure &substruct, const Symmetry<S> &Sym, DiagEngine<S> *eng,
                                           MemTime &mt, const Params &P, DiagParams &DP) {
  auto values_DP = DP;
  values_DP.values_only = true;
  auto values = [&] {
    const auto section_timing = mt.time_it("diag values");
    return eng->diagonalisations(step, operators.opch, coef, diagprev, output, tasklist, substruct, values_DP, Sym, P);
  }();
  values.set_shift_Egs(values.find_Egs());
  fix_diag_splittings(values, P);
  auto Cmax = highest_retained(step, values, P);
  // The backward diagnostic starts from the entire ground space, including discarded states.
  // Request their vectors here without raising the physical cutoff in truncate_prepare().
  if (P.discarded_weight_sweep() && step.ndx() - step.firstndx() >= P.discarded_weight_n0)
    Cmax = std::max(Cmax, double(P.grouptol));
  for (const auto &[I, eig] : values)
    DP.min_states[I] = ranges::count_if(eig.values.all_crit(), [Cmax](const double c) { return c <= Cmax; });
  return values;
}

// With partial diagonalisation, 'all_values' receives all eigenvalues of the step (see
// required_states_for_truncation()); the eigenvalue pass is also done for a step loaded from a checkpoint, so that td
// is the same as in the original run.
template<scalar S>
auto do_diag(const Step &step, Operators<S> &operators, const Coef<S> &coef, Stats<S> &stats, const DiagInfo<S> &diagprev,
             Output<S> &output, const TaskList &tasklist, const SubspaceStructure &substruct, Oprecalc<S> &oprecalc,
             const Symmetry<S> &Sym, DiagEngine<S> *eng, MemTime &mt, const Params &P, std::optional<DiagInfo<S>> &all_values,
             TruncationDecision *decision = nullptr) {
  step.infostring();
  if (!coef.matrix_chain) Sym.show_coefficients(step, coef);
  auto DP = diag_params_for_step(step, P);
  all_values.reset();
  if (step.nrg() && DP.partial())
    all_values = required_states_for_truncation(step, operators, coef, diagprev, output, tasklist, substruct, Sym, eng, mt, P, DP);
  auto diag = load_or_compute_diag(step, operators, coef, stats, diagprev, output, tasklist, substruct, Sym, eng, mt, P, DP);
  if (diag.loaded_from_checkpoint()) {
    if (step.nrg()) stats.Egs = diag.checkpoint_Egs();
    return diag;
  }
  initialize_diag_energy_reference(P, stats, diag);
  fix_diag_splittings(diag, P);
  if (P.floquet)
    prepare_floquet_for_truncation(step, operators, stats, diag, substruct, oprecalc, P);
  if (truncate_prepare(step, diag, Sym.multfnc(), P, decision)) stats.keep_limited.push_back(step.get_trueN());
  return diag;
}

// Operator sumrules
template<scalar S, typename F> 
auto norm(const MatrixElements<S> &m, const Symmetry<S> &Sym, F factor_fnc, const int SPIN) {
  weight_traits<S> sum{};
  for (const auto &[II, mat] : m) {
    const auto & [I1, Ip] = II;
    if (!Sym.check_SPIN(I1, Ip, SPIN)) continue;
    sum += factor_fnc(Ip, I1) * frobenius_norm(mat);
  }
  return 2.0 * sum.real(); // Factor 2: Tr[d d^\dag + d^\dag d] = 2 \sum_{i,j} A_{i,j}^2 !!
}

template<scalar S>
void operator_sumrules(const Operators<S> &a, const Symmetry<S> &Sym) {
  // We check sum rules wrt some given spin (+1/2, by convention). For non-spin-polarized calculations, this is
  // irrelevant (0).
  const int SPIN = Sym.isfield() ? 1 : 0;
  for (const auto &[name, m] : a.opd)
    std::cout << "norm[" << name << "]=" << norm(m, Sym, Sym.SpecdensFactorFnc(), SPIN) << std::endl;
  for (const auto &[name, m] : a.opq)
    std::cout << "norm[" << name << "]=" << norm(m, Sym, Sym.SpecdensquadFactorFnc(), 0) << std::endl;
  for (const auto && [i, ch] : a.opch | ranges::views::enumerate)
    for (const auto && [j, m] : ch | ranges::views::enumerate)
      std::cout << "norm[f," << i << "," << j << "]=" << norm(m, Sym, Sym.SpecdensFactorFnc(), SPIN) << std::endl;
}

template<scalar S>
void finalize_nrg_iteration_metadata(const Step &step, Stats<S> &stats, DiagInfo<S> &diag, const Params &P) {
  stats.update(step);
  for (auto &eig : diag.eigs()) {
    eig.values.set_scale(step.scale());
    eig.values.set_T_shift(stats.total_energy);
  }
}

template<scalar S>
void persist_nrg_iteration_outputs(const Step &step, Stats<S> &stats, DiagInfo<S> &diag, Output<S> &output,
                                   const SubspaceStructure &substruct, const Symmetry<S> &Sym, Params &P,
                                   const DiagInfo<S> *all_values = nullptr) {
  if (P.store_unitaries() && !diag.loaded_from_checkpoint())
    diag.save(step.ndx(), P, stats.Egs);
  perform_basic_measurements(step, diag, Sym, stats, output, P, all_values);
  if (P.h5raw && (P.h5all || (P.h5last && step.last()))) {
    diag.h5save(*output.h5raw, std::to_string(step.ndx()+1) + "/eigen/", P.h5vectors);
    if (P.h5U)
      h5save_blocks(*output.h5raw, std::to_string(step.ndx()+1) + "/U/", diag, substruct);
  }
}

template<scalar S>
void archive_iteration_state(const Step &step, const DiagInfo<S> &diag, const SubspaceStructure &substruct,
                             ThermoStore<S> &store, BackiterStore &store_all) {
  store_all[step.ndx()] = BackiterSubs(diag, substruct);
  // Both parities can enter a fixed total sector through the environment.
  store[step.ndx()] = ThermoSubs<S>(diag, step.last());
}

template<scalar S>
void recalculate_and_measure(const Step &step, Operators<S> &operators, Stats<S> &stats, DiagInfo<S> &diag,
                             Oprecalc<S> &oprecalc, Output<S> &output, const SubspaceStructure &substruct,
                             const ThermoStore<S> &store, const Symmetry<S> &Sym, MemTime &mt, const Params &P, const Hooks<S> *hooks = nullptr) {
  // For earlier discards the added site is maximally mixed. Its contribution to
  // a global operator is the change in normalized trace from K to K x site,
  // before projection or truncation (e.g. one electron for Q1 in QS).
  std::map<std::string, S> previous_mean;
  const double earlier_weight = collecting_fdm_expv(step, P) && !operators.opsg.empty()
    ? std::accumulate(stats.wn.begin() + step.firstndx(), stats.wn.begin() + step.ndx(), 0.0) : 0.0;
  if (earlier_weight != 0.0)
    for (const auto &[name, m] : operators.opsg) previous_mean[name] = singlet_mean(m, Sym.multfnc());
  for (auto &env : oprecalc.environments) env.before_recalc(Sym.multfnc());
  oprecalc.recalculate_operators(operators, step, diag, substruct, P);
  if (!oprecalc.environments.empty()) {
    DensMatDiagonal discarded;
    if (!step.last() && stats.wn[step.ndx()] != 0.)
      discarded = init_rho_FDM_diagonal(step.ndx(), store, stats, Sym.multfnc(), P.T, P.checkrho);
    // The global QS/SPSU2 site operators are constants plus isospin
    // components. Their means are parity independent. With just one orbital
    // left, the covariance is twice its unrestricted value for n=0,2 and
    // zero for n=1. With more orbitals the parity correction traces to zero.
    double correction = 0.;
    if (P.parity_projection() && step.last() && !step.first() && P.combs == 4) {
      const auto prev = init_rho_FDM_diagonal(step.ndx() - 1, store, stats, Sym.multfnc(), P.T, P.checkrho);
      for (const auto &[I, weights] : prev) {
        // Adding an even occupation preserves spin parity but flips Q parity (q = n-1).
        const bool even = Sym.project_subspace(I, P.project) != (P.symtype == "QS");
        correction += (even ? 1. : -1.) * Sym.mult(I) * std::accumulate(weights.begin(), weights.end(), 0.);
      }
    }
    for (auto &env : oprecalc.environments) env.after_recalc(Sym.multfnc(), discarded, correction);
  }
  for (const auto &[name, mean] : previous_mean)
    stats.fdmexpv[name] += earlier_weight * (singlet_mean(operators.opsg.at(name), Sym.multfnc()) - mean);
  if (hooks && hooks->operators_recalculated)
    hooks->operators_recalculated({{step, P, Sym, stats, diag, substruct}, operators, P.do_recalc_kept(step.get_runtype())});
  calculate_spectral_and_expv(step, stats, output, oprecalc, diag, operators, store, mt, Sym, P, substruct);
}

[[nodiscard]] inline bool need_recalc_irreducible(const Step &step) {
  // The next forward Hamiltonian uses opch. The DM sweep loads its eigensystems from checkpoints.
  return step.nrg() && !step.last();
}

template<scalar S>
void after_diag(const Step &step, Operators<S> &operators, Stats<S> &stats, DiagInfo<S> &diag, Output<S> &output,
                const SubspaceStructure &substruct, ThermoStore<S> &store, BackiterStore &store_all, Oprecalc<S> &oprecalc, const Symmetry<S> &Sym,
                MemTime &mt, Params &P, const DiagInfo<S> *all_values = nullptr, const Hooks<S> *hooks = nullptr,
                const TruncationDecision *decision = nullptr) {
  nrglog('@', "after_diag()");
  if (step.nrg()) {
    if (!diag.loaded_from_checkpoint())
      split_in_blocks(diag, substruct, true); // true = discard
    finalize_nrg_iteration_metadata(step, stats, diag, P);
    if (hooks && hooks->spectrum_ready)
      hooks->spectrum_ready({{step, P, Sym, stats, diag, substruct}, all_values, diag.loaded_from_checkpoint() ? nullptr : decision});
    persist_nrg_iteration_outputs(step, stats, diag, output, substruct, Sym, P, all_values);
  }
  if (P.do_recalc_all(step.get_runtype())) { // Either ...
    recalculate_and_measure(step, operators, stats, diag, oprecalc, output, substruct, store, Sym, mt, P, hooks);
  }
  nrglog('@', "truncate_perform()");
  diag.truncate_perform();                               // Actual truncation occurs at this point
  archive_iteration_state(step, diag, substruct, store, store_all);
  if (need_recalc_irreducible(step)) {
    nrglog('@', "recalc_irreducible()");
    recalc_irreducible(step, diag, substruct, operators.opch, Sym, mt, P);
    if (P.dump_f) operators.opch.dump();
  }
  if (P.do_recalc_kept(step.get_runtype())) { // ... or ...
    recalculate_and_measure(step, operators, stats, diag, oprecalc, output, substruct, store, Sym, mt, P, hooks);
  }
  if (step.nrg() && P.checksumrules) operator_sumrules(operators, Sym);
  if (P.h5raw && (P.h5all || (P.h5last && step.last())) && P.h5ops)
    operators.h5save(*output.h5raw, std::to_string(step.ndx()+1));
}

// Perform one iteration step
template<scalar S>
auto iterate(Step &step, Operators<S> &operators, const Coef<S> &coef, Stats<S> &stats, const DiagInfo<S> &diagprev,
             Output<S> &output, ThermoStore<S> &store, BackiterStore &store_all, Oprecalc<S> &oprecalc, const Symmetry<S> &Sym,
             DiagEngine<S> *eng, MemTime &mt, Params &P, ZDerivative<S> *z_derivative = nullptr, const Hooks<S> *hooks = nullptr) {
  SubspaceStructure substruct{diagprev, Sym};
  TaskList tasklist{substruct, !P.silent}; // verbose = !P.silent
  if (P.h5raw && (P.h5all || (P.h5last && step.last())) && P.h5struct)
    substruct.h5save(*output.h5raw, std::to_string(step.ndx()+1) + "/structure");
  std::optional<DiagInfo<S>> all_values; // all eigenvalues, with partial diagonalisation
  TruncationDecision decision;
  auto diag = do_diag(step, operators, coef, stats, diagprev, output, tasklist, substruct, oprecalc, Sym, eng, mt, P, all_values, hooks ? &decision : nullptr);
  // Includes partial eigensystems and replayed checkpoints, before symmetry projection.
  for (const auto &eig : diag.eigs())
    if (eig.getnrkept() < eig.getdim()) step.mark_truncated();
  if (z_derivative && step.nrg()) z_derivative->propagate(step, operators.opch, substruct, Sym, diag);
  after_diag(step, operators, stats, diag, output, substruct, store, store_all, oprecalc, Sym, mt, P, all_values ? &*all_values : nullptr, hooks, &decision);
  operators.trim_matrices(diag);
  diag.clear_eigenvectors();
  mt.brief_report();
  return diag;
}

// Perform calculations with quantities from 'data' file
template<scalar S>
void docalc0(Step &step, const Operators<S> &operators, const DiagInfo<S> &diag0, Stats<S> &stats, Output<S> &output,
             Oprecalc<S> &oprecalc, const Symmetry<S> &Sym, MemTime &mt, const Params &P) {
  step.set(int(P.first_iteration()) - 1); // in the usual case with Ninit=0, this will result in N=-1
  std::cout << std::endl << "Before NRG iteration";
  std::cout << " (N=" << step.N() << ")" << std::endl;
  perform_basic_measurements(step, diag0, Sym, stats, output, P);
  ThermoStore<S> empty_st(0, 0);
  calculate_spectral_and_expv(step, stats, output, oprecalc, diag0, operators, empty_st, mt, Sym, P);
  if (P.checksumrules) operator_sumrules(operators, Sym);
}

template<scalar S>
auto nrg_loop(Step &step, Operators<S> &operators, const Coef<S> &coef, Stats<S> &stats, DiagInfo<S> diag,
              Output<S> &output, ThermoStore<S> &store, BackiterStore &store_all, Oprecalc<S> &oprecalc, const Symmetry<S> &Sym,
              DiagEngine<S> *eng, MemTime &mt, Params &P, ZDerivative<S> *z_derivative = nullptr, const Hooks<S> *hooks = nullptr) {
  for (step.init(); !step.end(); step.next()) {
    if (z_derivative && step.dmnrg()) step.set_energy_slopes(&z_derivative->slopes(step.ndx()));
    diag = iterate(step, operators, coef, stats, diag, output, store, store_all, oprecalc, Sym, eng, mt, P, z_derivative, hooks);
  }
  if (step.nrg() && !P.silent) Sym.report_coefficients();
  step.set(step.lastndx());
  return diag;
}

} // namespace

#endif
