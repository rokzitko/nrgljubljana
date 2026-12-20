#ifndef _measurements_hpp_
#define _measurements_hpp_

#include <cmath>
#include <cstddef>
#include <iostream>
#include <ostream>
#include <string>

#include "step.hpp"
#include "eigen.hpp"
#include "operators.hpp"
#include "symmetry.hpp"
#include "traits.hpp"
#include "output.hpp"
#include "store.hpp"
#include "time_mem.hpp"
#include "oprecalc.hpp"
#include "dmnrg.hpp"
#include "mp.hpp"

namespace NRG {

using std::string_literals::operator""s;

// Measure thermodynamic expectation values of singlet operators
template<scalar S, typename MF>
void measure_singlet(const double factor, Stats<S> &stats, const Operators<S> &a, MF mult, const DiagInfo<S> &diag, const Params &P) {
  const auto Z = ranges::accumulate(diag, 0.0, {}, [mult, factor](const auto &d) { const auto &[I, eig] = d;
                                                   return mult(I) * sum_of_exp(eig.value_corr_msr(), factor); });
  const auto trace_singlet = [&diag, &mult, factor](const auto &m) {
    return ranges::accumulate(diag, S{}, {}, [&m, &mult, factor](const auto &x){
      const auto &[I, eig] = x;
      return mult(I) * trace_exp(eig.value_corr_msr(), m.at({I,I}), factor);
    });
  };
  nrglog('Z', "Z_expv=" << Z);
  for (const auto &[name, m] : a.ops)  stats.expv[name] = trace_singlet(m) / Z;
  for (const auto &[name, m] : a.opsg) stats.expv[name] = trace_singlet(m) / Z;
}

inline bool collecting_fdm_expv(const Step &step, const Params &P) {
  return step.dmnrg() && P.fdmexpv && step.N() <= P.fdmexpvn && P.fdmexpvn < P.Nmax;
}

// Infinite-temperature mean over the entire space represented by a global singlet.
template<scalar S, typename MF>
S singlet_mean(const MatrixElements<S> &m, MF mult) {
  S trace{};
  size_t dim = 0;
  for (const auto &[II, block] : m) {
    const auto d = mult(II.first);
    add_state_count(dim, d, size1(block));
    trace += d * block.trace();
  }
  my_assert(dim > 0);
  return trace / double(dim);
}

template<scalar S, typename MF>
void measure_singlet_fdm(const Step &step, Stats<S> &stats, const Operators<S> &a, MF mult,
                         const DensMatElements<S> &rhoFDM, const ThermoStore<S> &store, const Params &P) {
  const auto N = step.ndx();
  // Accumulate each discarded shell while its full operator blocks are available.
  // On the last shell rhoFDM itself contains all discarded states, even with lastalloverride.
  DensMatDiagonal discarded;
  if (!step.last() && stats.wn[N] != 0.0)
    discarded = init_rho_FDM_diagonal(N, store, stats, mult, P.T, P.checkrho);
  const auto trace_fdm = [&](const auto &m) {
    S sum{};
    for (const auto &[I, w] : discarded) {
      const auto &op = m.at({I,I});
      S tr{};
      for (const auto i : store[N].at(I).all()) tr += w[i] * op(i, i);
      sum += mult(I) * tr;
    }
    // At a nonfinal measurement shell rhoFDM contains only the contribution from
    // later shells. Its kept sectors can extend outside the current projection.
    if (N == P.fdmexpvn)
      for (const auto &[I, rhoI] : rhoFDM)
        sum += mult(I) * trace_contract(rhoI, m.at({I,I}), size1(rhoI));
    return sum;
  };
  for (const auto &[name, m] : a.ops)  stats.fdmexpv[name] += trace_fdm(m);
  for (const auto &[name, m] : a.opsg) stats.fdmexpv[name] += trace_fdm(m);
}

// Calculate grand canonical partition function at current NRG energy shell. This is not the same as the true
// partition function of the full problem! Instead this is the Z_N that is used to initialize the density matrix,
// i.e. rho = 1/Z_N \sum_{l} exp{-beta E_l} |l;N> <l;N|.  grand_canonical_Z() is also used to calculate stats.Zft,
// that is used to compute the spectral function with the conventional approach, as well as stats.Zgt for G(T)
// calculations, stats.Zchit for chi(T) calculations.
template<scalar S, typename MF>
auto grand_canonical_Z(const double factor, const DiagInfo<S> &diag, MF mult) {
  return ranges::accumulate(diag, 0.0, {}, [factor,mult](const auto &x) { const auto &[I, eig] = x;
    return mult(I) * sum_of_exp(eig.value_corr_kept(), factor); }); // over kept states ONLY
}

// Calculate partial statistical sums, ZnD*, and the grand canonical Z (stats.ZZG), computed with respect to absolute
// energies. calc_ZnD() must be called before the second NRG run.
template<scalar S>
void calc_ZnD(const ThermoStore<S> &store, Stats<S> &stats, const Symmetry<S> &Sym, const Params &P) {
  const auto T = P.T;
  mpf_set_default_prec(FDM_MPF_PRECISION);
  for (const auto N : store.Nall()) {
    my_mpf ZnDG, ZnDN; // arbitrary-precision accumulators to avoid precision loss
    mpf_set_d(ZnDG, 0.0);
    mpf_set_d(ZnDN, 0.0);
    for (const auto &[I, ds] : store[N])
      for (const auto i : ds.all()) {
        my_mpf g, n;
        mpf_set_d(g, Sym.mult(I) * std::exp(-ds.eig.values.abs_G(i)/T));     // abs_G >= 0.0
        mpf_set_d(n, Sym.mult(I) * std::exp(-ds.eig.values.abs_zero(i)/T)); // abs_zero >= 0.0
        mpf_add(ZnDG, ZnDG, g);
        mpf_add(ZnDN, ZnDN, n);
      }
    mpf_set(stats.ZnDG[N], ZnDG);
    mpf_set(stats.ZnDN[N], ZnDN);
    stats.ZnDNd[N] = mpf_get_d(stats.ZnDN[N]);
  }
  my_mpf ZZG;
  mpf_set_d(ZZG, 0.0);
  for (const auto N : store.Nall()) {
    my_mpf a;
    mpf_set(a, stats.ZnDG[N]);
    my_mpf b;
    mpf_set_ui(b, P.combs); // physical site dimension, including all irrep partners
    mpf_pow_ui(b, b, store.Nend - N - 1);
    my_mpf c;
    mpf_mul(c, a, b);
    mpf_add(ZZG, ZZG, c);
  }
  stats.ZZG = mpf_get_d(ZZG);
  nrglog('Z', "ZZG=" << HIGHPREC(stats.ZZG));
  for (const auto N : store.Nall()) {
    const double w  = std::pow(P.combs, store.Nend - N - 1) / stats.ZZG; // ZZZ
    stats.wnfactor[N] = w; // These ratios enter the terms for the spectral function.
    stats.wn[N] = w * mpf_get_d(stats.ZnDG[N]); // This is w_n defined after Eq. (8) in the WvD paper.
  }
  const auto sumwn = ranges::accumulate(stats.wn, 0.0);
  nrglog('Z', "sumwn=" << sumwn << " sumwn-1=" << sumwn - 1.0);
  my_assert(num_equal(sumwn, 1.0));  // Check the sum-rule.
}

template<scalar S>
void report_ZnD(Stats<S> &stats, const Params &P) {
  for (const auto N : P.Nall())
    std::cout << "ZG[" << N << "]=" << HIGHPREC(mpf_get_d(stats.ZnDG[N])) << std::endl;
  for (const auto N : P.Nall())
    std::cout << "ZN[" << N << "]=" << HIGHPREC(mpf_get_d(stats.ZnDN[N])) << std::endl;
  for (const auto N : P.Nall())
    std::cout << "w[" << N << "]=" << HIGHPREC(stats.wn[N]) << std::endl;
  for (const auto N : P.Nall())
    std::cout << "wfactor[" << N << "]=" << HIGHPREC(stats.wnfactor[N]) << std::endl;
}

// TO DO: use Boost.Multiprecision instead of low-level GMP calls
// https://www.boost.org/doc/libs/1_72_0/libs/multiprecision/doc/html/index.html
template<scalar S>
void fdm_thermodynamics(const ThermoStore<S> &store, Stats<S> &stats, const Symmetry<S> &Sym, const double T,
                        const double fdm_cutoff)
{
  stats.Z_fdm = stats.ZZG*std::exp(-stats.GS_energy/T); // this is the true partition function
  stats.F_fdm = -std::log(stats.ZZG)*T+stats.GS_energy; // F = -k_B*T*log(Z)
  // We use multiple precision arithmetics to ensure sufficient accuracy in the calculation of
  // the variance of energy and thus the heat capacity.
  my_mpf E, E2;
  mpf_set_d(E, 0.0);
  mpf_set_d(E2, 0.0);
  for (const auto N : store.Nall())
    if (stats.wn[N] > fdm_cutoff)
      for (const auto &[I, ds] : store[N])
        for (const auto i : ds.all()) {
          my_mpf weight;
          mpf_set_d(weight, stats.wn[N] * Sym.mult(I) * std::exp(-ds.eig.values.abs_zero(i)/T));
          mpf_div(weight, weight, stats.ZnDN[N]);
          my_mpf e;
          mpf_set_d(e, ds.eig.values.abs_T(i));
          my_mpf e2;
          mpf_mul(e2, e, e);
          mpf_mul(e, e, weight);
          mpf_mul(e2, e2, weight);
          mpf_add(E, E, e);
          mpf_add(E2, E2, e2);
        }
  stats.E_fdm = mpf_get_d(E);
  my_mpf sqrE;
  mpf_mul(sqrE, E, E);
  my_mpf varE;
  mpf_sub(varE, E2, sqrE);
  stats.C_fdm = mpf_get_d(varE)/std::pow(T,2);
  stats.S_fdm = (stats.E_fdm-stats.F_fdm)/T;
  std::cout << std::endl;
  std::cout << "Z_fdm=" << HIGHPREC(stats.Z_fdm) << std::endl;
  std::cout << "F_fdm=" << HIGHPREC(stats.F_fdm) << std::endl;
  std::cout << "E_fdm=" << HIGHPREC(stats.E_fdm) << std::endl;
  std::cout << "C_fdm=" << HIGHPREC(stats.C_fdm) << std::endl;
  std::cout << "S_fdm=" << HIGHPREC(stats.S_fdm) << std::endl;
  std::cout << std::endl;
  stats.td_fdm.set("T", T);
  stats.td_fdm.set("F_fdm", stats.F_fdm);
  stats.td_fdm.set("E_fdm", stats.E_fdm);
  stats.td_fdm.set("C_fdm", stats.C_fdm);
  stats.td_fdm.set("S_fdm", stats.S_fdm);
  stats.td_fdm.save_values();
}

// We calculate thermodynamic quantities before truncation to make better use of the available states. Here we
// compute quantities which are defined for all symmetry types. Other calculations are performed by calculate_TD
// member functions defined in symmetry.h
template<scalar S>
void calculate_TD(const Step &step, const DiagInfo<S> &diag, Stats<S> &stats,
                  const Symmetry<S> &Sym, const Params &P, const double additional_factor = 1.0) {
  // Rescale factor for energies. The energies are expressed in units of omega_N, thus we need to appropriately
  // rescale them to calculate the Boltzmann weights at the temperature scale Teff (Teff=scale/betabar).
  const auto rescale_factor = step.TD_factor() * additional_factor;
  const auto Z  = diag.trace([]([[maybe_unused]] double x) { return 1; }, rescale_factor, Sym.multfnc()); // partition function
  const auto E  = diag.trace([](double x) { return x; },                  rescale_factor, Sym.multfnc()); // Tr[beta H]
  const auto E2 = diag.trace([](double x) { return std::pow(x,2); },      rescale_factor, Sym.multfnc()); // Tr[(beta H)^2]
  stats.Z = Z;
  nrglog('Z', "Z_td=" << stats.Z);
  stats.td.set("T",     step.Teff());
  stats.td.set("<E>",   E/Z);               // beta <H>
  stats.td.set("<E^2>", E2/Z);              // beta^2 <H^2>
  stats.td.set("C",     E2/Z - std::pow(E/Z,2)); // C/k_B=beta^2(<H^2>-<H>^2)
  stats.td.set("F",     -std::log(Z));           // F/(k_B T)=-ln(Z)
  stats.td.set("S",     E/Z+std::log(Z));        // S/k_B=beta<H>+ln(Z)
  Sym.calculate_TD(step, diag, stats, rescale_factor);  // symmetry-specific calculation routine
  stats.td.save_values();
}

template<scalar S, typename MF>
void calc_Z(const Step &step, Stats<S> &stats, const DiagInfo<S> &diag, MF mult, const Params &P) {
  stats.Zft = grand_canonical_Z(step.scT(), diag, mult);
  nrglog('Z', "Z_ft=" << stats.Zft);
  if (P.transport_requested())
    stats.Zgt = grand_canonical_Z(1.0/P.gtp, diag, mult);
  if (P.susceptibility_requested())
    stats.Zchit = grand_canonical_Z(1.0/P.chitp, diag, mult);
}

template<scalar S>
void calculate_spectral_and_expv_impl(const Step &step,
                                      Stats<S> &stats,
                                      Output<S> &output,
                                      Oprecalc<S> &oprecalc,
                                      const DiagInfo<S> &diag, // projected!
                                      const Operators<S> &operators,
                                      const ThermoStore<S> &store, MemTime &mt,
                                      const Symmetry<S> &Sym, const Params &P, const SubspaceStructure &substruct) {
  // Load the density matrices
  DensMatElements<S> rho, rhoFDM;
  if (step.dmnrg()) {
    if (P.need_rho()) {
      rho.load(step.ndx(), P, fn_rho, P.remove_consumed_files());
      if (P.checkrho) check_trace_rho(rho, Sym.multfnc()); // Check if Tr[rho]=1, i.e. the normalization
    }
    if (P.need_rhoFDM())
      rhoFDM.load(step.ndx(), P, fn_rhoFDM, P.remove_consumed_files());
    // Thermal local preparations and equilibrium measurements share the unperturbed FDM.
    if (output.tdnrg) output.tdnrg->measure(step, diag, substruct, operators, rhoFDM);
  }
  // Calculate all spectral functions
  calc_Z(step, stats, diag, Sym.multfnc(), P); // required for FT and CFS approaches
  oprecalc.sl.calc(step, diag, rho, rhoFDM, stats, mt, Sym, P);
  // Calculate all expectation values
  if (step.nrg()) {
    const auto section_timing = mt.time_it("singlet");
    measure_singlet(step.TD_factor(), stats, operators, Sym.multfnc(), diag, P);
    output.custom->field_values(step.Teff(), !P.silent); // cout_dump = !P.silent
    operators.dump_diagonal(P.dumpdiagonal);
    if (P.reportdiagonal)
      output.reportdiagonal(step, stats, diag, operators, P);
  }
  if (collecting_fdm_expv(step, P)) {
    const auto section_timing = mt.time_it("singlet fdm");
    measure_singlet_fdm(step, stats, operators, Sym.multfnc(), rhoFDM, store, P);
    if (step.N() == P.fdmexpvn) output.customfdm->field_values(P.T);
  }
}

template<scalar S>
void calculate_spectral_and_expv(const Step &step, Stats<S> &stats, Output<S> &output, Oprecalc<S> &oprecalc,
                                 const DiagInfo<S> &diag_in, const Operators<S> &operators,
                                 const ThermoStore<S> &store,
                                 MemTime &mt, const Symmetry<S> &Sym, const Params &P, const SubspaceStructure &substruct = {}) {
  if (P.project == ""s) {
     calculate_spectral_and_expv_impl(step, stats, output, oprecalc, diag_in, operators, store, mt, Sym, P, substruct);
   } else {
     auto diag = Sym.project(diag_in, P.project);
     calculate_spectral_and_expv_impl(step, stats, output, oprecalc, diag, operators, store, mt, Sym, P, substruct);
   }
}

// Perform calculations of physical quantities. Called prior to NRG iteration (if calc0=true) and after each NRG
// step.
template<scalar S>
void perform_basic_measurements_impl(const Step &step,
                                     const DiagInfo<S> &diag, // projected!
                                     const DiagInfo<S> &td_diag, // eigenvalues for td (projected)
                                     const Symmetry<S> &Sym,
                                     Stats<S> &stats,
                                     Output<S> &output,
                                     const Params &P) {
  const double rescaled_by = P.dumpenergiesunscaled ? step.scale() : 1.0;
  output.dump_energies(step.ndx(), diag, rescaled_by);      // "energies.nrg"
  output.dump_states(step.ndx(), diag, rescaled_by);        // "states.nrg"
  output.annotated.dump(step, diag, stats, Sym.multfnc()); // "annotated.dat"
  output.flow.dump(step, diag, stats, Sym.multfnc());      // "flow.jsonl"
  calculate_TD(step, td_diag, stats, Sym, P);               // "td"
  output.tdtrunc.measure(step, diag, td_diag, Sym.multfnc()); // "td_truncation.dat"
}

// The thermodynamics (td) are computed from all_values if given (all eigenvalues of the step, with partial
// diagonalisation), otherwise from the computed eigenpairs in diag_in.
template<scalar S>
void perform_basic_measurements(const Step &step, const DiagInfo<S> &diag_in, const Symmetry<S> &Sym,
                                Stats<S> &stats, Output<S> &output, const Params &P, const DiagInfo<S> *all_values = nullptr) {
  const auto &td_in = all_values != nullptr ? *all_values : diag_in;
  if (P.project == ""s) {
    perform_basic_measurements_impl(step, diag_in, td_in, Sym, stats, output, P);
  } else {
    // In this mode, basic measurements are performed after filtering! Thus all subspaces are retained for
    // building the new set of Hamiltonians for the NRG iterations, but only a subset is used for evaluating
    // physical properties.
    const auto diag = Sym.project(diag_in, P.project);
    const auto td_diag = Sym.project(td_in, P.project);
    perform_basic_measurements_impl(step, diag, td_diag, Sym, stats, output, P);
  }
}

} // namespace

#endif
