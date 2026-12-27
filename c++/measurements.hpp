#ifndef _measurements_hpp_
#define _measurements_hpp_

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <string>
#include <vector>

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
#include "floquet.hpp"
#include "mp.hpp"

namespace NRG {

using std::string_literals::operator""s;

// Measure thermodynamic expectation values of singlet operators
template<scalar S, typename MF>
bool measure_singlet(const double factor, Stats<S> &stats, const Operators<S> &a, MF mult, const DiagInfo<S> &diag, const Params &P) {
  double minimum = 0.;
  if (P.parity_projection() || P.floquet) { // the lowest state of the shell might not be in the ensemble
    minimum = std::numeric_limits<double>::infinity();
    for (const auto &[I, eig] : diag)
      for (const auto e : eig.value_corr_msr()) minimum = std::min(minimum, e);
    if (!std::isfinite(minimum)) {
      stats.expv.clear();
      return false;
    }
  }
  const auto energies = [minimum](const auto &eig) {
    return eig.value_corr_msr() | ranges::views::transform([minimum](double e) { return e - minimum; });
  };
  const auto Z = ranges::accumulate(diag, 0.0, {}, [&](const auto &d) {
    const auto &[I, eig] = d;
    return mult(I) * sum_of_exp(energies(eig), factor);
  });
  const auto trace_singlet = [&](const auto &m) {
    return ranges::accumulate(diag, S{}, {}, [&](const auto &x){
      const auto &[I, eig] = x;
      return mult(I) * trace_exp(energies(eig), m.at({I,I}), factor);
    });
  };
  nrglog('Z', "Z_expv=" << Z);
  for (const auto &[name, m] : a.ops)  stats.expv[name] = trace_singlet(m) / Z;
  for (const auto &[name, m] : a.opsg) stats.expv[name] = trace_singlet(m) / Z;
  return true;
}

// Period averages of singlet operators in a Floquet calculation, see floquet_period_weights(). Returns false if the stored
// states contain no replica with |<m>| < 1.
template<scalar S, typename MF>
bool measure_singlet_floquet(const double factor, const double Omega, Stats<S> &stats, const Operators<S> &a, MF mult, const DiagInfo<S> &diag) {
  const auto weights = floquet_period_weights(diag, a.ops.at("m"), Omega, factor);
  const auto Z = ranges::accumulate(weights, 0.0, {}, [&](const auto &x) { return mult(x.first) * ranges::accumulate(x.second, 0.0); });
  if (!(Z > 0.0)) return false;
  const auto average = [&](const auto &m) {
    S sum{};
    for (const auto &[I, w] : weights) {
      const auto &op = m.at({I, I});
      S tr{};
      for (size_t i = 0; i < w.size(); i++) tr += w[i] * op(i, i);
      sum += mult(I) * tr;
    }
    return sum / Z;
  };
  for (const auto &[name, m] : a.ops)  stats.floquetexpv[name] = average(m);
  for (const auto &[name, m] : a.opsg) stats.floquetexpv[name] = average(m);
  return true;
}

inline bool collecting_fdm_expv(const Step &step, const Params &P) {
  return step.dmnrg() && P.fdmexpv && step.N() <= P.fdmexpvn && P.fdmexpvn < P.Nmax;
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

// Normalize the complete discarded basis before the second sweep. Factor out
// each shell's lowest eligible energy, then combine the shells in log space.
template<scalar S>
void calc_ZnD(const ThermoStore<S> &store, Stats<S> &stats, const Symmetry<S> &Sym, const Params &P) {
  const double T = P.T;
  if (!(T > 0. && std::isfinite(T))) throw std::invalid_argument("FDM requires a finite positive T.");
  const double inf = std::numeric_limits<double>::infinity();
  std::vector<double> log_weight(store.Nend, -inf);
  stats.fdm_excluded.clear();
  stats.fdm_origin = inf;
  for (const auto N : store.Nall()) {
    stats.fdm_min[N] = stats.fdm_min_G[N] = inf;
    for (const auto &[I, ds] : store[N]) {
      if (N + 1 == store.Nend && !Sym.project_subspace(I, P.project)) {
        stats.fdm_excluded.insert(I);
        continue;
      }
      for (const auto i : ds.all()) {
        const auto E = ds.eig.values.abs_zero(i);
        if (!std::isfinite(E)) throw std::invalid_argument("Nonfinite FDM discard energy.");
        if (E < stats.fdm_min[N]) {
          stats.fdm_min[N] = E;
          stats.fdm_min_G[N] = ds.eig.values.abs_G(i);
          if (!std::isfinite(stats.fdm_min_G[N])) throw std::invalid_argument("Nonfinite FDM shell offset.");
        }
      }
    }
    stats.fdm_origin = std::min(stats.fdm_origin, stats.fdm_min_G[N]);
  }
  if (!std::isfinite(stats.fdm_origin)) throw std::invalid_argument("No discarded states in the selected FDM ensemble.");

  double largest = -inf;
  my_mpf term(FDM_MPF_PRECISION);
  for (const auto N : store.Nall()) {
    mpf_set_ui(stats.ZnDG[N], 0);
    mpf_set_ui(stats.ZnDN[N], 0);
    stats.wnfactor[N] = stats.wn[N] = 0.;
    if (stats.fdm_min[N] == inf) continue;
    my_mpf shifted(FDM_MPF_PRECISION);
    for (const auto &[I, ds] : store[N]) {
      if (!stats.fdm_selected(N, I)) continue;
      for (const auto i : ds.all()) {
        mpf_set_d(term, stats.fdm_boltzmann(N, ds.eig.values.abs_zero(i), T));
        mpf_mul_ui(term, term, Sym.mult(I));
        mpf_add(shifted, shifted, term);
      }
    }
    // Keep unshifted diagnostic sums out of the probability calculation.
    const auto unshift = [&](my_mpf &out, double energy) {
      const auto factor = std::exp(-energy / T);
      if (std::isfinite(factor)) {
        mpf_set_d(term, factor);
        mpf_mul(out, shifted, term);
      } else {
        // GMP cannot take infinity. Preserve overflow on conversion to the
        // double-precision diagnostic without affecting the shifted trace.
        mpf_mul_2exp(out, shifted, std::numeric_limits<double>::max_exponent);
      }
    };
    unshift(stats.ZnDN[N], stats.fdm_min[N]);
    unshift(stats.ZnDG[N], stats.fdm_min_G[N]);
    const auto remaining = store.Nend - N - 1;
    // A nonempty environment of spinful orbitals has equally many even
    // and odd states. At the final shell the projector acts on I itself.
    const double log_copies = remaining ? remaining * std::log(double(P.combs)) - (P.parity_projection() ? std::log(2.) : 0.) : 0.;
    const double Z = mpf_get_d(shifted);
    stats.wnfactor[N] = 1. / Z;
    log_weight[N] = log_copies - (stats.fdm_min_G[N] - stats.fdm_origin) / T + std::log(Z);
    largest = std::max(largest, log_weight[N]);
  }
  my_mpf sum(FDM_MPF_PRECISION);
  for (const auto N : store.Nall()) {
    stats.wn[N] = std::exp(log_weight[N] - largest);
    mpf_set_d(term, stats.wn[N]);
    mpf_add(sum, sum, term);
  }
  const double norm = mpf_get_d(sum);
  stats.log_ZZG = largest + std::log(norm);
  stats.ZZG = std::exp(stats.log_ZZG - stats.fdm_origin / T);
  nrglog('Z', "ZZG=" << HIGHPREC(stats.ZZG));
  for (const auto N : store.Nall()) {
    stats.wn[N] /= norm;
    stats.wnfactor[N] *= stats.wn[N];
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

template<scalar S>
void fdm_thermodynamics(const ThermoStore<S> &store, Stats<S> &stats, const Symmetry<S> &Sym, const double T,
                        const double fdm_cutoff)
{
  // Weighted, centred moments of x = (E-E_min)/T. Keep the energy origin out
  // of both the variance and the entropy, even when T is below one ulp of E_GS.
  long double mass = 0., mean = 0., variance = 0.;
  for (const auto N : store.Nall())
    if (stats.wn[N] > fdm_cutoff)
      for (const auto &[I, ds] : store[N]) {
        if (!stats.fdm_selected(N, I)) continue;
        for (const auto i : ds.all()) {
          const double E = ds.eig.values.abs_zero(i);
          const long double w = Sym.mult(I) * stats.fdm_boltzmann(N, E, T) * stats.wnfactor[N];
          if (w == 0.) continue;
          const double x = ((E - stats.fdm_min[N]) + (stats.fdm_min_G[N] - stats.fdm_origin)) / T;
          const auto delta = x - mean;
          variance += w * (mass / (mass + w)) * delta * delta;
          mass += w;
          mean += (w / mass) * delta;
        }
      }
  if (!(mass > 0.)) throw std::invalid_argument("fdm_cutoff excludes all FDM thermodynamic weight.");
  const double origin = stats.GS_energy + stats.fdm_origin;
  const double logZ = stats.log_ZZG + std::log(mass);
  stats.Z_fdm = std::exp(logZ - origin / T);
  stats.F_fdm = origin - T * logZ;
  stats.E_fdm = origin + T * mean;
  stats.C_fdm = variance / mass;
  stats.S_fdm = logZ + mean;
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
// member functions defined in symmetry.hpp
template<scalar S>
void calculate_TD(const Step &step, const DiagInfo<S> &diag, Stats<S> &stats,
                  const Symmetry<S> &Sym, const Params &P, const double additional_factor = 1.0, const double minimum = 0.) {
  // Rescale factor for energies. The energies are expressed in units of omega_N, thus we need to appropriately
  // rescale them to calculate the Boltzmann weights at the temperature scale Teff (Teff=scale/betabar).
  const auto rescale_factor = step.TD_factor() * additional_factor;
  const auto Z  = diag.trace([]([[maybe_unused]] double x) { return 1; }, rescale_factor, Sym.multfnc()); // partition function
  const auto E  = diag.trace([](double x) { return x; },                  rescale_factor, Sym.multfnc()); // Tr[beta H]
  const auto E2 = diag.trace([](double x) { return std::pow(x,2); },      rescale_factor, Sym.multfnc()); // Tr[(beta H)^2]
  // Restore the unrestricted shell energy zero only for the non-invariant moments.
  const auto shift = minimum * rescale_factor;
  stats.Z = Z;
  nrglog('Z', "Z_td=" << stats.Z);
  stats.td.set("T",     step.Teff());
  stats.td.set("<E>",   E/Z + shift);                      // beta <H>
  stats.td.set("<E^2>", E2/Z + shift * (2 * E/Z + shift)); // beta^2 <H^2>
  stats.td.set("C",     E2/Z - std::pow(E/Z,2)); // C/k_B=beta^2(<H^2>-<H>^2)
  stats.td.set("F",     shift - std::log(Z));    // F/(k_B T)=-ln(Z)
  stats.td.set("S",     E/Z+std::log(Z));        // S/k_B=beta<H>+ln(Z)
  Sym.calculate_TD(step, diag, stats, rescale_factor);  // symmetry-specific calculation routine
  stats.td.save_values();
}

template<scalar S, typename MF>
void calc_Z(const Step &step, Stats<S> &stats, const DiagInfo<S> &diag, MF mult, const Params &P) {
  const bool finite_T = P.T > 0.0; // T is not set if no method uses it
  if (P.parity_projection() || P.floquet) { // the lowest state of the shell might not be in the ensemble
    stats.thermal_min = thermal_minimum(diag);
    if (finite_T) stats.Zft = shifted_partition(diag, mult, stats.thermal_min, P.T);
    nrglog('Z', "Z_ft=" << stats.Zft);
    if (P.transport_requested()) stats.Zgt = shifted_partition(diag, mult, stats.thermal_min, P.gtp * step.scale());
    if (P.susceptibility_requested()) stats.Zchit = shifted_partition(diag, mult, stats.thermal_min, P.chitp * step.scale());
    return;
  }
  if (finite_T) stats.Zft = grand_canonical_Z(step.scT(), diag, mult);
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
                                      const DiagInfo<S> &diag, const DiagInfo<S> &thermal,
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
  if ((step.nrg() && (!P.parity_projection() || !oprecalc.sl.empty())) || (step.dmnrg() && step.last() && P.cfs_flags()))
    calc_Z(step, stats, thermal, Sym.multfnc(), P);
  oprecalc.sl.calc(step, diag, rho, rhoFDM, stats, mt, Sym, P);
  // Calculate all expectation values
  if (step.nrg()) {
    const auto section_timing = mt.time_it("singlet");
    if (measure_singlet(step.TD_factor(), stats, operators, Sym.multfnc(), thermal, P))
      output.custom->field_values(step.Teff(), !P.silent);
    else
      std::cerr << "Skipping custom at N=" << step.get_trueN() << ": no stored states of the selected parity. Increase keep or use strategy=all.\n";
    if (P.floquet) {
      if (stats.thermal_min > 0.) stats.floquet_lowest_discarded.push_back(step.get_trueN());
      if (measure_singlet_floquet(step.TD_factor(), P.floquet_omega() / step.scale(), stats, operators, Sym.multfnc(), thermal))
        output.customfloquet->field_values(step.Teff(), false);
      else
        std::cerr << "Skipping customfloquet at N=" << step.get_trueN() << ": all stored states have |<m>|>=1. "
                  << "The truncation has retained only states at the edge of the mode window. Increase Ncut.\n";
    }
    operators.dump_diagonal(P.dumpdiagonal);
    if (P.reportdiagonal)
      output.reportdiagonal(step, stats, thermal, operators, P);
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
  stats.excluded.clear();
  if (P.parity_projection() && (step.nrg() || (step.last() && P.cfs_flags()))) {
    const auto thermal = Sym.project(diag_in, P.project);
    for (const auto &[I, eig] : diag_in)
      if (!thermal.contains(I)) stats.excluded.insert(I);
    calculate_spectral_and_expv_impl(step, stats, output, oprecalc, diag_in, thermal, operators, store, mt, Sym, P, substruct);
  } else {
    calculate_spectral_and_expv_impl(step, stats, output, oprecalc, diag_in, diag_in, operators, store, mt, Sym, P, substruct);
  }
}

// Perform calculations of physical quantities. Called prior to NRG iteration (if calc0=true) and after each NRG
// step.
template<scalar S>
void dump_shell(const Step &step, const DiagInfo<S> &diag, const Symmetry<S> &Sym, Stats<S> &stats, Output<S> &output, const Params &P) {
  const double rescaled_by = P.dumpenergiesunscaled ? step.scale() : 1.0;
  output.dump_energies(step.ndx(), diag, rescaled_by);      // "energies.nrg"
  output.dump_states(step.ndx(), diag, rescaled_by);        // "states.nrg"
  output.annotated.dump(step, diag, stats, Sym.multfnc()); // "annotated.dat"
  output.flow.dump(step, diag, stats, Sym.multfnc());      // "flow.jsonl"
}

// The thermodynamics (td) are computed from all_values if given (all eigenvalues of the step, with partial
// diagonalisation), otherwise from the computed eigenpairs in diag_in.
template<scalar S>
void perform_basic_measurements(const Step &step, const DiagInfo<S> &diag_in, const Symmetry<S> &Sym,
                                Stats<S> &stats, Output<S> &output, const Params &P, const DiagInfo<S> *all_values = nullptr) {
  const auto &td_in = all_values != nullptr ? *all_values : diag_in;
  if (!P.parity_projection()) {
    dump_shell(step, diag_in, Sym, stats, output, P);
    calculate_TD(step, td_in, stats, Sym, P);
    output.tdtrunc.measure(step, diag_in, td_in, Sym.multfnc());
  } else {
    dump_shell(step, Sym.project(diag_in, P.project), Sym, stats, output, P);
    auto td_diag = Sym.project(td_in, P.project);
    if (td_diag.empty()) throw std::invalid_argument("No states in the selected shell parity sector.");
    output.tdtrunc.measure(step, diag_in, td_in, Sym.multfnc(), &td_diag);
    // Shift only the copy used by td to avoid underflow in a higher sector.
    const auto minimum = td_diag.find_Egs();
    const auto offset = minimum - td_in.find_Egs();
    td_diag.set_shift_Egs(minimum);
    calculate_TD(step, td_diag, stats, Sym, P, 1., offset);
  }
}

} // namespace

#endif
