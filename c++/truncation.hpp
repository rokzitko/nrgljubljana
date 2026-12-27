#ifndef _truncation_hpp_
#define _truncation_hpp_

#include <algorithm> // clamp
#include <cstddef>
#include <exception>
#include <iostream>
#include <ostream>
#include <string>
#include <vector>

#include "step.hpp"
#include "eigen.hpp"
#include "parameter_sections.hpp"
#include "params.hpp"
#include "symmetry.hpp"
#include "debug.hpp" // nrgdump
#include "hook-context.hpp"

#include <fmt/format.h>

namespace NRG {

using std::string_literals::operator""s;

// Returns true if all states should be retained in the current step of the NRG iteration.
inline auto keepall(const Step &step, const Params &P) {
   if (P.keepall == ""s) return false;
   if (P.keepall == "even"s && step.N() % 2 == 0) return true;
   if (P.keepall == "odd"s && step.N() % 2 == 1) return true;
   const auto list = split(P.keepall, ',');
   const auto iteration = to_string(step.N());
   return std::any_of(list.begin(), list.end(), [&iteration](const auto &token) { return trim_parameter_text(token) == iteration; });
}

// Determine the number of states to be retained. Returns Emax - the highest energy (cost) to still be retained.
template <scalar S> auto highest_retained(const Step &step, const DiagInfo<S> &diag, const Params &P, TruncationDecision *decision = nullptr) {
  std::vector<eigen_traits<S>> all;
  all.reserve(ranges::accumulate(diag, size_t{0}, {}, [](const auto &d) { return d.second.values.all_crit().size(); }));
  for (const auto &[I, eig] : diag)
    all.insert(all.end(), eig.values.all_crit().begin(), eig.values.all_crit().end());
  const auto totalnumber = all.size();
  my_assert(totalnumber != 0);
  const auto [min_it, max_it] = ranges::minmax_element(all);
  if (!P.floquet)
    my_assert(*min_it == 0.0); // check for the subtraction of Egs

  if (decision) *decision = {totalnumber, 0};
  if (keepall(step, P))
      return *max_it;

  // We add 1 for historical reasons. We thus keep states with E<=Emax, and one additional state which has E>Emax.
  auto nrkeep = P.keepenergy <= 0.0 ?
     P.keep :
      std::clamp<size_t>(1 + ranges::count_if(all, [keepenergy = P.keepenergy * step.unscale()](double e) { return e <= keepenergy; }), P.keepmin, P.keep);
  if (nrkeep >= totalnumber)
    return *max_it;
  if (decision) decision->target = nrkeep;

  const auto sorted_prefix = std::min(totalnumber, std::max<size_t>(1, nrkeep) + (P.safeguard > 0.0 ? P.safeguardmax : 0));
  std::nth_element(all.begin(), all.begin() + sorted_prefix - 1, all.end());
  std::sort(all.begin(), all.begin() + sorted_prefix);
  // Check for near degeneracy and ensure that the truncation occurs in a "gap" between clusters of eigenvalues.
  if (P.safeguard > 0.0) {
    size_t cnt_extra = 0;
    while (nrkeep < sorted_prefix && (all[nrkeep] - all[nrkeep - 1]) <= P.safeguard && cnt_extra < P.safeguardmax) {
      nrkeep++;
      cnt_extra++;
    }
    if (cnt_extra) std::cout << "Safeguard: keep additional " << cnt_extra << " states" << std::endl;
    if (decision) decision->safeguard = cnt_extra;
  }
  nrkeep = std::clamp<size_t>(nrkeep, 1, totalnumber);
  // Keep the entire ground space for its scalar expectation values, also in the eigenvalue pass of a partial solve.
  const auto cutoff = all[nrkeep - 1];
  return step.last() && P.impurity_entanglement ? std::max(cutoff, double(P.grouptol)) : cutoff;
}

struct truncate_stats {
  size_t nrall = 0, nrallmult = 0, nrkept = 0, nrkeptmult = 0;
  template <scalar S, typename MF>
  truncate_stats(const DiagInfo<S> &diag, MF mult) {
    for (const auto &[I, eig] : diag) {
      const auto m = mult(I);
      add_state_count(nrall,1,eig.getdim());
      add_state_count(nrallmult,m,eig.getdim());
      add_state_count(nrkept,1,eig.getnrkept());
      add_state_count(nrkeptmult,m,eig.getnrkept());
    }
  }
  void report() { std::cout << nrgdump4(nrkept, nrkeptmult, nrall, nrallmult) << std::endl; }
};

// Compute the number of states to keep in each subspace. With partial diagonalisation, the eigenpairs required by the
// truncation have been computed (see required_states_for_truncation() in core.hpp). Returns true if the number of states
// was limited by keep before the energy cutoff was reached: the cutoff itself retains one state above keepenergy.
template <scalar S, typename MF>
bool truncate_prepare(const Step &step, DiagInfo<S> &diag, MF mult, const Params &P, TruncationDecision *decision = nullptr) {
  const auto Cmax = highest_retained(step, diag, P, decision);
  for (auto &[I, eig] : diag)
    diag[I].truncate_prepare(step.last() && P.keep_all_states_in_last_step()
                             ? eig.getnrcomputed()
                             : ranges::count_if(eig.values.all_crit(), [Cmax](const double c) { return c <= Cmax; }));
  std::cout << "Cmax=" << Cmax / step.unscale() << " ";
  truncate_stats ts(diag, mult);
  ts.report();
  const double ratio = double(ts.nrkept) / ts.nrall;
  fmt::print(FMT_STRING("Kept: {} out of {}, ratio={:.3}\n"), ts.nrkept, ts.nrall, ratio);
  return P.keepenergy > 0.0 && ts.nrkept < ts.nrall && Cmax <= P.keepenergy * step.unscale();
}

} // namespace

#endif
