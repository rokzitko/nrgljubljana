// td_truncation.hpp - Truncation-error estimate for the shell thermodynamics (td)
//
// The thermodynamics of shell N+1 are computed from the spectrum of H_{N+1}, which is built from the states kept at
// shell N only. The states built from the multiplets discarded at shell N are missing from Z_{N+1}. This estimate
// restores them approximately: each discarded multiplet of shell N (energy E in units of omega_N, multiplicity m)
// is represented by d*m states of shell N+1 at energy E*omega_N/omega_{N+1}, where d is the dimension of the added
// site. The shifts and splittings caused by the coupling to the new site are neglected. The partition function and
// the entropy and heat capacity at T_{N+1} are then evaluated with and without these states.
//
// The differences estimate the single-shell truncation error of S and C in "td". In the tested SIAM sweeps they
// exceed the actual error by a factor of about 1.3-2. See diagnostics/td_truncation/README.md.

#ifndef _td_truncation_hpp_
#define _td_truncation_hpp_

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <string>
#include <utility>
#include <vector>

#include <fmt/format.h>

#include "eigen.hpp"
#include "params.hpp"
#include "step.hpp"
#include "basicio.hpp"

namespace NRG {

// Thermodynamic sums over levels (E, m): Z = sum m exp(-E), and the first two moments of E. E is beta*energy.
struct TDSums {
  double Z = 0, E = 0, E2 = 0;
  void add(const double betaE, const double m) {
    const double w = m * std::exp(-betaE);
    Z += w;
    E += w * betaE;
    E2 += w * betaE * betaE;
  }
  [[nodiscard]] double S() const { return E / Z + std::log(Z); }               // S/k_B = beta<H> + ln Z
  [[nodiscard]] double C() const { return E2 / Z - std::pow(E / Z, 2); }       // C/k_B = beta^2(<H^2>-<H>^2)
};

struct TDTruncationRow {
  double w = 0;  // Boltzmann weight of the missing states in the completed partition function
  double dS = 0; // S(completed) - S(computed)
  double dC = 0; // C(completed) - C(computed)
};

// Estimate from the computed levels and the missing levels of a shell; energies are beta*E.
inline TDTruncationRow evaluate_td_truncation(const std::vector<std::pair<double, double>> &present,
                                              const std::vector<std::pair<double, double>> &missing) {
  if (present.empty() || missing.empty()) return {};
  const auto minimum = std::min_element(present.begin(), present.end())->first;
  const auto full_min = std::min(minimum, std::min_element(missing.begin(), missing.end())->first);
  TDSums p, f;
  for (const auto &[e, m] : present) { p.add(e - minimum, m); f.add(e - full_min, m); }
  TDSums q;
  for (const auto &[e, m] : missing) { q.add(e - full_min, m); f.add(e - full_min, m); }
  return {q.Z / f.Z, f.S() - p.S(), f.C() - p.C()};
}

class TDTruncation {
 private:
   const Params &P;
   std::ofstream F;
   std::string name;
   std::vector<std::pair<double, double>> discarded; // discarded multiplets of the previous shell: (E/omega_N, m)
   double prev_scale = 0;
   TDTruncationRow max_row;
   double T_dS = 0, T_dC = 0, T_w = 0;

 public:
   explicit TDTruncation(const Params &P_, const bool enabled, const std::string &filename = "td_truncation.dat") : P(P_) {
     if (!enabled) return;
     F = safe_open(filename);
     name = filename;
     F << "# Truncation-error estimate for td: missing states of shell N rebuilt from the multiplets discarded at shell N-1\n";
     F << "# d=" << P.combs << " betabar=" << P.betabar << "\n";
     F << "# N ndx T truncated w dS dC\n";
   }

   // diag: truncation decision. td_diag: full spectrum. Only the present
   // levels are projected; keep both parent parities for the next shell.
   template <scalar S, typename MF>
   void measure(const Step &step, const DiagInfo<S> &diag, const DiagInfo<S> &td_diag, MF mult, const DiagInfo<S> *selected = nullptr) {
     if (!F.is_open()) return;
     const double factor = step.TD_factor();
     TDTruncationRow row;
     const bool truncated_prev = !discarded.empty();
     if (truncated_prev) {
       std::vector<std::pair<double, double>> present, missing;
       for (const auto &[I, eig] : selected ? *selected : td_diag)
         for (const auto e : eig.values.all_rel_zero()) present.emplace_back(factor * e, mult(I));
       const double ratio = prev_scale / step.scale(); // omega_{N-1}/omega_N
       // Half of the new site's states combine with each parent to give the selected parity.
       const double copies = selected ? 0.5 * P.combs : double(P.combs);
       for (const auto &[e, m] : discarded) missing.emplace_back(factor * e * ratio, copies * m);
       row = evaluate_td_truncation(present, missing);
     }
     F << step.get_trueN() + 1 << " " << step.ndx() << " " << fmt::format("{:.10e}", step.Teff()) << " "
       << (truncated_prev ? 1 : 0) << " " << fmt::format("{:.6e} {:.6e} {:.6e}", row.w, row.dS, row.dC) << std::endl;
     if (row.w > max_row.w) { max_row.w = row.w; T_w = step.Teff(); }
     if (std::abs(row.dS) > std::abs(max_row.dS)) { max_row.dS = row.dS; T_dS = step.Teff(); }
     if (std::abs(row.dC) > std::abs(max_row.dC)) { max_row.dC = row.dC; T_dC = step.Teff(); }
     // Multiplets discarded at this shell, for the next one.
     discarded.clear();
     for (const auto &[I, eig] : td_diag) {
       const auto it = diag.find(I);
       const size_t nkept = it == diag.end() ? 0 : it->second.getnrkept();
       size_t k = 0;
       for (const auto e : eig.values.all_rel_zero())
         if (k++ >= nkept) discarded.emplace_back(e, mult(I));
     }
     prev_scale = step.scale();
     if (step.last())
       fmt::print("td truncation estimate: max w={:.3e} at T={:.3e}, max |dS|={:.3e} at T={:.3e}, max |dC|={:.3e} at T={:.3e}\n",
                  max_row.w, T_w, std::abs(max_row.dS), T_dS, std::abs(max_row.dC), T_dC);
   }
   void close() { safe_close(F, name); }
};

} // namespace NRG

#endif
