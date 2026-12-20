#ifndef _step_hpp_
#define _step_hpp_

#include <algorithm>
#include <cstddef>
#include <string>
#include <map>
#include <vector>
#include <utility>
#include "params.hpp"
#include "numerics.hpp"
#include "io.hpp"

#include <fmt/format.h>

namespace NRG {

using ShellEnergySlopes = std::map<Invar, std::vector<double>>;

using std::string_literals::operator""s;

class Step {
 private:
   // N denotes the order of the Hamiltonian. N=0 corresponds to H_0, i.e. the initial Hamiltonian
   int trueN = 0;   // "true N", sets the energy scale, it may be negative, trueN <= ndxN
   size_t ndxN = 0; // "index N", iteration step, used as an array index, ndxN >= 0
   const Params &P; // reference to parameters (beta, T)
   RUNTYPE runtype; // NRG vs. DM-NRG run
   bool truncated = false;
   const ShellEnergySlopes *energy_slopes_ = nullptr;
 public:
   void set_energy_slopes(const ShellEnergySlopes *slopes) noexcept { energy_slopes_ = slopes; }
   [[nodiscard]] const ShellEnergySlopes *energy_slopes() const noexcept { return energy_slopes_; }
   void set(const int newN) noexcept {
     trueN = newN;
     ndxN = std::max(newN, 0);
   }
   void init() noexcept { set(int(P.first_iteration())); truncated = false; }
   void mark_truncated() noexcept { truncated = true; }
   [[nodiscard]] bool exact_final_shell() const noexcept { return !truncated && trueN == int(P.Nmax) - 1; }
   Step(const Params &P_, const RUNTYPE runtype_ = RUNTYPE::NRG) noexcept : P(P_), runtype(runtype_) { init(); }
   void next() noexcept { trueN++; ndxN++; }
   [[nodiscard]] constexpr auto N() const noexcept { return ndxN; }
   [[nodiscard]] constexpr auto ndx() const noexcept { return ndxN; }
   [[nodiscard]] auto energyscale() const noexcept { return P.SCALE(trueN+1); } // current energy scale in units of bandwidth D
   [[nodiscard]] auto scale() const noexcept { // scale factor as used in the calculation
     return P.absolute ? 1.0 : energyscale();
   }
   [[nodiscard]] auto unscale() const noexcept { // 'unscale' parameter for dimensionless quantities
     return P.absolute ? energyscale() : 1.0;
   }
   [[nodiscard]] auto Teff() const noexcept { return energyscale()/P.betabar; }  // effective temperature for thermodynamic calculations
   [[nodiscard]] auto TD_factor() const noexcept { return P.betabar / unscale(); }
   [[nodiscard]] auto scT() const noexcept { return scale()/P.T; } // Physical inverse temperature in the units of the eigensystem.
   [[nodiscard]] std::pair<size_t, size_t> NM() const noexcept {
     const size_t N = ndxN / P.channels;
     const size_t M = ndxN - N*P.channels; // M ranges 0..channels-1
     return {N, M};
   }
   [[nodiscard]] size_t added_site() const noexcept { return (P.substeps ? NM().first : ndxN) + 1; }
   [[nodiscard]] size_t first_channel() const noexcept { return P.substeps ? NM().second : 0; }
   void infostring() const {
     auto info = fmt::format(" ***** [{}] Iteration {}/{} (scale {}) ***** ", runtype == RUNTYPE::NRG ? "NRG"s : "DM"s,
                             ndxN+1, int(P.Nmax), energyscale());
     info += P.substeps ? fmt::format(" step {} substep {}", NM().first+1, NM().second+1) : "";
     color_print(P.pretty_out, fmt::emphasis::bold, "\n{}\n", info);
   }
   // The FT seed has a distinct (possibly negative) shell number. DM starts one step later.
   [[nodiscard]] int patch_begin() const noexcept { return int(P.first_iteration()) - int(nrg() && P.calc0); }
   [[nodiscard]] bool first_patch() const noexcept { return trueN - (P.NN1 ? 1 : 2) < patch_begin(); }
   [[nodiscard]] bool last_patch() const noexcept { return trueN + (P.NN1 ? 1 : 2) >= int(P.Nmax); }
   [[nodiscard]] double patch_factor() const noexcept {
     return !P.NN1 && P.NN2avg && int(P.Nmax) - patch_begin() > 1 ? 0.5 : 1.0;
   }
   [[nodiscard]] auto N_for_merging() const noexcept {
     if (P.NN1 || P.NN2avg || int(P.Nmax) - patch_begin() == 1) return true;
     return P.NN2even ? is_even(trueN) : is_odd(trueN);
   }
   [[nodiscard]] size_t firstndx() const noexcept { return P.first_iteration(); }
   [[nodiscard]] size_t lastndx() const noexcept { return P.Nmax-1; }
   // Return true if this is the first step of the NRG iteration
   [[nodiscard]] auto first() const noexcept { return ndxN == firstndx(); }
   // Return true if N is the last step of the NRG iteration
   [[nodiscard]] auto last(int N) const noexcept {
     return N == lastndx();
   }
   [[nodiscard]] auto last() const noexcept { return last(int(ndxN)); }
   [[nodiscard]] auto end() const noexcept { return ndxN >= P.Nmax; } // ndxN is outside the allowed range
   void set_last() noexcept {
     set(int(lastndx()));
   }
   [[nodiscard]] constexpr bool nrg() const noexcept { return runtype == RUNTYPE::NRG; }
   [[nodiscard]] constexpr auto dmnrg() const noexcept { return runtype == RUNTYPE::DMNRG; }
   // Index 'n' of the last site in the existing chain, f_n (at iteration 'N'). The site being added is f_{n+1}. This
   // is the value that we use in building the matrix.
   [[nodiscard]] constexpr auto getnn() const noexcept { return ndxN; }
   [[nodiscard]] constexpr auto get_trueN() const noexcept { return trueN; }
   [[nodiscard]] constexpr auto get_ndxN() const noexcept { return ndxN; }
   [[nodiscard]] constexpr auto get_runtype() const noexcept { return runtype; }
   [[nodiscard]] constexpr bool operator==(const Step &other) const noexcept {
     return trueN == other.get_trueN() && ndxN == other.get_ndxN() && runtype == other.get_runtype();
   }
};

} // namespace

#endif
