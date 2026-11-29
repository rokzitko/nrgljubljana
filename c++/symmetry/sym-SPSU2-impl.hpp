#include <array>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <iostream>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <ostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "table_terms.hpp"
#include "su2_shell.hpp"

namespace NRG {

using std::sqrt;
using std::string_literals::operator""s;

// SU(2) spin symmetry without charge conservation (superconducting baths). The coefficient tables of the added sites
// are generated at run time for any number of channels (c++/su2_shell.hpp, without the charge label); the Mathematica
// tables in coefnew/spsu2 are the reference for test/unit/symmetry/su2_shell.cpp. With substeps, the shell is a single
// site of the active channel.
template<typename SC>
class SymmetrySPSU2 : public Symmetry<SC> {
  private:
   using Symmetry<SC>::P;
   using Symmetry<SC>::In;
   using Symmetry<SC>::QN;

   std::optional<SU2Shell::Shell> shell;
   std::vector<std::vector<AbelianShell::Entry<double>>> pairing; // [site channel] isospin x, entries i < j

   // Coefficients that depend on the spin S = twoS/2 of the new subspace (Hamiltonian, recalculation of <||f||>) or of
   // the bra (recalculation of operators of the previous sites); computed on first use.
   struct Coefficients {
     std::vector<std::vector<AbelianShell::Entry<double>>> hop, anomalous; // [site channel]
     std::vector<std::array<std::vector<SU2Shell::Row>, 2>> f;            // [channel][S1 = Sp+1/2, Sp-1/2], twoS = twoSp
     std::array<std::vector<SU2Shell::Row>, 2> doublet;                   // [Sp = S1+1/2, S1-1/2]
     std::array<std::vector<SU2Shell::Row>, 3> triplet;                   // [Sp = S1, S1+1, S1-1]
   };
   mutable std::mutex cache_mutex;
   mutable std::map<int, std::shared_ptr<const Coefficients>> cache;

   const Coefficients &coefficients(const int twoS) const {
     const std::lock_guard lock(cache_mutex);
     auto &c = cache[twoS];
     if (!c) {
       auto n = std::make_shared<Coefficients>();
       const auto K = shell->channels();
       for (std::size_t ch = 0; ch < K; ++ch) {
         n->hop.push_back(shell->hop(ch, twoS));
         n->anomalous.push_back(shell->anomalous(ch, twoS));
         n->f.push_back({shell->recalc_f(ch, twoS, +1), shell->recalc_f(ch, twoS, -1)});
       }
       n->doublet = {shell->recalc_tensor(1, twoS, twoS + 1, true), shell->recalc_tensor(1, twoS, twoS - 1, true)};
       n->triplet = {shell->recalc_tensor(2, twoS, twoS, false), shell->recalc_tensor(2, twoS, twoS + 2, false),
                     shell->recalc_tensor(2, twoS, twoS - 2, false)};
       c = std::move(n);
     }
     return *c;
   }

   [[nodiscard]] Invar ancestor_of(const Invar &I, const std::size_t i) const {
     auto anc = I;
     anc.combine(shell->in(i));
     return anc;
   }
   [[nodiscard]] RecalcTable<SC> table(const std::vector<SU2Shell::Row> &rows, const Invar &I1, const Invar &Ip) const {
     RecalcTable<SC> t;
     t.reserve(rows.size());
     for (const auto &r : rows) t.push_back({r.i1, r.ip, ancestor_of(I1, r.i1), ancestor_of(Ip, r.ip), coef_traits<SC>(r.factor)});
     return t;
   }
   [[nodiscard]] static RecalcFTable<SC> ftable(const std::vector<SU2Shell::Row> &rows) {
     RecalcFTable<SC> t;
     t.reserve(rows.size());
     for (const auto &r : rows) t.push_back({r.i1, r.ip, coef_traits<SC>(r.factor)});
     return t;
   }

  public:
   using Matrix = typename traits<SC>::Matrix;
   using t_matel = typename traits<SC>::t_matel;
   SymmetrySPSU2(const Params &P) : Symmetry<SC>(P, {td::su2_z_square("<Sz^2>", "SS")}, Invar(1)) {
     initInvar({
        {"SS", additive} // spin
     });
   }

  // Multiplicity of the I=(SS) subspace = 2S+1 = SS.
  size_t mult(const Invar &I) const override { return I.get("SS"); }

  bool Invar_allowed(const Invar &I) const override { return I.get("SS") > 0; }

  bool triangle_inequality(const Invar &I1, const Invar &I2, const Invar &I3) const override {
    return su2_triangle_inequality(I1.get("SS"), I2.get("SS"), I3.get("SS"));
  }

  void load() override {
    shell.emplace(P.substeps ? std::size_t{1} : std::size_t(P.channels), false);
    if (shell->size() != P.combs) throw std::invalid_argument(fmt::format("SPSU2 shell has {} states, expected combs={}.", shell->size(), P.combs));
    for (std::size_t i = 1; i <= shell->size(); ++i) {
      In[i] = shell->in(i);
      QN[i] = shell->qn(i);
    }
    pairing.clear();
    for (std::size_t ch = 0; ch < shell->channels(); ++ch) {
      std::vector<AbelianShell::Entry<double>> e;
      for (const auto &x : shell->site_scalar(AbelianShell::isospinx(ch)))
        if (x.i < x.j) e.push_back(x); // the bra has fewer electrons, see ShellTerms::isospinx()
      pairing.push_back(std::move(e));
    }
  }

  double dynamicsusceptibility_factor(const Invar &Ip, const Invar &I1) const override {
    return su2_triplet_factor(Ip.get("SS"), I1.get("SS"));
  }

  double specdens_factor(const Invar &Ip, const Invar &I1) const override {
    return su2_doublet_factor(Ip.get("SS"), I1.get("SS"));
  }

  bool project_subspace(const Invar &I, const std::string &p) const override {
    if (p == ""s || p == "trivial"s) {
      return true;
    } else if (p == "even"s) {  // even particule number is half-interger spin, SS=1,3,5,...
      return is_odd(I.get("SS"));
    } else if (p == "odd"s) {   // odd particle number is integer spin, SS=2,4,...
      return is_even(I.get("SS"));
    } else throw std::runtime_error(fmt::format("Unknown projection type {} for symmetry SPSU2.", p));
  }

  void show_coefficients(const Step &step, const Coef<SC> &coef) const override {
    Symmetry<SC>::show_coefficients(step, coef);
    if (P.silent) return;
    if (!P.substeps) {
      for (size_t i = 0; i < P.coefchannels; i++) {
        const auto N = step.N();
        std::cout << "[" << i + 1 << "]"
          << " Delta(" << N+1 << ")=" << coef.delta(N+1, i) << " kappa(" << N << ")=" << coef.kappa(N, i) << std::endl;
      }
    } else {
      const auto [N, M] = step.NM();
      for (auto i = 0; i < P.coeffactor; i++) {
        const auto index = coef.delta.index(M, static_cast<SpinBlock>(i));
        std::cout << "[" << index << "]"
          << " Delta(" << N+1 << ")=" << coef.delta(N+1, index) << " kappa(" << N << ")=" << coef.kappa(N, index) << std::endl;
      }
    }
  }

  DECL;
  bool uses_pairing() const override { return true; }
  bool uses_anomalous_hopping() const override { return true; }
  HAS_DOUBLET;
  HAS_TRIPLET;
  HAS_GLOBAL;
  HAS_SUBSTEPS;
};

// Hopping and anomalous hopping between the previous sites and the added sites, on-site energies, and on-site pairing
// (isospin x; ShellTerms::isospinx() multiplies by 2 delta, since the isospin is 1/2 of the pairing operator). With
// substeps, the shell is one site of channel M; ShellTerms takes the coefficients and <||f||> of channel M.
template<typename SC>
void SymmetrySPSU2<SC>::make_matrix(Matrix &h, const Step &step, const SubspaceDimensions &qq, const Invar &I, const InvarVec &In, const Opch<SC> &opch, const Coef<SC> &coef) const {
  const ShellTerms<SC> terms(*this, P, step, h, qq, In, opch, coef);
  if (P.substeps) my_assert(P.coeffactor == 1);
  const auto &c = coefficients(I.get("SS") - 1);
  const auto K = shell->channels();
  for (std::size_t ch = 0; ch < K; ++ch) {
    for (const auto &[i, j, value] : c.hop[ch])
      if (terms.contributes(i, j)) terms.offdiag(i, j, ch, value);
    for (const auto &[i, j, value] : c.anomalous[ch])
      if (terms.contributes(i, j)) terms.anomalous(i, j, ch, value);
    for (std::size_t i = 1; i <= shell->size(); ++i) terms.diag(i, ch, shell->electrons(i, ch));
    for (const auto &[i, j, value] : pairing[ch]) terms.isospinx(i, j, ch, value);
  }
}

}

#include "nrg-recalc-SPSU2.hpp"
