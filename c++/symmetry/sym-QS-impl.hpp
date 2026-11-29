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

// U(1) charge and SU(2) spin symmetry. The coefficient tables of the added sites are generated at run time for any
// number of channels (c++/su2_shell.hpp); the Mathematica tables in coefnew/qs are the reference for
// test/unit/symmetry/su2_shell.cpp. With substeps, the shell is a single site of the active channel.
template<typename SC>
class SymmetryQS : public Symmetry<SC> {
 private:
   using Symmetry<SC>::P;
   using Symmetry<SC>::In;
   using Symmetry<SC>::QN;

   std::optional<SU2Shell::Shell> shell;
   std::vector<AbelianShell::Entry<double>> runghop; // on-site hopping between the two channels (rungs)

   // Coefficients that depend on the spin S = twoS/2 of the new subspace (Hamiltonian, recalculation of <||f||>) or of
   // the bra (recalculation of operators of the previous sites); computed on first use.
   struct Coefficients {
     std::vector<std::vector<AbelianShell::Entry<double>>> hop;     // [site channel]
     std::vector<std::array<std::vector<SU2Shell::Row>, 2>> f;      // [channel][S1 = Sp+1/2, Sp-1/2], twoS = twoSp
     std::array<std::vector<SU2Shell::Row>, 2> doublet;             // [Sp = S1+1/2, S1-1/2]
     std::array<std::vector<SU2Shell::Row>, 3> triplet;             // [Sp = S1, S1+1, S1-1]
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
   SymmetryQS(const Params &P) : Symmetry<SC>(P, {td::su2_z_square("<Sz^2>", "SS"), td::mean("<Q>", "Q"), td::square("<Q^2>", "Q")}, Invar(0,1), Invar(1,2)) {
     initInvar({
       {"Q", additive}, // charge
       {"SS", additive} // spin
     });
   }

   // Multiplicity of the (Q,SS) subspace is 2S+1 = SS.
   size_t mult(const Invar &I) const override { return I.get("SS"); }

   bool triangle_inequality(const Invar &I1, const Invar &I2, const Invar &I3) const override {
     return u1_equality(I1.get("Q"), I2.get("Q"), I3.get("Q")) && su2_triangle_inequality(I1.get("SS"), I2.get("SS"), I3.get("SS"));
   }

   bool Invar_allowed(const Invar &I) const override { return I.get("SS") > 0; }

   void load() override {
     shell.emplace(P.substeps ? std::size_t{1} : std::size_t(P.channels));
     if (shell->size() != P.combs) throw std::invalid_argument(fmt::format("QS shell has {} states, expected combs={}.", shell->size(), P.combs));
     for (std::size_t i = 1; i <= shell->size(); ++i) {
       In[i] = shell->in(i);
       QN[i] = shell->qn(i);
     }
     runghop = shell->channels() == 2 ? shell->site_scalar(AbelianShell::hop(0, 1)) : std::vector<AbelianShell::Entry<double>>{};
   }

   double dynamicsusceptibility_factor(const Invar &Ip, const Invar &I1) const override {
     check_diff(Ip, I1, "Q", 0);
     return su2_triplet_factor(Ip.get("SS"), I1.get("SS"));
   }

   double specdens_factor(const Invar &Ip, const Invar &I1) const override {
     check_diff(Ip, I1, "Q", 1);
     return su2_doublet_factor(Ip.get("SS"), I1.get("SS"));
   }

   bool project_subspace(const Invar &I, const std::string &p) const override {
     if (p == ""s || p == "trivial"s) {
       return true;
     } else if (p == "evenQ"s) {
       return is_even(I.get("Q"));
     } else if (p == "oddQ"s) {
       return is_odd(I.get("Q"));
     } else throw std::runtime_error(fmt::format("Unknown projection type {} for symmetry QS.", p));
   }

   DECL;
   HAS_DOUBLET;
   HAS_TRIPLET;
   HAS_GLOBAL;
   HAS_SUBSTEPS;
   void show_coefficients(const Step &, const Coef<SC> &) const override;
};

// Hopping between the previous sites and the added sites, on-site energies, and (rungs) the channel-mixing terms. With
// substeps, the shell is one site of channel M; ShellTerms takes the coefficients and <||f||> of channel M.
template<typename SC>
void SymmetryQS<SC>::make_matrix(Matrix &h, const Step &step, const SubspaceDimensions &qq, const Invar &I, const InvarVec &In,
                                 const Opch<SC> &opch, const Coef<SC> &coef) const {
  const ShellTerms<SC> terms(*this, P, step, h, qq, In, opch, coef);
  if (P.substeps) my_assert(P.coeffactor == 1 && !P.rungs);
  const auto &c = coefficients(I.get("SS") - 1);
  const auto K = shell->channels();
  for (std::size_t ch = 0; ch < K; ++ch) {
    for (const auto &[i, j, value] : c.hop[ch])
      if (terms.contributes(i, j)) terms.offdiag(i, j, ch, value);
    for (std::size_t i = 1; i <= shell->size(); ++i) terms.diag(i, ch, shell->electrons(i, ch));
  }
  if (P.rungs) {
    my_assert(K == 2);
    for (std::size_t ch = 0; ch < 2; ++ch) // f^dag_{N,ch} a_{N+1,1-ch}
      for (const auto &[i, j, value] : c.hop[1 - ch])
        if (terms.contributes(i, j)) terms.offdiag_mix(i, j, ch, value);
    for (const auto &[i, j, value] : runghop) terms.runghop(i, j, value);
  }
}

template<typename SC>
void SymmetryQS<SC>::show_coefficients(const Step &step, const Coef<SC> &coef) const {
  Symmetry<SC>::show_coefficients(step, coef);
  if (P.silent) return;
  if (P.rungs)
    for (auto i = 0; i < P.channels; i++)
      std::cout << "[" << i + 1 << "]"
           << " xi_rung(" << step.N() << ")=" << coef.xiR(step.N(), i) << " zeta_rung(" << step.N() + 1 << ")="
           << coef.zetaR(step.N() + 1, i) << std::endl;
}

}

#include "nrg-recalc-QS.hpp"
