#include <array>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <optional>
#include <stdexcept>
#include <vector>

#include "../apply-matrix-chain.hpp"
#include "table_terms.hpp"
#include "su2-tables.hpp"

namespace NRG {

using std::sqrt;

// SU(2) spin and Z2 mirror parity P (exchange of the two channels), without charge conservation (superconducting
// baths). The multiplets of the added sites are eigenstates of the mirror operator; the coefficient tables are generated
// at run time (c++/su2_shell.hpp); the Mathematica tables in coefnew/spsu2lr are the reference for
// test/unit/symmetry/su2_shell.cpp. The Wilson chains of the two channels are equal (mirror symmetry), including the
// pairing: the parts of the on-site pairing of one channel that change the parity cancel in the sum over the channels.
template<typename SC>
class SymmetrySPSU2LR : public SymLR<SC> {
 private:
   using Symmetry<SC>::P;
   using Symmetry<SC>::In;
   using Symmetry<SC>::QN;
   using Qn = SU2Shell::Qn;

   std::optional<SU2Shell::Shell> shell;
   std::vector<std::vector<AbelianShell::Entry<double>>> pairing; // [site channel] isospin x, entries i < j

   // Coefficients for the spin and parity J = (2S, P) of the new subspace (Hamiltonian, <||f||>) or of the bra
   // (recalculation of operators of the previous sites)
   struct Coefficients {
     std::vector<std::vector<AbelianShell::Entry<double>>> hop, anomalous; // [site channel]
     std::vector<std::array<std::vector<SU2Shell::Row>, 4>> f;  // [channel][I1 = (SSp+1, Pp), (SSp-1, Pp), (SSp+1, -Pp), (SSp-1, -Pp)]
     std::array<std::vector<SU2Shell::Row>, 2> doublet;         // [Ip = (SS1+1, P1), (SS1-1, P1)], even operators
     std::array<std::vector<SU2Shell::Row>, 3> triplet;         // [Ip = (SS1, P1), (SS1+2, P1), (SS1-2, P1)], even operators
   };
   SU2Shell::Cache<std::array<int, 2>, Coefficients> cache;

   const Coefficients &coefficients(const Qn &J) const {
     return cache.get({J[0], J[1]}, [&] {
       using AbelianShell::Spin;
       Coefficients n;
       for (std::size_t ch = 0; ch < 2; ++ch) {
         n.hop.push_back(shell->coupling({{Qn{1, 0}, 1.0, &shell->c(ch, Spin::up)}, {Qn{-1, 0}, 1.0, &shell->c(ch, Spin::down)}}, Qn{1, 0}, J));
         n.anomalous.push_back(
            shell->coupling({{Qn{1, 0}, 1.0, &shell->cdag(ch, Spin::down)}, {Qn{-1, 0}, -1.0, &shell->cdag(ch, Spin::up)}}, Qn{1, 0}, J));
         const std::vector<SU2Shell::Component> comps{{Qn{1, 0}, shell->cdag(ch, Spin::up)}, {Qn{-1, 0}, shell->cdag(ch, Spin::down)}};
         std::array<std::vector<SU2Shell::Row>, 4> f;
         for (std::size_t k = 0; k < 4; ++k) f[k] = shell->recalc_site(comps, Qn{1, 0}, Qn{J[0] + (k % 2 == 0 ? 1 : -1), k < 2 ? J[1] : -J[1]}, J);
         n.f.push_back(std::move(f));
       }
       n.doublet = {shell->recalc_tensor(Qn{1, 1}, J, Qn{J[0] + 1, J[1]}, true), shell->recalc_tensor(Qn{1, 1}, J, Qn{J[0] - 1, J[1]}, true)};
       n.triplet = {shell->recalc_tensor(Qn{2, 1}, J, J, false), shell->recalc_tensor(Qn{2, 1}, J, Qn{J[0] + 2, J[1]}, false),
                    shell->recalc_tensor(Qn{2, 1}, J, Qn{J[0] - 2, J[1]}, false)};
       return n;
     });
   }
   [[nodiscard]] static Qn twoJ(const Invar &I) { return {I.get("SS") - 1, I.get("P")}; }

 public:
   using Matrix = typename traits<SC>::Matrix;
   using t_matel = typename traits<SC>::t_matel;
   SymmetrySPSU2LR(const Params &P) : SymLR<SC>(P, {td::su2_z_square("<Sz^2>", "SS")}, Invar(1,1)) {
     initInvar({
        {"SS", additive},     // spin
        {"P", multiplicative} // parity
     });
   }

  size_t mult(const Invar &I) const override { return I.get("SS"); }

  bool Invar_allowed(const Invar &I) const override { return I.get("SS") > 0; }

  bool triangle_inequality(const Invar &I1, const Invar &I2, const Invar &I3) const override {
    return su2_triangle_inequality(I1.get("SS"), I2.get("SS"), I3.get("SS")) && z2_equality(I1.get("P"), I2.get("P"), I3.get("P"));
  }

  void load() override {
    if (P.channels != 2) throw std::invalid_argument("Symmetry SPSU2LR requires two channels.");
    auto spec = SU2Shell::spin_spec(2, false);
    spec.mirror = true;
    shell.emplace(2, spec);
    my_assert(shell->size() == P.combs);
    for (std::size_t i = 1; i <= shell->size(); ++i) {
      In[i] = shell->in(i);
      QN[i] = shell->qn(i);
    }
    pairing.clear();
    for (std::size_t ch = 0; ch < 2; ++ch) {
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

  DECL;
  bool uses_pairing() const override { return true; }
  bool uses_anomalous_hopping() const override { return true; }
  HAS_DOUBLET;
  HAS_TRIPLET;
};

// Hopping and anomalous hopping between the previous sites and the added sites, on-site energies (expectation values of
// the numbers of electrons of each channel), and on-site pairing.
template<typename SC>
void SymmetrySPSU2LR<SC>::make_matrix(Matrix &h, const Step &step, const SubspaceDimensions &qq, const Invar &I, const InvarVec &In, const Opch<SC> &opch, const Coef<SC> &coef) const {
  if (coef.matrix_chain) return MatrixChain::add_quadratic(*this, P, *shell, twoJ(I), step, h, qq, In, opch, *coef.matrix_chain);
  const ShellTerms<SC> terms(*this, P, step, h, qq, In, opch, coef);
  const auto &c = coefficients(twoJ(I));
  for (std::size_t ch = 0; ch < 2; ++ch) {
    for (std::size_t i = 1; i <= shell->size(); ++i) terms.diag(i, ch, shell->occupancy(i, ch));
    for (const auto &[i, j, value] : c.hop[ch])
      if (terms.contributes(i, j)) terms.offdiag(i, j, ch, value);
    for (const auto &[i, j, value] : c.anomalous[ch])
      if (terms.contributes(i, j)) terms.anomalous(i, j, ch, value);
    for (const auto &[i, j, value] : pairing[ch]) terms.isospinx(i, j, ch, value);
  }
}

}

#include "nrg-recalc-SPSU2LR.hpp"
