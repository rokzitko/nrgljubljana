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

// U(1) charge, U(1) spin projection, and Z2 mirror parity P (exchange of the two channels). The states of the added
// sites are eigenstates of the mirror operator (c++/su2_shell.hpp, without SU(2) factors); the Mathematica tables in
// coefnew/qszlr are the reference for test/unit/symmetry/su2_shell.cpp. The Wilson chains of the two channels are
// equal (mirror symmetry). SSZ is 2S_z+1; it enters the U(1) factor of SU2Shell only through differences.
template<typename SC>
class SymmetryQSZLR : public SymFieldLR<SC> {
 private:
   using Symmetry<SC>::P;
   using Symmetry<SC>::In;
   using Symmetry<SC>::QN;
   using Qn = SU2Shell::Qn;

   std::optional<SU2Shell::Shell> shell;

   // Coefficients for J = (SSZ, P) of the new subspace (Hamiltonian, <||f||>) or of the bra (recalculation of operators
   // of the previous sites)
   struct Coefficients {
     std::vector<std::vector<AbelianShell::Entry<double>>> hop; // [site channel]
     std::vector<std::array<std::vector<SU2Shell::Row>, 4>> f;  // [channel][I1 = (SSZp+1, Pp), (SSZp-1, Pp), (SSZp+1, -Pp), (SSZp-1, -Pp)]
     std::array<std::vector<SU2Shell::Row>, 2> doublet;         // [Ip = (SSZ1+1, P1), (SSZ1-1, P1)], even operators
     std::array<std::vector<SU2Shell::Row>, 3> triplet;         // [Ip = (SSZ1, P1), (SSZ1+2, P1), (SSZ1-2, P1)], even operators
   };
   SU2Shell::Cache<std::array<int, 2>, Coefficients> cache;

   const Coefficients &coefficients(const Qn &J) const {
     return cache.get({J[0], J[1]}, [&] {
       using AbelianShell::Spin;
       Coefficients n;
       for (std::size_t ch = 0; ch < 2; ++ch) {
         // f^dag_{N,s} raises 2S_z by 2s
         n.hop.push_back(shell->coupling({{Qn{1, 0}, 1.0, &shell->c(ch, Spin::up)}, {Qn{-1, 0}, 1.0, &shell->c(ch, Spin::down)}}, Qn{}, J));
         const std::vector<SU2Shell::Component> comps{{Qn{1, 0}, shell->cdag(ch, Spin::up)}, {Qn{-1, 0}, shell->cdag(ch, Spin::down)}};
         std::array<std::vector<SU2Shell::Row>, 4> f;
         for (std::size_t k = 0; k < 4; ++k) f[k] = shell->recalc_site(comps, Qn{}, Qn{J[0] + (k % 2 == 0 ? 1 : -1), k < 2 ? J[1] : -J[1]}, J);
         n.f.push_back(std::move(f));
       }
       n.doublet = {shell->recalc_tensor(Qn{0, 1}, J, Qn{J[0] + 1, J[1]}, true), shell->recalc_tensor(Qn{0, 1}, J, Qn{J[0] - 1, J[1]}, true)};
       n.triplet = {shell->recalc_tensor(Qn{0, 1}, J, J, false), shell->recalc_tensor(Qn{0, 1}, J, Qn{J[0] + 2, J[1]}, false),
                    shell->recalc_tensor(Qn{0, 1}, J, Qn{J[0] - 2, J[1]}, false)};
       return n;
     });
   }
   [[nodiscard]] static Qn twoJ(const Invar &I) { return {I.get("SSZ"), I.get("P")}; }

 public:
   using Matrix = typename traits<SC>::Matrix;
   using t_matel = typename traits<SC>::t_matel;
   SymmetryQSZLR(const Params &P) : SymFieldLR<SC>(P, {td::sz_square("<Sz^2>"), td::sz("<Sz>"), td::mean("<Q>", "Q"), td::square("<Q^2>", "Q")}, Invar(0,0,1)) {
     initInvar({
        {"Q", additive},      // charge
        {"SSZ", additive},    // spin projection
        {"P", multiplicative} // parity
     });
   }

  bool triangle_inequality(const Invar &I1, const Invar &I2, const Invar &I3) const override {
    return u1_equality(I1.get("Q"), I2.get("Q"), I3.get("Q")) && u1_equality(I1.get("SSZ"), I2.get("SSZ"), I3.get("SSZ"))
       && z2_equality(I1.get("P"), I2.get("P"), I3.get("P"));
  }

  void load() override {
    if (P.channels != 2) throw std::invalid_argument("Symmetry QSZLR requires two channels.");
    AbelianShell::Operator twosz;
    for (std::size_t ch = 0; ch < 2; ++ch) twosz = twosz + 2.0 * AbelianShell::spinz(ch);
    shell.emplace(2, SU2Shell::Spec{{}, {twosz}, true, true, true, {}, true, {}, -1});
    my_assert(shell->size() == P.combs);
    for (std::size_t i = 1; i <= shell->size(); ++i) {
      In[i] = shell->in(i);
      QN[i] = shell->qn(i);
    }
  }

  DECL;
  HAS_DOUBLET;
  HAS_TRIPLET;
};

// Hopping between the previous sites and the added sites, and on-site energies (expectation values of the numbers of
// electrons of each channel; the on-site energies of the two channels are equal).
template<typename SC>
void SymmetryQSZLR<SC>::make_matrix(Matrix &h, const Step &step, const SubspaceDimensions &qq, const Invar &I, const InvarVec &In, const Opch<SC> &opch, const Coef<SC> &coef) const {
  if (coef.matrix_chain) return MatrixChain::add_quadratic(*this, P, *shell, twoJ(I), step, h, qq, In, opch, *coef.matrix_chain);
  const ShellTerms<SC> terms(*this, P, step, h, qq, In, opch, coef);
  const auto &c = coefficients(twoJ(I));
  for (std::size_t ch = 0; ch < 2; ++ch) {
    for (std::size_t i = 1; i <= shell->size(); ++i) terms.diag(i, ch, shell->occupancy(i, ch));
    for (const auto &[i, j, value] : c.hop[ch])
      if (terms.contributes(i, j)) terms.offdiag(i, j, ch, value);
  }
}

}

#include "nrg-recalc-QSZLR.hpp"
