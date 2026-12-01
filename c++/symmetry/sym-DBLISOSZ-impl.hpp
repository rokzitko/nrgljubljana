#include <array>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "../apply-matrix-chain.hpp"
#include "table_terms.hpp"
#include "su2-tables.hpp"

namespace NRG {

using std::pow;
using std::sqrt;

// One SU(2) isospin per channel (two channels) and the U(1) spin projection. The operator f of each channel is an
// isospinor of the isospin of its channel (the two spin components carry SSZ +- 1); the coefficient tables are
// generated at run time for both parities of the site index (c++/su2_shell.hpp); the Mathematica tables in
// coefnew/dblisosz are the reference for test/unit/symmetry/su2_shell.cpp. SSZ is 2S_z+1; it enters the U(1) factor of
// SU2Shell only through differences.
template<typename SC>
class SymmetryDBLISOSZ : public SymField<SC> {
 private:
   using Symmetry<SC>::P;
   using Symmetry<SC>::In;
   using Symmetry<SC>::QN;
   using Qn = SU2Shell::Qn;

   std::array<std::optional<SU2Shell::Shell>, 2> shells; // [parity of the index of the added sites]

   // Coefficients for the parity p of the index of the added sites and J = (2I1, 2I2, SSZ) of the new subspace
   // (Hamiltonian, <||f||>) or of the bra (recalculation of operators of the previous sites)
   struct Coefficients {
     std::array<std::vector<AbelianShell::Entry<double>>, 2> hop;     // [site channel], i < j
     std::array<std::array<std::vector<SU2Shell::Row>, 4>, 2> f;      // [channel][I1 = Ip + (+1, +1), (+1, -1), (-1, +1), (-1, -1) in (isospin of the channel, SSZ)]
     std::array<std::vector<SU2Shell::Row>, 8> doublet;               // [Ip = I1 + doublet_shifts]
   };
   SU2Shell::Cache<std::array<int, 4>, Coefficients> cache;
   static constexpr std::array<Qn, 8> doublet_shifts{Qn{-1, 0, -1}, Qn{-1, 0, 1}, Qn{1, 0, -1}, Qn{1, 0, 1},
                                                     Qn{0, -1, -1}, Qn{0, -1, 1}, Qn{0, 1, -1}, Qn{0, 1, 1}};
   [[nodiscard]] static Qn shifted(const Qn &J, const Qn &d) { return {J[0] + d[0], J[1] + d[1], J[2] + d[2]}; }
   [[nodiscard]] static Qn f_shift(const std::size_t ch, const std::size_t k) {
     Qn d{};
     d[ch] = k < 2 ? 1 : -1;
     d[2] = k % 2 == 0 ? 1 : -1;
     return d;
   }

   const Coefficients &coefficients(const std::size_t p, const Qn &J) const {
     return cache.get({int(p), J[0], J[1], J[2]}, [&] {
       const auto &shell = *shells[p];
       Coefficients n;
       for (std::size_t ch = 0; ch < 2; ++ch) {
         n.hop[ch] = SU2Shell::ISO::hop_isospinor(shell, ch, p, 0, ch, 2, J);
         for (std::size_t k = 0; k < 4; ++k) n.f[ch][k] = SU2Shell::ISO::recalc_f_isospinor(shell, ch, p, 0, ch, 2, shifted(J, f_shift(ch, k)), J);
       }
       for (std::size_t k = 0; k < 8; ++k) n.doublet[k] = shell.recalc_tensor(k < 4 ? Qn{1, 0, 0} : Qn{0, 1, 0}, J, shifted(J, doublet_shifts[k]), true);
       return n;
     });
   }
   [[nodiscard]] static Qn twoJ(const Invar &I) { return {I.get("II1") - 1, I.get("II2") - 1, I.get("SSZ")}; }
   [[nodiscard]] static Invar invar(const Qn &J) { return Invar(J[0] + 1, J[1] + 1, J[2]); }
   // parity of the index of the sites added in this step (step.getnn() is the index of the last site before)
   [[nodiscard]] static std::size_t parity(const Step &step) { return std::size_t(step.getnn() + 1) % 2; }

 public:
   using Matrix = typename traits<SC>::Matrix;
   using t_matel = typename traits<SC>::t_matel;
   SymmetryDBLISOSZ(const Params &P) : SymField<SC>(P, {td::sz_square("<Sz^2>"), td::sz("<Sz>"), td::su2_z_square("<Q1^2>", "II1", 4), td::su2_z_square("<Q2^2>", "II2", 4)}, Invar(1, 1, 0)) {
     initInvar({
        {"II1", additive}, // isospin 1
        {"II2", additive}, // isospin 2
        {"SSZ", additive}  // spin projection
     });
   }

   bool triangle_inequality(const Invar &I1, const Invar &I2, const Invar &I3) const override {
     return su2_triangle_inequality(I1.get("II1"), I2.get("II1"), I3.get("II1"))
       && su2_triangle_inequality(I1.get("II2"), I2.get("II2"), I3.get("II2")) && u1_equality(I1.get("SSZ"), I2.get("SSZ"), I3.get("SSZ"));
   }

  size_t mult(const Invar &I) const override { return I.get("II1") * I.get("II2"); }

  bool Invar_allowed(const Invar &I) const override { return (I.get("II1") > 0) && (I.get("II2") > 0); }

  double specdens_factor(const Invar &Ip, const Invar &I1) const override {
    check_abs_diff(Ip, I1, "SSZ", 1);
    return two_su2_doublet_factor(Ip, I1, "II1", "II2");
  }

  void load() override {
    if (P.channels != 2) throw std::invalid_argument("Symmetry DBLISOSZ requires two channels.");
    for (std::size_t p = 0; p < 2; ++p) {
      shells[p].emplace(2, SU2Shell::ISO::spec_isospin_channels(2, p, true));
      my_assert(shells[p]->size() == P.combs);
    }
    for (std::size_t i = 1; i <= shells[0]->size(); ++i) {
      my_assert(shells[0]->in(i) == shells[1]->in(i) && shells[0]->qn(i) == shells[1]->qn(i));
      In[i] = shells[0]->in(i);
      QN[i] = shells[0]->qn(i);
    }
  }

  DECL;
  HAS_DOUBLET;
  HAS_GLOBAL;
};

// Hopping between the previous sites and the added sites. The on-site energies vanish (particle-hole symmetry).
template<typename SC>
void SymmetryDBLISOSZ<SC>::make_matrix(Matrix &h, const Step &step, const SubspaceDimensions &qq, const Invar &I, const InvarVec &In, const Opch<SC> &opch, const Coef<SC> &coef) const {
  if (coef.matrix_chain) return MatrixChain::add_quadratic(*this, P, *shells[parity(step)], twoJ(I), step, h, qq, In, opch, *coef.matrix_chain);
  const ShellTerms<SC> terms(*this, P, step, h, qq, In, opch, coef);
  const auto &c = coefficients(parity(step), twoJ(I));
  for (std::size_t ch = 0; ch < 2; ++ch)
    for (const auto &[i, j, value] : c.hop[ch])
      if (terms.contributes(i, j)) terms.offdiag(i, j, ch, value);
}

}

#include "nrg-recalc-DBLISOSZ.hpp"
