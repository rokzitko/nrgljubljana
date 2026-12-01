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

using std::sqrt;

// One SU(2) isospin per channel (two channels), without spin symmetry. As for SU2 (sym-SU2-impl.hpp), the operator f of
// each channel splits into two isospinors (types 1 and 2, blocks 0 and 1 of <||f||>), here of the isospin of its own
// channel. The coefficient tables are generated at run time for both parities of the site index (c++/su2_shell.hpp);
// the Mathematica tables in coefnew/dblsu2 are the reference for test/unit/symmetry/su2_shell.cpp.
template<typename SC>
class SymmetryDBLSU2 : public Symmetry<SC> {
 private:
   using Symmetry<SC>::P;
   using Symmetry<SC>::In;
   using Symmetry<SC>::QN;
   using Qn = SU2Shell::Qn;

   std::array<std::optional<SU2Shell::Shell>, 2> shells; // [parity of the index of the added sites]

   // Coefficients for the parity p of the index of the added sites and J = (2I1, 2I2) of the new subspace (Hamiltonian,
   // <||f||>) or of the bra (recalculation of operators of the previous sites)
   struct Coefficients {
     std::array<std::array<std::vector<AbelianShell::Entry<double>>, 2>, 2> hop; // [site channel][type], i < j
     std::array<std::array<std::array<std::vector<SU2Shell::Row>, 2>, 2>, 2> f; // [channel][type][I1 = Ip + 1, Ip - 1 in the isospin of the channel]
     std::array<std::vector<SU2Shell::Row>, 4> doublet; // [Ip = I1 + (-1,0), (+1,0), (0,-1), (0,+1)]
   };
   SU2Shell::Cache<std::array<int, 3>, Coefficients> cache;
   static constexpr std::array<Qn, 4> doublet_shifts{Qn{-1, 0}, Qn{1, 0}, Qn{0, -1}, Qn{0, 1}};

   const Coefficients &coefficients(const std::size_t p, const Qn &J) const {
     return cache.get({int(p), J[0], J[1]}, [&] {
       const auto &shell = *shells[p];
       Coefficients n;
       for (std::size_t ch = 0; ch < 2; ++ch)
         for (int type = 1; type <= 2; ++type) {
           n.hop[ch][std::size_t(type - 1)] = SU2Shell::ISO::hop_isospinor(shell, ch, p, type, ch, -1, J);
           for (std::size_t d = 0; d < 2; ++d) {
             Qn J1 = J;
             J1[ch] += d == 0 ? 1 : -1;
             n.f[ch][std::size_t(type - 1)][d] = SU2Shell::ISO::recalc_f_isospinor(shell, ch, p, type, ch, -1, J1, J);
           }
         }
       for (std::size_t k = 0; k < 4; ++k)
         n.doublet[k] = shell.recalc_tensor(k < 2 ? Qn{1, 0} : Qn{0, 1}, J, Qn{J[0] + doublet_shifts[k][0], J[1] + doublet_shifts[k][1]}, true);
       return n;
     });
   }
   [[nodiscard]] static Qn twoJ(const Invar &I) { return {I.get("II1") - 1, I.get("II2") - 1}; }
   [[nodiscard]] static Invar invar(const Qn &J) { return Invar(J[0] + 1, J[1] + 1); }
   // parity of the index of the sites added in this step (step.getnn() is the index of the last site before)
   [[nodiscard]] static std::size_t parity(const Step &step) { return std::size_t(step.getnn() + 1) % 2; }

 public:
   using Matrix = typename traits<SC>::Matrix;
   using t_matel = typename traits<SC>::t_matel;
   SymmetryDBLSU2(const Params &P) : Symmetry<SC>(P, {td::su2_z_square("<Q1^2>", "II1", 4), td::su2_z_square("<Q2^2>", "II2", 4)}, Invar(1, 1)) {
     initInvar({
        {"II1", additive}, // isospin 1
        {"II2", additive}, // isospin 2
     });
   }

  bool triangle_inequality(const Invar &I1, const Invar &I2, const Invar &I3) const override {
    return su2_triangle_inequality(I1.get("II1"), I2.get("II1"), I3.get("II1"))
       && su2_triangle_inequality(I1.get("II2"), I2.get("II2"), I3.get("II2"));
  }

  // Multiplicity of the I=(II1,II2) subspace = (2I1+1)(2I2+1) = II1 II2.
  size_t mult(const Invar &I) const override { return I.get("II1") * I.get("II2"); }

  // We always must have I1 >= 0 and I2 >= 0.
  bool Invar_allowed(const Invar &I) const override { return (I.get("II1") > 0) && (I.get("II2") > 0); }

  // The doublet operator transforms under either II1 or II2. The other
  // isospin contributes its full spectator multiplicity.
  double specdens_factor(const Invar &Ip, const Invar &I1) const override {
    return two_su2_doublet_factor(Ip, I1, "II1", "II2");
  }

  void load() override {
    if (P.channels != 2) throw std::invalid_argument("Symmetry DBLSU2 requires two channels.");
    for (std::size_t p = 0; p < 2; ++p) {
      shells[p].emplace(2, SU2Shell::ISO::spec_isospin_channels(2, p, false));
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

// Hopping between the previous sites and the added sites, through the two blocks of <||f||> of each channel. The
// on-site energies vanish (particle-hole symmetry).
template<typename SC>
void SymmetryDBLSU2<SC>::make_matrix(Matrix &h, const Step &step, const SubspaceDimensions &qq, const Invar &I, const InvarVec &In, const Opch<SC> &opch, const Coef<SC> &coef) const {
  if (coef.matrix_chain) return MatrixChain::add_quadratic(*this, P, *shells[parity(step)], twoJ(I), step, h, qq, In, opch, *coef.matrix_chain);
  const ShellTerms<SC> terms(*this, P, step, h, qq, In, opch, coef);
  const auto &c = coefficients(parity(step), twoJ(I));
  for (std::size_t ch = 0; ch < 2; ++ch)
    for (std::size_t type = 0; type < 2; ++type)
      for (const auto &[i, j, value] : c.hop[ch][type])
        if (terms.contributes(i, j)) terms.offdiag_block(type, i, j, ch, value);
}

}

#include "nrg-recalc-DBLSU2.hpp"
