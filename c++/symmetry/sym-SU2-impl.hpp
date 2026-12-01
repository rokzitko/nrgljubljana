#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdlib>
#include <optional>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "../apply-matrix-chain.hpp"
#include "table_terms.hpp"
#include "su2-tables.hpp"

namespace NRG {

using std::sqrt;

// SU(2) isospin only (particle-hole symmetric problems without spin symmetry). The operator f of each channel splits
// into two isospinors, F_{.,+1/2} = (f^dag_up, (-1)^n f_down) (type 1, block 0 of <||f||>) and F_{.,-1/2} =
// (f^dag_down, -(-1)^n f_up) (type 2, block 1). The coefficient tables are generated at run time for both parities of
// the site index (c++/su2_shell.hpp, SU2Shell::ISO); the Mathematica tables in coefnew/su2 are the reference for
// test/unit/symmetry/su2_shell.cpp.
template<typename SC>
class SymmetrySU2 : public Symmetry<SC> {
 private:
   using Symmetry<SC>::P;
   using Symmetry<SC>::In;
   using Symmetry<SC>::QN;

   std::array<std::optional<SU2Shell::Shell>, 2> shells; // [parity of the index of the added sites]

   // Coefficients for the parity p of the index of the added sites and the isospin twoI/2 of the new subspace
   // (Hamiltonian, <||f||>) or of the bra (recalculation of operators of the previous sites)
   struct Coefficients {
     std::vector<std::array<std::vector<AbelianShell::Entry<double>>, 2>> hop; // [site channel][type], i < j
     std::vector<std::array<std::array<std::vector<SU2Shell::Row>, 2>, 2>> f;  // [channel][type][I1 = Ip+1, Ip-1]
     std::array<std::vector<SU2Shell::Row>, 2> doublet;                        // [Ip = I1+1, I1-1]
   };
   SU2Shell::Cache<std::array<int, 2>, Coefficients> cache;

   const Coefficients &coefficients(const std::size_t p, const int twoI) const {
     return cache.get({int(p), twoI}, [&] {
       const auto &shell = *shells[p];
       Coefficients n;
       for (std::size_t ch = 0; ch < shell.channels(); ++ch) {
         n.hop.push_back({SU2Shell::ISO::hop_type(shell, ch, p, 1, twoI), SU2Shell::ISO::hop_type(shell, ch, p, 2, twoI)});
         std::array<std::array<std::vector<SU2Shell::Row>, 2>, 2> f;
         for (int type = 1; type <= 2; ++type)
           f[type - 1] = {SU2Shell::ISO::recalc_f_type(shell, ch, p, type, twoI + 1, twoI), SU2Shell::ISO::recalc_f_type(shell, ch, p, type, twoI - 1, twoI)};
         n.f.push_back(f);
       }
       n.doublet = {shell.recalc_tensor(1, twoI, twoI + 1, true), shell.recalc_tensor(1, twoI, twoI - 1, true)};
       return n;
     });
   }
   // parity of the index of the sites added in this step (step.getnn() is the index of the last site before)
   [[nodiscard]] static std::size_t parity(const Step &step) { return std::size_t(step.getnn() + 1) % 2; }

 public:
   using Matrix = typename traits<SC>::Matrix;
   using t_matel = typename traits<SC>::t_matel;
   SymmetrySU2(const Params &P) : Symmetry<SC>(P, {td::su2_z_square("<Q^2>", "II", 4)}, Invar(1)) {
       initInvar({
         {"II", additive} // isospin
       });
     }

  bool triangle_inequality(const Invar &I1, const Invar &I2, const Invar &I3) const override {
    return su2_triangle_inequality(I1.get("II"), I2.get("II"), I3.get("II"));
  }

  // Multiplicity of the I=(II) subspace = (2I+1) = II.
  size_t mult(const Invar &I) const override {
    return I.get("II"); // isospin multiplicity
  }

  // We always must have I >= 0.
  bool Invar_allowed(const Invar &I) const override { return I.get("II") > 0; }

  double specdens_factor(const Invar &Ip, const Invar &I1) const override {
    return su2_doublet_factor(Ip.get("II"), I1.get("II"));
  }

  void load() override {
    const auto K = std::size_t(P.channels);
    for (std::size_t p = 0; p < 2; ++p) {
      shells[p].emplace(K, SU2Shell::ISO::spec_isospin(K, p));
      if (shells[p]->size() != P.combs) throw std::invalid_argument(fmt::format("SU2 shell has {} states, expected combs={}.", shells[p]->size(), P.combs));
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

// Hopping between the previous sites and the added sites, through the two blocks of <||f||>. The on-site energies
// vanish (particle-hole symmetry).
template<typename SC>
void SymmetrySU2<SC>::make_matrix(Matrix &h, const Step &step, const SubspaceDimensions &qq, const Invar &I, const InvarVec &In, const Opch<SC> &opch, const Coef<SC> &coef) const {
  if (coef.matrix_chain) return MatrixChain::add_quadratic(*this, P, *shells[parity(step)], {I.get("II") - 1}, step, h, qq, In, opch, *coef.matrix_chain);
  const ShellTerms<SC> terms(*this, P, step, h, qq, In, opch, coef);
  const auto &c = coefficients(parity(step), I.get("II") - 1);
  for (std::size_t ch = 0; ch < c.hop.size(); ++ch)
    for (std::size_t type = 0; type < 2; ++type)
      for (const auto &[i, j, value] : c.hop[ch][type])
        if (terms.contributes(i, j)) terms.offdiag_block(type, i, j, ch, value);
}

}

#include "nrg-recalc-SU2.hpp"
