#include <array>
#include <cmath>
#include <cstddef>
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

// SU(2) isospin x U(1) spin projection (particle-hole symmetric problems on bipartite chains in a magnetic field). As
// for ISO (sym-ISO-impl.hpp), the isospin operators of the added sites depend on the parity of their index, and the
// coefficient tables are generated at run time for both parities (c++/su2_shell.hpp, SU2Shell::ISO::spec_sz) for any
// number of channels; the Mathematica tables in coefnew/isosz are the reference for test/unit/symmetry/su2_shell.cpp.
// SSZ is 2S_z+1; it enters the U(1) factor of SU2Shell only through differences.
template<typename SC>
class SymmetryISOSZ : public SymField<SC> {
  private:
   using Symmetry<SC>::P;
   using Symmetry<SC>::In;
   using Symmetry<SC>::QN;
   using Qn = SU2Shell::Qn;

   std::array<std::optional<SU2Shell::Shell>, 2> shells; // [parity of the index of the added sites]

   // Coefficients for the parity p of the index of the added sites and J = (2I, SSZ) of the new subspace
   // (Hamiltonian, recalculation of <||f||>) or of the bra (recalculation of operators of the previous sites)
   struct Coefficients {
     std::vector<std::vector<AbelianShell::Entry<double>>> hop; // [site channel], i < j
     std::vector<std::array<std::vector<SU2Shell::Row>, 4>> f;  // [channel][I1 = Ip + (+1,+1), (+1,-1), (-1,+1), (-1,-1)]
     std::array<std::vector<SU2Shell::Row>, 4> doublet;         // [Ip = I1 + (+1,+1), (+1,-1), (-1,+1), (-1,-1)]
     std::array<std::vector<SU2Shell::Row>, 3> triplet;         // [Ip = I1 + (0,0), (0,+2), (0,-2)]
   };
   SU2Shell::Cache<std::array<int, 3>, Coefficients> cache;
   static constexpr std::array<Qn, 4> doublet_shifts{Qn{1, 1}, Qn{1, -1}, Qn{-1, 1}, Qn{-1, -1}};
   static constexpr std::array<Qn, 3> triplet_shifts{Qn{0, 0}, Qn{0, 2}, Qn{0, -2}};
   [[nodiscard]] static Qn shifted(const Qn &J, const Qn &d) { return {J[0] + d[0], J[1] + d[1]}; }

   const Coefficients &coefficients(const std::size_t p, const Qn &J) const {
     return cache.get({int(p), J[0], J[1]}, [&] {
       const auto &shell = *shells[p];
       Coefficients n;
       for (std::size_t ch = 0; ch < shell.channels(); ++ch) {
         n.hop.push_back(SU2Shell::ISO::hop(shell, ch, p, false, J));
         std::array<std::vector<SU2Shell::Row>, 4> f;
         for (std::size_t k = 0; k < 4; ++k) f[k] = SU2Shell::ISO::recalc_f(shell, ch, p, false, shifted(J, doublet_shifts[k]), J);
         n.f.push_back(std::move(f));
       }
       for (std::size_t k = 0; k < 4; ++k) n.doublet[k] = shell.recalc_tensor(Qn{1, 1}, J, shifted(J, doublet_shifts[k]), true);
       for (std::size_t k = 0; k < 3; ++k) n.triplet[k] = shell.recalc_tensor(Qn{0, 2}, J, shifted(J, triplet_shifts[k]), false);
       return n;
     });
   }

   [[nodiscard]] static Qn twoJ(const Invar &I) { return {I.get("II") - 1, I.get("SSZ")}; }
   [[nodiscard]] static Invar invar(const Qn &J) { return Invar(J[0] + 1, J[1]); }
   // parity of the index of the sites added in this step (step.getnn() is the index of the last site before)
   [[nodiscard]] static std::size_t parity(const Step &step) { return std::size_t(step.getnn() + 1) % 2; }

  public:
   using Matrix = typename traits<SC>::Matrix;
   using t_matel = typename traits<SC>::t_matel;
   SymmetryISOSZ(const Params &P) : SymField<SC>(P, {td::sz_square("<Sz^2>"), td::sz("<Sz>"), td::su2_z_square("<Q^2>", "II", 4)}, Invar(1,0)) {
     initInvar({
        {"II", additive}, // isospin
        {"SSZ", additive} // spin projection
     });
   }
  // Multiplicity of the I=(II,SSZ) subspace = (2I+1) = II.
  size_t mult(const Invar &I) const override {
    return I.get("II"); // isospin multiplicity
  }
  bool triangle_inequality(const Invar &I1, const Invar &I2, const Invar &I3) const override {
    return u1_equality(I1.get("SSZ"), I2.get("SSZ"), I3.get("SSZ")) && su2_triangle_inequality(I1.get("II"), I2.get("II"), I3.get("II"));
  }
  // We always must have I >= 0.
  bool Invar_allowed(const Invar &I) const override { return I.get("II") > 0; }
  void load() override {
    const auto K = std::size_t(P.channels);
    for (std::size_t p = 0; p < 2; ++p) {
      shells[p].emplace(K, SU2Shell::ISO::spec_sz(K, p));
      if (shells[p]->size() != P.combs) throw std::invalid_argument(fmt::format("ISOSZ shell has {} states, expected combs={}.", shells[p]->size(), P.combs));
    }
    for (std::size_t i = 1; i <= shells[0]->size(); ++i) {
      my_assert(shells[0]->in(i) == shells[1]->in(i) && shells[0]->qn(i) == shells[1]->qn(i));
      In[i] = shells[0]->in(i);
      QN[i] = shells[0]->qn(i);
    }
  }
  double dynamicsusceptibility_factor(const Invar &Ip, const Invar &I1) const override {
    check_diff(Ip, I1, "II", 0);
    return Ip.get("II");
  }
  double specdens_factor(const Invar &Ip, const Invar &I1) const override {
    check_abs_diff(Ip, I1, "SSZ", 1);
    return su2_doublet_factor(Ip.get("II"), I1.get("II"));
  }
  DECL;
  HAS_DOUBLET;
  HAS_TRIPLET;
  HAS_GLOBAL;
};

// Hopping between the previous sites and the added sites. The on-site energies vanish (particle-hole symmetry).
template<typename SC>
void SymmetryISOSZ<SC>::make_matrix(Matrix &h, const Step &step, const SubspaceDimensions &qq, const Invar &I, const InvarVec &In, const Opch<SC> &opch, const Coef<SC> &coef) const {
  if (coef.matrix_chain) return MatrixChain::add_quadratic(*this, P, *shells[parity(step)], twoJ(I), step, h, qq, In, opch, *coef.matrix_chain);
  const ShellTerms<SC> terms(*this, P, step, h, qq, In, opch, coef);
  const auto &c = coefficients(parity(step), twoJ(I));
  for (std::size_t ch = 0; ch < c.hop.size(); ++ch)
    for (const auto &[i, j, value] : c.hop[ch])
      if (terms.contributes(i, j)) terms.offdiag(i, j, ch, value);
}

}

#include "nrg-recalc-ISOSZ.hpp"
