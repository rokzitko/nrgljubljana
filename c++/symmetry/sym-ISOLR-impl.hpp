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

// ISOLR, ISO2LR: SU(2) isospin x SU(2) spin x Z2 mirror parity (two channels). The coefficient tables are generated at
// run time for both parities of the site index (c++/su2_shell.hpp, as for ISO and ISO2, with the mirror parity); the
// Mathematica tables in coefnew/isolr are the reference for test/unit/symmetry/su2_shell.cpp. (Their doublet tables
// lacked the fermionic sign (-1)^n of the added sites.)
//
// ISO2LR: the sites of channel 1 are shifted by one (ISO2), so that the mirror operator anticommutes with the isospin
// ladder operators. The parity P of a multiplet is that of its highest weight (I_z = I, as in nrginit); the states with
// I_z = I - k have the parity P (-1)^k. The parities then compose with the sign (-1)^(I2 + I3 - I1) (see
// triangle_inequality): a state of the new shell has P = P' p (-1)^(I' + i - I), and an operator of parity P_O
// (that of its highest component) and isospin k has matrix elements <I1||O||I2> with P1 = P_O P2 (-1)^(k + I2 - I1).
template<typename SC>
class SymmetryISOLRcommon : public SymLR<SC> {
 private:
   using Symmetry<SC>::P;
   using Symmetry<SC>::In;
   using Symmetry<SC>::QN;
   using Qn = SU2Shell::Qn;

   bool iso2;                                            // ISO2LR: channel 1 shifted by one site
   std::array<std::optional<SU2Shell::Shell>, 2> shells; // [parity of the index of the added sites (channel 0)]

   // Coefficients for the parity p of the index of the added sites and J = (2I, 2S, P) of the new subspace
   // (Hamiltonian, <||f||>) or of the bra (recalculation of operators of the previous sites)
   struct Coefficients {
     std::vector<std::vector<AbelianShell::Entry<double>>> hop; // [site channel], i < j
     std::vector<std::array<std::vector<SU2Shell::Row>, 8>> f;  // [channel][I1 = Ip + shift, same parity; then opposite parity]
     std::array<std::vector<SU2Shell::Row>, 4> doublet;         // [Ip = I1 + shift], even operators
     std::array<std::vector<SU2Shell::Row>, 3> triplet;         // [Ip = I1 + (0,0), (0,+2), (0,-2)], even operators
   };
   SU2Shell::Cache<std::array<int, 4>, Coefficients> cache;
   static constexpr std::array<Qn, 4> doublet_shifts{Qn{1, 1}, Qn{1, -1}, Qn{-1, 1}, Qn{-1, -1}};
   static constexpr std::array<Qn, 3> triplet_shifts{Qn{0, 0}, Qn{0, 2}, Qn{0, -2}};
   [[nodiscard]] static Qn shifted(const Qn &J, const Qn &d, const int parity) { return {J[0] + d[0], J[1] + d[1], J[2] * parity}; }
   // P_p / P_1 of <I1||O||Ip> for an even doublet operator O: ISO2LR: -1 for I_p = I_1 + 1/2
   [[nodiscard]] int doublet_parity(const std::size_t k) const { return iso2 && doublet_shifts[k][0] > 0 ? -1 : 1; }

   const Coefficients &coefficients(const std::size_t p, const Qn &J) const {
     return cache.get({int(p), J[0], J[1], J[2]}, [&] {
       const auto &shell = *shells[p];
       Coefficients n;
       for (std::size_t ch = 0; ch < 2; ++ch) {
         n.hop.push_back(SU2Shell::ISO::hop(shell, ch, p, iso2, J));
         std::array<std::vector<SU2Shell::Row>, 8> f;
         for (std::size_t k = 0; k < 8; ++k) f[k] = SU2Shell::ISO::recalc_f(shell, ch, p, iso2, shifted(J, doublet_shifts[k % 4], k < 4 ? 1 : -1), J);
         n.f.push_back(std::move(f));
       }
       for (std::size_t k = 0; k < 4; ++k) n.doublet[k] = shell.recalc_tensor(Qn{1, 1, 1}, J, shifted(J, doublet_shifts[k], doublet_parity(k)), true);
       for (std::size_t k = 0; k < 3; ++k) n.triplet[k] = shell.recalc_tensor(Qn{0, 2, 1}, J, shifted(J, triplet_shifts[k], 1), false);
       return n;
     });
   }
   [[nodiscard]] static Qn twoJ(const Invar &I) { return {I.get("II") - 1, I.get("SS") - 1, I.get("P")}; }
   [[nodiscard]] static Invar invar(const Qn &J) { return Invar(J[0] + 1, J[1] + 1, J[2]); }
   // parity of the index of the sites added in this step (step.getnn() is the index of the last site before)
   [[nodiscard]] static std::size_t parity(const Step &step) { return std::size_t(step.getnn() + 1) % 2; }

 public:
   using Matrix = typename traits<SC>::Matrix;
   using t_matel = typename traits<SC>::t_matel;
   SymmetryISOLRcommon(const Params &P, const bool iso2) : SymLR<SC>(P, {td::su2_z_square("<Sz^2>", "SS"), td::su2_z_square("<Q^2>", "II", 4)}, Invar(1,1,1)), iso2(iso2) {
     initInvar({
        {"II", additive},     // isospin
        {"SS", additive},     // spin
        {"P", multiplicative} // parity
     });
   }
  // Multiplicity of the I=(II,SS,P) subspace = (2I+1)(2S+1) = II SS.
  size_t mult(const Invar &I) const override {
    int mi = I.get("II"); // isospin multiplicity
    int ms = I.get("SS"); // spin multiplicity
    return mi * ms;
  }
  // We always must have S >= 0 and I >= 0.
  bool Invar_allowed(const Invar &I) const override {
    const bool isospin_ok = I.get("II") > 0;
    const bool spin_ok    = I.get("SS") > 0;
    return isospin_ok && spin_ok;
  }
  // P1 = P2 P3, for ISO2LR times (-1)^(I2 + I3 - I1)
  bool triangle_inequality(const Invar &I1, const Invar &I2, const Invar &I3) const override {
    if (!su2_triangle_inequality(I1.get("II"), I2.get("II"), I3.get("II")) || !su2_triangle_inequality(I1.get("SS"), I2.get("SS"), I3.get("SS")))
      return false;
    const int sign = iso2 && ((I2.get("II") + I3.get("II") - I1.get("II") - 1) / 2) % 2 != 0 ? -1 : 1;
    return I1.get("P") == sign * I2.get("P") * I3.get("P");
  }
  double dynamicsusceptibility_factor(const Invar &Ip, const Invar &I1) const override {
    check_diff(Ip, I1, "II", 0);
    return Ip.get("II") * su2_triplet_factor(Ip.get("SS"), I1.get("SS"));
  }
  double specdens_factor(const Invar &Ip, const Invar &I1) const override {
    return su2_doublet_factor(Ip.get("SS"), I1.get("SS")) * su2_doublet_factor(Ip.get("II"), I1.get("II"));
  }

  void load() override {
    if (P.channels != 2) throw std::invalid_argument(iso2 ? "Symmetry ISO2LR requires two channels." : "Symmetry ISOLR requires two channels.");
    for (std::size_t p = 0; p < 2; ++p) {
      auto spec = SU2Shell::ISO::spec(2, p, iso2);
      spec.mirror = true;
      if (iso2) spec.mirror_ladder = 0; // isospin
      shells[p].emplace(2, spec);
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
  HAS_TRIPLET;
};

template<typename SC>
class SymmetryISOLR : public SymmetryISOLRcommon<SC> {
  public:
   SymmetryISOLR(const Params &P) : SymmetryISOLRcommon<SC>(P, false) {}
};

template<typename SC>
class SymmetryISO2LR : public SymmetryISOLRcommon<SC> {
  public:
   SymmetryISO2LR(const Params &P) : SymmetryISOLRcommon<SC>(P, true) {}
};

// Hopping between the previous sites and the added sites. The on-site energies vanish (particle-hole symmetry).
template<typename SC>
void SymmetryISOLRcommon<SC>::make_matrix(Matrix &h, const Step &step, const SubspaceDimensions &qq, const Invar &I, const InvarVec &In, const Opch<SC> &opch, const Coef<SC> &coef) const {
  if (coef.matrix_chain) return MatrixChain::add_quadratic(*this, P, *shells[parity(step)], twoJ(I), step, h, qq, In, opch, *coef.matrix_chain);
  const ShellTerms<SC> terms(*this, P, step, h, qq, In, opch, coef);
  const auto &c = coefficients(parity(step), twoJ(I));
  for (std::size_t ch = 0; ch < 2; ++ch)
    for (const auto &[i, j, value] : c.hop[ch])
      if (terms.contributes(i, j)) terms.offdiag(i, j, ch, value);
}

}

#include "nrg-recalc-ISOLR.hpp"
