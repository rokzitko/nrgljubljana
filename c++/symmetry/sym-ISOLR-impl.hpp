#include <array>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <optional>
#include <stdexcept>
#include <vector>

#include "table_terms.hpp"
#include "su2-tables.hpp"

namespace NRG {

using std::sqrt;

template<typename SC>
class SymmetryISOLRcommon : public SymLR<SC> {
 protected:
   using Symmetry<SC>::P;
   using Symmetry<SC>::In;
   using Symmetry<SC>::QN;
 public:
   SymmetryISOLRcommon(const Params &P) : SymLR<SC>(P, {td::su2_z_square("<Sz^2>", "SS"), td::su2_z_square("<Q^2>", "II", 4)}, Invar(1,1,1)) {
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
  bool triangle_inequality(const Invar &I1, const Invar &I2, const Invar &I3) const override {
    return su2_triangle_inequality(I1.get("II"), I2.get("II"), I3.get("II")) && su2_triangle_inequality(I1.get("SS"), I2.get("SS"), I3.get("SS"))
       && z2_equality(I1.get("P"), I2.get("P"), I3.get("P"));
  }
  double specdens_factor(const Invar &Ip, const Invar &I1) const override {
    return su2_doublet_factor(Ip.get("SS"), I1.get("SS")) * su2_doublet_factor(Ip.get("II"), I1.get("II"));
  }
};

// ISOLR: the coefficient tables are generated at run time for both parities of the site index (c++/su2_shell.hpp, as for
// ISO, with the mirror parity); the Mathematica tables in coefnew/isolr are the reference for
// test/unit/symmetry/su2_shell.cpp. (Their doublet tables lacked the fermionic sign (-1)^n of the added sites.)
template<typename SC>
class SymmetryISOLR : public SymmetryISOLRcommon<SC> {
 private:
   using SymmetryISOLRcommon<SC>::P;
   using SymmetryISOLRcommon<SC>::In;
   using SymmetryISOLRcommon<SC>::QN;
   using Qn = SU2Shell::Qn;

   std::array<std::optional<SU2Shell::Shell>, 2> shells; // [parity of the index of the added sites]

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

   const Coefficients &coefficients(const std::size_t p, const Qn &J) const {
     return cache.get({int(p), J[0], J[1], J[2]}, [&] {
       const auto &shell = *shells[p];
       Coefficients n;
       for (std::size_t ch = 0; ch < 2; ++ch) {
         n.hop.push_back(SU2Shell::ISO::hop(shell, ch, p, false, J));
         std::array<std::vector<SU2Shell::Row>, 8> f;
         for (std::size_t k = 0; k < 8; ++k) f[k] = SU2Shell::ISO::recalc_f(shell, ch, p, false, shifted(J, doublet_shifts[k % 4], k < 4 ? 1 : -1), J);
         n.f.push_back(std::move(f));
       }
       for (std::size_t k = 0; k < 4; ++k) n.doublet[k] = shell.recalc_tensor(Qn{1, 1, 1}, J, shifted(J, doublet_shifts[k], 1), true);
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
   SymmetryISOLR(const Params &P) : SymmetryISOLRcommon<SC>(P) {}

  void load() override {
    if (P.channels != 2) throw std::invalid_argument("Symmetry ISOLR requires two channels.");
    for (std::size_t p = 0; p < 2; ++p) {
      auto spec = SU2Shell::ISO::spec(2, p, false);
      spec.mirror = true;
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
class SymmetryISO2LR : public SymmetryISOLRcommon<SC> {
 private:
   using SymmetryISOLRcommon<SC>::P;
   using SymmetryISOLRcommon<SC>::In;
   using SymmetryISOLRcommon<SC>::QN;

 public:
   using Matrix = typename traits<SC>::Matrix;
   using t_matel = typename traits<SC>::t_matel;
   SymmetryISO2LR(const Params &P) : SymmetryISOLRcommon<SC>(P) {}

  void load() override {
    my_assert(P.channels == 2);
#include "iso2lr/iso2lr-2ch-In2.dat"
#include "iso2lr/iso2lr-2ch-QN.dat"
  }

  DECL;
  HAS_DOUBLET;
  HAS_TRIPLET;
};


// Hopping between the previous sites and the added sites. The on-site energies vanish (particle-hole symmetry).
template<typename SC>
void SymmetryISOLR<SC>::make_matrix(Matrix &h, const Step &step, const SubspaceDimensions &qq, const Invar &I, const InvarVec &In, const Opch<SC> &opch, const Coef<SC> &coef) const {
  const ShellTerms<SC> terms(*this, P, step, h, qq, In, opch, coef);
  const auto &c = coefficients(parity(step), twoJ(I));
  for (std::size_t ch = 0; ch < 2; ++ch)
    for (const auto &[i, j, value] : c.hop[ch])
      if (terms.contributes(i, j)) terms.offdiag(i, j, ch, value);
}

template<typename SC>
void SymmetryISO2LR<SC>::make_matrix(Matrix &h, const Step &step, const SubspaceDimensions &qq, const Invar &I, const InvarVec &In, const Opch<SC> &opch, const Coef<SC> &coef) const {
  const ShellTerms<SC> terms(*this, P, step, h, qq, In, opch, coef);
  int ss = I.get("SS");
  int ii = I.get("II");
#include "iso2lr/iso2lr-2ch-offdiag.dat"
}

}

#include "nrg-recalc-ISOLR.hpp"
#include "nrg-recalc-ISO2LR.hpp"
