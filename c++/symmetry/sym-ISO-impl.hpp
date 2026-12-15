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

// SU(2) isospin x SU(2) spin symmetry (particle-hole symmetric problems on bipartite chains). The isospin of a site of
// index n is built from the Nambu spinor (c^dag_up, (-1)^n c_down), so the isospin operators of the added sites depend
// on the parity of their index; for ISO2 the sites of the second channel are shifted by one (an even number of
// impurity sites between two leads). The coefficient tables are generated at run time for both parities
// (c++/su2_shell.hpp, namespace SU2Shell::ISO, which also defines the components of the operator f, whose reduced
// matrix elements <||f||> stores); the Mathematica tables in coefnew/iso and coefnew/iso2 are the reference for
// test/unit/symmetry/su2_shell.cpp. ISO is available for any number of channels, ISO2 for one or two.
template<typename SC>
class SymmetryISOcommon : public Symmetry<SC> {
  protected:
   using Symmetry<SC>::P;
   using Symmetry<SC>::In;
   using Symmetry<SC>::QN;
   using Qn = SU2Shell::Qn;

   bool iso2;                                          // ISO2: channel 1 shifted by one site
   std::array<std::optional<SU2Shell::Shell>, 2> shells; // [parity of the index of the added sites (channel 0)]

   // Coefficients for the parity p of the index of the added sites and the (iso)spins J = (2I, 2S) of the new subspace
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
         n.hop.push_back(SU2Shell::ISO::hop(shell, ch, p, iso2, J));
         std::array<std::vector<SU2Shell::Row>, 4> f;
         for (std::size_t k = 0; k < 4; ++k) f[k] = SU2Shell::ISO::recalc_f(shell, ch, p, iso2, shifted(J, doublet_shifts[k]), J);
         n.f.push_back(std::move(f));
       }
       for (std::size_t k = 0; k < 4; ++k) n.doublet[k] = shell.recalc_tensor(Qn{1, 1}, J, shifted(J, doublet_shifts[k]), true);
       for (std::size_t k = 0; k < 3; ++k) n.triplet[k] = shell.recalc_tensor(Qn{0, 2}, J, shifted(J, triplet_shifts[k]), false);
       return n;
     });
   }

   [[nodiscard]] static Qn twoJ(const Invar &I) { return {I.get("II") - 1, I.get("SS") - 1}; }
   [[nodiscard]] static Invar invar(const Qn &J) { return Invar(J[0] + 1, J[1] + 1); }
   // parity of the index of the sites added in this step (step.getnn() is the index of the last site before)
   [[nodiscard]] static std::size_t parity(const Step &step) { return std::size_t(step.getnn() + 1) % 2; }

  public:
   using Matrix = typename traits<SC>::Matrix;
   using t_matel = typename traits<SC>::t_matel;
   SymmetryISOcommon(const Params &P, const bool iso2) : Symmetry<SC>(P, {td::su2_z_square("<Sz^2>", "SS"), td::su2_z_square("<Q^2>", "II", 4)}, Invar(1, 1), Invar(2, 2)), iso2(iso2) {
    initInvar({
       {"II", additive}, // isospin
       {"SS", additive}  // spin
    });
  }

  // Multiplicity of the I=(II,SS) subspace = (2I+1)(2S+1) = II SS.
  size_t mult(const Invar &I) const override {
    int mi = I.get("II"); // isospin multiplicity
    int ms = I.get("SS"); // spin multiplicity
    return mi * ms;
  }

  bool triangle_inequality(const Invar &I1, const Invar &I2, const Invar &I3) const override {
    return su2_triangle_inequality(I1.get("SS"), I2.get("SS"), I3.get("SS")) && su2_triangle_inequality(I1.get("II"), I2.get("II"), I3.get("II"));
  }

  // We always must have S >= 0 and I >= 0.
  bool Invar_allowed(const Invar &I) const override {
    const bool isospin_ok = I.get("II") > 0;
    const bool spin_ok    = I.get("SS") > 0;
    return isospin_ok && spin_ok;
  }

  double dynamicsusceptibility_factor(const Invar &Ip, const Invar &I1) const override {
    check_diff(Ip, I1, "II", 0);
    return Ip.get("II") * su2_triplet_factor(Ip.get("SS"), I1.get("SS"));
  }

  double specdens_factor(const Invar &Ip, const Invar &I1) const override {
    return su2_doublet_factor(Ip.get("SS"), I1.get("SS")) * su2_doublet_factor(Ip.get("II"), I1.get("II"));
  }

  void load() override {
    const auto K = std::size_t(P.channels);
    if (iso2 && K > 2) throw std::invalid_argument("Symmetry ISO2 supports one or two channels.");
    for (std::size_t p = 0; p < 2; ++p) {
      shells[p].emplace(K, SU2Shell::ISO::spec(K, p, iso2));
      if (shells[p]->size() != P.combs) throw std::invalid_argument(fmt::format("ISO shell has {} states, expected combs={}.", shells[p]->size(), P.combs));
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
class SymmetryISO : public SymmetryISOcommon<SC> {
  public:
   SymmetryISO(const Params &P) : SymmetryISOcommon<SC>(P, false) {}
};

template<typename SC>
class SymmetryISO2 : public SymmetryISOcommon<SC> {
  public:
   SymmetryISO2(const Params &P) : SymmetryISOcommon<SC>(P, true) {}
};

// Hopping between the previous sites and the added sites. The on-site energies vanish (particle-hole symmetry).
template<typename SC>
void SymmetryISOcommon<SC>::make_matrix(Matrix &h, const Step &step, const SubspaceDimensions &qq, const Invar &I, const InvarVec &In, const Opch<SC> &opch, const Coef<SC> &coef) const {
  if (coef.matrix_chain) return MatrixChain::add_quadratic(*this, P, *shells[parity(step)], twoJ(I), step, h, qq, In, opch, *coef.matrix_chain);
  const ShellTerms<SC> terms(*this, P, step, h, qq, In, opch, coef);
  const auto &c = coefficients(parity(step), twoJ(I));
  for (std::size_t ch = 0; ch < c.hop.size(); ++ch)
    for (const auto &[i, j, value] : c.hop[ch])
      if (terms.contributes(i, j)) terms.offdiag(i, j, ch, value);
}

}

#include "nrg-recalc-ISO.hpp"
