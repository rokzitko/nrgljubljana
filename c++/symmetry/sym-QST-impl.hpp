#include <array>
#include <cmath>
#include <complex>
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

// U(1) charge, SU(2) spin, and the orbital SU(2) of three channels that form an orbital triplet (T = 1 per electron,
// channels 0, 1, 2 with T_z = +1, 0, -1). The coefficient tables are generated at run time (c++/su2_shell.hpp,
// SU2Shell::Orbital); the Mathematica tables in coefnew/qst are the reference for test/unit/symmetry/su2_shell.cpp. The
// three Wilson chains are equal (orbital symmetry): the Hamiltonian uses the coefficients of channel 0, and <||f||> of
// the orbital-triplet operator f is stored in block 0 of channel 0. The label T is the orbital momentum (not 2T+1).
template<typename SC>
class SymmetryQST : public Symmetry<SC> {
 private:
   using Symmetry<SC>::P;
   using Symmetry<SC>::In;
   using Symmetry<SC>::QN;
   using Qn = SU2Shell::Qn;

   std::optional<SU2Shell::Shell> shell;

   // Coefficients for J = (2S, 2T) of the new subspace (Hamiltonian, <||f||>) or of the bra (recalculation of operators
   // of the previous sites)
   struct Coefficients {
     std::vector<AbelianShell::Entry<double>> hop;
     std::array<std::array<std::vector<SU2Shell::Row>, 3>, 2> f;       // [I1 = SSp+1, SSp-1][T1 = Tp+1, Tp, Tp-1]
     std::array<std::array<std::vector<SU2Shell::Row>, 3>, 2> doublet; // [Ip = SS1+1, SS1-1][Tp = T1-1, T1, T1+1]
     std::array<std::vector<SU2Shell::Row>, 3> triplet;                // [Ip = SS1, SS1+2, SS1-2]
     std::array<std::vector<SU2Shell::Row>, 3> orb_triplet;            // [Ip = T1, T1+1, T1-1]
   };
   SU2Shell::Cache<std::array<int, 2>, Coefficients> cache;
   static constexpr std::array<int, 3> f_dt{1, 0, -1};
   static constexpr std::array<int, 3> doublet_dt{-1, 0, 1};
   static constexpr std::array<int, 3> orb_dt{0, 1, -1};

   const Coefficients &coefficients(const Qn &J) const {
     return cache.get({J[0], J[1]}, [&] {
       Coefficients n;
       n.hop = shell->coupling(SU2Shell::Orbital::hop_terms(*shell), Qn{1, 2}, J);
       const auto comps = SU2Shell::Orbital::creation(*shell);
       for (std::size_t s = 0; s < 2; ++s)
         for (std::size_t k = 0; k < 3; ++k) {
           n.f[s][k] = shell->recalc_site(comps, Qn{1, 2}, Qn{J[0] + (s == 0 ? 1 : -1), J[1] + 2 * f_dt[k]}, J);
           n.doublet[s][k] = shell->recalc_tensor(Qn{1, 2}, J, Qn{J[0] + (s == 0 ? 1 : -1), J[1] + 2 * doublet_dt[k]}, true);
         }
       n.triplet = {shell->recalc_tensor(Qn{2, 0}, J, J, false), shell->recalc_tensor(Qn{2, 0}, J, Qn{J[0] + 2, J[1]}, false),
                    shell->recalc_tensor(Qn{2, 0}, J, Qn{J[0] - 2, J[1]}, false)};
       for (std::size_t k = 0; k < 3; ++k) n.orb_triplet[k] = shell->recalc_tensor(Qn{0, 2}, J, Qn{J[0], J[1] + 2 * orb_dt[k]}, false);
       return n;
     });
   }
   [[nodiscard]] static Qn twoJ(const Invar &I) { return {I.get("SS") - 1, 2 * I.get("T")}; }

 public:
   using Matrix = typename traits<SC>::Matrix;
   using t_matel = typename traits<SC>::t_matel;
   SymmetryQST(const Params &P) : Symmetry<SC>(P, {td::su2_z_square("<Sz^2>", "SS"), TDTrace{"<Tz^2>", [](const Invar &I) { const auto t = I.get("T"); return t * (t + 1) / 3.; }}, td::mean("<Q>", "Q"), td::square("<Q^2>", "Q")}, Invar(0,1,0), Invar(1,2,1)) {
     initInvar({
        {"Q", additive},  // charge
        {"SS", additive}, // spin
        {"T", additive}   // angular momentum
     });
   }

  // Multiplicity of the (Q,SS,T) subspace is (2S+1 = SS) times (2T+1).
  size_t mult(const Invar &I) const override { return I.get("SS") * (2 * I.get("T") + 1); }

  bool triangle_inequality(const Invar &I1, const Invar &I2, const Invar &I3) const override {
    return u1_equality(I1.get("Q"), I2.get("Q"), I3.get("Q")) && su2_triangle_inequality(I1.get("SS"), I2.get("SS"), I3.get("SS"))
       && su2_triangle_inequality(2 * I1.get("T") + 1, 2 * I2.get("T") + 1, 2 * I3.get("T") + 1);
  }

  bool Invar_allowed(const Invar &I) const override {
    const bool spin_ok   = I.get("SS") > 0;
    const bool angmom_ok = I.get("T") >= 0;
    return spin_ok && angmom_ok;
  }

  void load() override {
    if (P.substeps || P.channels != 3) throw std::invalid_argument("Symmetry QST requires three channels (without substeps).");
    shell.emplace(3, SU2Shell::Orbital::spec(true));
    my_assert(shell->size() == P.combs);
    for (std::size_t i = 1; i <= shell->size(); ++i) {
      In[i] = shell->in(i);
      QN[i] = shell->qn(i);
    }
  }

  // QS spin trace times the multiplicity of the spectator orbital multiplet.
  double dynamicsusceptibility_factor(const Invar &Ip, const Invar &I1) const override {
    check_diff(Ip, I1, "Q", 0);
    check_diff(Ip, I1, "T", 0);
    return (2 * Ip.get("T") + 1) * su2_triplet_factor(Ip.get("SS"), I1.get("SS"));
  }

  double dynamic_orb_susceptibility_factor(const Invar &Ip, const Invar &I1) const override {
    check_diff(Ip, I1, "Q", 0);
    check_diff(Ip, I1, "SS", 0);
    return Ip.get("SS") * su2_triplet_factor(2 * Ip.get("T") + 1, 2 * I1.get("T") + 1);
  }

  // Creation operator is a spin-doublet, angular-momentum-triplet: (2 S1+1)/2 * (2 T1+1)/3, see su2_doublet_factor().
  double specdens_factor(const Invar &Ip, const Invar &I1) const override {
    check_diff(Ip, I1, "Q", 1);
    return su2_doublet_factor(Ip.get("SS"), I1.get("SS")) * orbital_triplet_factor(2 * Ip.get("T") + 1, 2 * I1.get("T") + 1);
  }

  DECL;
  HAS_DOUBLET;
  HAS_TRIPLET;
  HAS_ORB_TRIPLET;

  bool recalc_f_coupled(const Invar &I1, const Invar &I2, const Invar &If) const override {
    return triangle_inequality(I1, I2, If);
  }
};

// Hopping between the previous sites and the added sites (block 0 of channel 0), and on-site energies, with the
// coefficients of channel 0.
template<typename SC>
void SymmetryQST<SC>::make_matrix(Matrix &h, const Step &step, const SubspaceDimensions &qq, const Invar &I, const InvarVec &In, const Opch<SC> &opch, const Coef<SC> &coef) const {
  if (coef.matrix_chain) return MatrixChain::add_quadratic(*this, P, *shell, twoJ(I), step, h, qq, In, opch, *coef.matrix_chain);
  const ShellTerms<SC> terms(*this, P, step, h, qq, In, opch, coef);
  const auto &c = coefficients(twoJ(I));
  for (const auto &[i, j, value] : c.hop)
    if (terms.contributes(i, j)) terms.offdiag(i, j, value);
  for (std::size_t i = 1; i <= shell->size(); ++i) terms.diag(i, shell->electrons(i));
}

}

#include "nrg-recalc-QST.hpp"
