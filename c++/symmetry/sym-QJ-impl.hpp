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

// U(1) charge and SU(2) total angular momentum J = L + S of three channels with orbital projections m_l = +1, 0, -1
// (p orbitals, channels 0, 1, 2). The coefficient tables are generated at run time (c++/su2_shell.hpp, SU2Shell::QJ);
// the Mathematica tables in coefnew/qj are the reference for test/unit/symmetry/su2_shell.cpp. The three Wilson chains
// are equal: the Hamiltonian uses the coefficients of channel 0. <||f||> holds the doublet (j = 1/2) and quadruplet
// (j = 3/2) tensors of the creation operators in blocks 0 and 1.
template<typename SC>
class SymmetryQJ : public Symmetry<SC> {
 private:
   using Symmetry<SC>::P;
   using Symmetry<SC>::In;
   using Symmetry<SC>::QN;
   using Qn = SU2Shell::Qn;

   std::optional<SU2Shell::Shell> shell;
   std::array<std::vector<SU2Shell::Component>, 2> creation;   // [j = 1/2, 3/2] components T^j_m
   std::array<std::vector<::Eigen::MatrixXd>, 2> annihilation; // [j][m] (T^j_m)^dag, m = j, ..., -j
   static constexpr std::array<int, 2> twoj{1, 3};

   // Coefficients for the spin 2J of the new subspace (Hamiltonian, <||f||>) or of the bra (recalculation of operators
   // of the previous sites)
   struct Coefficients {
     std::array<std::vector<AbelianShell::Entry<double>>, 2> hop; // [j]
     std::array<std::array<std::vector<SU2Shell::Row>, 4>, 2> f; // [j][J1 = Jp + 3, +1, -1, -3 (doubled)]
     std::array<std::vector<SU2Shell::Row>, 2> doublet;          // [Ip = JJ1+1, JJ1-1]
     std::array<std::vector<SU2Shell::Row>, 4> quadruplet;       // [Ip = JJ1+3, +1, -1, -3]
   };
   SU2Shell::Cache<int, Coefficients> cache;
   static constexpr std::array<int, 4> shifts{3, 1, -1, -3};

   const Coefficients &coefficients(const int twoJ) const {
     return cache.get(twoJ, [&] {
       Coefficients n;
       for (std::size_t k = 0; k < 2; ++k) {
         // H = sum_{j,m} T^j_m(N) (T^j_m)^dag(N+1), the old operator in Wigner-Eckart form
         std::vector<SU2Shell::Term> terms;
         for (std::size_t m = 0; m < annihilation[k].size(); ++m) terms.push_back({creation[k][m].mu, 1.0, &annihilation[k][m]});
         n.hop[k] = shell->coupling(terms, Qn{twoj[k]}, Qn{twoJ});
         for (std::size_t d = 0; d < 4; ++d) n.f[k][d] = shell->recalc_site(creation[k], Qn{twoj[k]}, Qn{twoJ + shifts[d]}, Qn{twoJ});
       }
       n.doublet = {shell->recalc_tensor(1, twoJ, twoJ + 1, true), shell->recalc_tensor(1, twoJ, twoJ - 1, true)};
       for (std::size_t d = 0; d < 4; ++d) n.quadruplet[d] = shell->recalc_tensor(3, twoJ, twoJ + shifts[d], true);
       return n;
     });
   }

 public:
   using Matrix = typename traits<SC>::Matrix;
   using t_matel = typename traits<SC>::t_matel;
   SymmetryQJ(const Params &P) : Symmetry<SC>(P, {td::su2_z_square("<Jz^2>", "JJ"), td::mean("<Q>", "Q"), td::square("<Q^2>", "Q")}, Invar(0,1), Invar(1,4)) {
     initInvar({
        {"Q", additive}, // charge
        {"JJ", additive} // total angular momentum
     });
   }

  // Multiplicity of the (Q,JJ) subspace is 2J+1 = JJ.
  size_t mult(const Invar &I) const override { return I.get("JJ"); }

  bool triangle_inequality(const Invar &I1, const Invar &I2, const Invar &I3) const override {
    return u1_equality(I1.get("Q"), I2.get("Q"), I3.get("Q")) && su2_triangle_inequality(I1.get("JJ"), I2.get("JJ"), I3.get("JJ"));
  }

  bool Invar_allowed(const Invar &I) const override {
    const bool spin_ok = I.get("JJ") > 0;
    return spin_ok;
  }

  void load() override {
    if (P.substeps || P.channels != 3) throw std::invalid_argument("Symmetry QJ requires three channels (p orbitals, without substeps).");
    shell.emplace(3, SU2Shell::QJ::spec());
    my_assert(shell->size() == P.combs);
    for (std::size_t i = 1; i <= shell->size(); ++i) {
      In[i] = shell->in(i);
      QN[i] = shell->qn(i);
    }
    for (std::size_t k = 0; k < 2; ++k) {
      creation[k] = SU2Shell::QJ::components(*shell, twoj[k]);
      annihilation[k].clear();
      for (const auto &cp : creation[k]) annihilation[k].push_back(cp.x.transpose());
    }
  }

  // ClebschGordan[ket (p), op, bra (1)]
  double specdens_factor(const Invar &Ip, const Invar &I1) const override {
    check_diff(Ip, I1, "Q", 1);
    return su2_doublet_factor(Ip.get("JJ"), I1.get("JJ"));
  }

  // Rank-3/2 operator: (2 J1+1)/4, see su2_doublet_factor().
  double specdensquad_factor(const Invar &Ip, const Invar &I1) const override {
    check_diff(Ip, I1, "Q", 1);
    const int jjp = Ip.get("JJ");
    const int jj1 = I1.get("JJ");
    my_assert(std::abs(jj1 - jjp) == 1 || std::abs(jj1 - jjp) == 3);
    if (jj1 == jjp + 3) return S(jjp) / 2.0 + 1.0;
    if (jj1 == jjp + 1) {
      my_assert(jjp >= 2); // a singlet and a quadruplet cannot couple to a doublet
      return S(jjp) / 2.0 + 0.5;
    }
    if (jj1 == jjp - 1) {
      my_assert(jjp >= 2); // triangle inequality
      return S(jjp) / 2.0;
    }
    if (jj1 == jjp - 3) {
      my_assert(jjp >= 4); // triangle inequality
      return S(jjp) / 2.0 - 0.5;
    }
    my_assert_not_reached();
    return 0;
  }

  HAS_DOUBLET;
  HAS_QUADRUPLET;
  DECL;
};

// <||f||> of the doublet (jndx = 0) and quadruplet (jndx = 1) tensors are stored as channels 0 and 1; the hopping uses
// the coefficients of channel 0.
template<typename SC>
class QJTerms : public ShellTerms<SC> {
 public:
   using ShellTerms<SC>::ShellTerms;
   void offdiag_j(const std::size_t i, const std::size_t j, const std::size_t jndx, const coef_traits<SC> factor) const {
     this->hop(i, j, jndx, 0, factor * this->coef.xi(this->N, 0));
   }
};

// Hopping between the previous sites and the added sites through the doublet and quadruplet blocks of <||f||>, and
// on-site energies, with the coefficients of channel 0.
template<typename SC>
void SymmetryQJ<SC>::make_matrix(Matrix &h, const Step &step, const SubspaceDimensions &qq, const Invar &I, const InvarVec &In, const Opch<SC> &opch, const Coef<SC> &coef) const {
  if (coef.matrix_chain) return MatrixChain::add_quadratic(*this, P, *shell, {I.get("JJ") - 1}, step, h, qq, In, opch, *coef.matrix_chain);
  const QJTerms<SC> terms(*this, P, step, h, qq, In, opch, coef);
  const auto &c = coefficients(I.get("JJ") - 1);
  for (std::size_t k = 0; k < 2; ++k)
    for (const auto &[i, j, value] : c.hop[k])
      if (terms.contributes(i, j)) terms.offdiag_j(i, j, k, value);
  for (std::size_t i = 1; i <= shell->size(); ++i) terms.diag(i, shell->electrons(i));
}

}

#include "nrg-recalc-QJ.hpp"
