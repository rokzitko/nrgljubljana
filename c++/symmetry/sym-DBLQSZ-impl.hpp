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

// Charges of the two channels and the spin projection (two channels without tunneling between them). The coefficient
// tables are generated at run time (c++/su2_shell.hpp, three U(1) factors); the Mathematica tables in coefnew/dblqsz
// are the reference for test/unit/symmetry/su2_shell.cpp. SSZ is 2S_z+1; it enters only through differences.
template<typename SC>
class SymmetryDBLQSZ : public SymField<SC> {
 private:
   using Symmetry<SC>::P;
   using Symmetry<SC>::In;
   using Symmetry<SC>::QN;
   using Qn = SU2Shell::Qn;

   std::optional<SU2Shell::Shell> shell;

   // Coefficients for J = (Q1, Q2, SSZ) of the new subspace (Hamiltonian, <||f||>) or of the bra (recalculation of
   // operators of the previous sites)
   struct Coefficients {
     std::array<std::vector<AbelianShell::Entry<double>>, 2> hop; // [site channel]
     std::array<std::array<std::vector<SU2Shell::Row>, 2>, 2> f;  // [channel][I1 = Ip + (charge of the channel +1, SSZ +1), (+1, -1)]
     std::array<std::vector<SU2Shell::Row>, 4> doublet;           // [Ip = I1 + doublet_shifts]
   };
   SU2Shell::Cache<std::array<int, 3>, Coefficients> cache;
   static constexpr std::array<Qn, 4> doublet_shifts{Qn{-1, 0, 1}, Qn{-1, 0, -1}, Qn{0, -1, 1}, Qn{0, -1, -1}};
   [[nodiscard]] static Qn shifted(const Qn &J, const Qn &d) { return {J[0] + d[0], J[1] + d[1], J[2] + d[2]}; }
   [[nodiscard]] static Qn f_shift(const std::size_t ch, const std::size_t k) {
     Qn d{};
     d[ch] = 1;
     d[2] = k == 0 ? 1 : -1;
     return d;
   }

   const Coefficients &coefficients(const Qn &J) const {
     return cache.get({J[0], J[1], J[2]}, [&] {
       using AbelianShell::Spin;
       Coefficients n;
       for (std::size_t ch = 0; ch < 2; ++ch) {
         // f^dag_{N,ch,s}: charge of channel ch +1, 2S_z + 2s
         n.hop[ch] = shell->coupling({{f_shift(ch, 0), 1.0, &shell->c(ch, Spin::up)}, {f_shift(ch, 1), 1.0, &shell->c(ch, Spin::down)}}, Qn{}, J);
         const std::vector<SU2Shell::Component> comps{{f_shift(ch, 0), shell->cdag(ch, Spin::up)}, {f_shift(ch, 1), shell->cdag(ch, Spin::down)}};
         for (std::size_t k = 0; k < 2; ++k) n.f[ch][k] = shell->recalc_site(comps, Qn{}, shifted(J, f_shift(ch, k)), J);
       }
       for (std::size_t k = 0; k < 4; ++k) n.doublet[k] = shell->recalc_tensor(Qn{}, J, shifted(J, doublet_shifts[k]), true);
       return n;
     });
   }
   [[nodiscard]] static Qn twoJ(const Invar &I) { return {I.get("Q1"), I.get("Q2"), I.get("SSZ")}; }
   [[nodiscard]] static Invar invar(const Qn &J) { return Invar(J[0], J[1], J[2]); }

 public:
   using Matrix = typename traits<SC>::Matrix;
   using t_matel = typename traits<SC>::t_matel;
   SymmetryDBLQSZ(const Params &P) : SymField<SC>(P, {td::sz_square("<Sz^2>"), td::sz("<Sz>"), td::mean("<Q1>", "Q1"), td::square("<Q1^2>", "Q1"), td::mean("<Q2>", "Q2"), td::square("<Q2^2>", "Q2")}, Invar(0, 0, 0)) {
     initInvar({
        {"Q1", additive}, // charge 1
        {"Q2", additive}, // charge 2
        {"SSZ", additive}  // spin projection
     });
   }
   bool triangle_inequality(const Invar &I1, const Invar &I2, const Invar &I3) const override {
     return u1_equality(I1.get("Q1"),  I2.get("Q1"),  I3.get("Q1"))
         && u1_equality(I1.get("Q2"),  I2.get("Q2"),  I3.get("Q2"))
         && u1_equality(I1.get("SSZ"), I2.get("SSZ"), I3.get("SSZ"));
   }
  void load() override {
    if (P.channels != 2) throw std::invalid_argument("Symmetry DBLQSZ requires two channels.");
    using namespace AbelianShell;
    shell.emplace(2, SU2Shell::Spec{{}, {charge(0), charge(1), 2.0 * (spinz(0) + spinz(1))}, false, true, false, {}, true, {}, -1});
    my_assert(shell->size() == P.combs);
    for (std::size_t i = 1; i <= shell->size(); ++i) {
      In[i] = shell->in(i);
      QN[i] = shell->qn(i);
    }
  }
  DECL;
  HAS_DOUBLET;
  HAS_GLOBAL;
};

// Hopping between the previous sites and the added sites, and on-site energies.
template<typename SC>
void SymmetryDBLQSZ<SC>::make_matrix(Matrix &h, const Step &step, const SubspaceDimensions &qq, const Invar &I, const InvarVec &In, const Opch<SC> &opch, const Coef<SC> &coef) const {
  if (coef.matrix_chain) return MatrixChain::add_quadratic(*this, P, *shell, twoJ(I), step, h, qq, In, opch, *coef.matrix_chain);
  const ShellTerms<SC> terms(*this, P, step, h, qq, In, opch, coef);
  const auto &c = coefficients(twoJ(I));
  for (std::size_t ch = 0; ch < 2; ++ch) {
    for (std::size_t i = 1; i <= shell->size(); ++i) terms.diag(i, ch, shell->electrons(i, ch));
    for (const auto &[i, j, value] : c.hop[ch])
      if (terms.contributes(i, j)) terms.offdiag(i, j, ch, value);
  }
}

}

#include "nrg-recalc-DBLQSZ.hpp"
