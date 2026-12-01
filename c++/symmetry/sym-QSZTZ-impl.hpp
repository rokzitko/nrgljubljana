#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>
#include "../apply-matrix-chain.hpp"
#include "doublet_transfer.hpp"

#include "table_terms.hpp"
#include "su2-tables.hpp"

namespace NRG {

// U(1) charge, spin projection, and orbital projection T_z of three channels with orbital charges +1, 0, -1 (channels
// 0, 1, 2). The coefficient tables are generated at run time (c++/su2_shell.hpp, U(1) factors only); the Mathematica
// tables in coefnew/qsztz are the reference for test/unit/symmetry/su2_shell.cpp. As for QSTZ, the three Wilson chains
// are equal: the Hamiltonian uses the coefficients of channel 0, and <||f||> of all three channels is stored in block 0
// of channel 0. SSZ is 2S_z+1; it enters only through differences.
template<typename SC>
class SymmetryQSZTZ : public SymField<SC> {
 private:
   using Symmetry<SC>::P;
   using Symmetry<SC>::In;
   using Symmetry<SC>::QN;
   using Qn = SU2Shell::Qn;

   std::optional<SU2Shell::Shell> shell;
   static constexpr std::array<int, 3> orbital_charge{1, 0, -1}; // T_z of channels 0, 1, 2

   // Coefficients for J = (SSZ, TZ) of the new subspace (Hamiltonian, <||f||>) or of the bra (recalculation of operators
   // of the previous sites)
   struct Coefficients {
     std::vector<AbelianShell::Entry<double>> hop;                     // all channels
     std::array<std::array<std::vector<SU2Shell::Row>, 3>, 2> f;      // [SSZ1 - SSZp = +1, -1][TZ1 - TZp = +1, 0, -1]
     std::array<std::array<std::vector<SU2Shell::Row>, 3>, 2> doublet; // [bra - ket SSZ = -1, +1][bra - ket TZ = +1, 0, -1]
     std::array<std::vector<SU2Shell::Row>, 3> triplet;               // [Ip = SSZ1, SSZ1+2, SSZ1-2]
   };
   SU2Shell::Cache<std::array<int, 2>, Coefficients> cache;

   const Coefficients &coefficients(const Qn &J) const {
     return cache.get({J[0], J[1]}, [&] {
       using AbelianShell::Spin;
       Coefficients n;
       std::vector<SU2Shell::Term> terms;
       std::vector<SU2Shell::Component> comps;
       for (std::size_t ch = 0; ch < 3; ++ch) {
         const int t = orbital_charge[ch];
         terms.push_back({Qn{1, t}, 1.0, &shell->c(ch, Spin::up)});
         terms.push_back({Qn{-1, t}, 1.0, &shell->c(ch, Spin::down)});
         comps.push_back({Qn{1, t}, shell->cdag(ch, Spin::up)});
         comps.push_back({Qn{-1, t}, shell->cdag(ch, Spin::down)});
       }
       n.hop = shell->coupling(terms, Qn{}, J);
       for (std::size_t s = 0; s < 2; ++s)
         for (std::size_t k = 0; k < 3; ++k) n.f[s][k] = shell->recalc_site(comps, Qn{}, Qn{J[0] + (s == 0 ? 1 : -1), J[1] + orbital_charge[k]}, J);
       for (std::size_t s = 0; s < 2; ++s)
         for (std::size_t k = 0; k < 3; ++k)
           n.doublet[s][k] = shell->recalc_tensor(Qn{}, J, Qn{J[0] + (s == 0 ? 1 : -1), J[1] - orbital_charge[k]}, true);
       n.triplet = {shell->recalc_tensor(Qn{}, J, J, false), shell->recalc_tensor(Qn{}, J, Qn{J[0] + 2, J[1]}, false),
                    shell->recalc_tensor(Qn{}, J, Qn{J[0] - 2, J[1]}, false)};
       return n;
     });
   }
   [[nodiscard]] static Qn twoJ(const Invar &I) { return {I.get("SSZ"), I.get("TZ")}; }

 public:
   using Matrix = typename traits<SC>::Matrix;
   using t_matel = typename traits<SC>::t_matel;
   SymmetryQSZTZ(const Params &P) : SymField<SC>(P, {td::sz("<Sz>", "SSZ"), td::sz_square("<Sz^2>", "SSZ"), td::mean("<Tz>", "TZ"), td::square("<Tz^2>", "TZ"), td::mean("<Q>", "Q"), td::square("<Q^2>", "Q")}, Invar(0,0,0), Invar(1,2,1)) {
     initInvar({
        {"Q", additive},   // charge
        {"SSZ", additive}, // 2S_z+1
        {"TZ", additive}   // orbital T_z
     });
   }
   // Spin-resolved doublet spectra: the spin projection of the operator is the difference of the labels SZ (2S_z+1).
   bool check_SPIN(const Invar &I1, const Invar &Ip, const int &SPIN) const override { return I1.get("SSZ") - Ip.get("SSZ") == SPIN; }
  size_t mult(const Invar &) const override { return 1; }
  bool triangle_inequality(const Invar &I1, const Invar &I2, const Invar &I3) const override {
    return u1_equality(I1.get("Q"), I2.get("Q"), I3.get("Q")) && u1_equality(I1.get("SSZ"), I2.get("SSZ"), I3.get("SSZ"))
       && u1_equality(I1.get("TZ"), I2.get("TZ"), I3.get("TZ"));
  }
  bool Invar_allowed(const Invar &) const override { return true; }
  void load() override {
    if (P.substeps || P.channels != 3) throw std::invalid_argument("Symmetry QSZTZ requires three channels (without substeps).");
    using namespace AbelianShell;
    shell.emplace(3, SU2Shell::Spec{{}, {2.0 * (spinz(0) + spinz(1) + spinz(2)), number(0) + (-1.0) * number(2)}, true, true, false, {}, true, {}, -1});
    my_assert(shell->size() == P.combs);
    for (std::size_t i = 1; i <= shell->size(); ++i) {
      In[i] = shell->in(i);
      QN[i] = shell->qn(i);
    }
  }
  DECL;
  HAS_DOUBLET;
  MatrixElements<SC> recalc_doublet_masked(const DiagInfo<SC> &diag, const SubspaceStructure &substruct,
                                                const MatrixElements<SC> &cold, unsigned mask) const override;
  // The transfers of TZ and SZ (QSZTZ) present in the seed of a doublet, see doublet_transfer.hpp
  std::optional<unsigned> doublet_transfer_mask(const std::string &name, const MatrixElements<SC> &seed) const override {
    return qsztz_transfer::infer(name, seed);
  }
  HAS_TRIPLET;
};

// Hopping between the previous sites and the added sites (all channels, block 0 of channel 0), and on-site energies,
// with the coefficients of channel 0.
template<typename SC>
void SymmetryQSZTZ<SC>::make_matrix(Matrix &h, const Step &step, const SubspaceDimensions &qq, const Invar &I, const InvarVec &In, const Opch<SC> &opch, const Coef<SC> &coef) const {
  if (coef.matrix_chain) return MatrixChain::add_quadratic(*this, P, *shell, twoJ(I), step, h, qq, In, opch, *coef.matrix_chain);
  const ShellTerms<SC> terms(*this, P, step, h, qq, In, opch, coef);
  const auto &c = coefficients(twoJ(I));
  for (const auto &[i, j, value] : c.hop)
    if (terms.contributes(i, j)) terms.offdiag(i, j, value);
  for (std::size_t i = 1; i <= shell->size(); ++i) terms.diag(i, shell->electrons(i));
}

}

#include "nrg-recalc-QSZTZ.hpp"
