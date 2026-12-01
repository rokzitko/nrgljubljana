#include <cstddef>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "../apply-matrix-chain.hpp"
#include "abelian-common.hpp"

namespace NRG {

// Spinless fermions with U(1) charge symmetry (Q = N - K). Any number of channels; the coefficient tables are generated
// at run time (abelian_shell.hpp, the spin-up modes only); the Mathematica tables in coefnew/sl are the reference for
// test/unit/symmetry/abelian_shell.cpp. One <||f||> block per channel.
template<typename SC>
class SymmetrySL : public Symmetry<SC> {
 private:
   using Symmetry<SC>::P;
   using Symmetry<SC>::In;
   using Symmetry<SC>::QN;
   using t_coef = coef_traits<SC>;

   std::optional<AbelianShell::Shell> shell;
   std::vector<std::vector<AbelianShell::Entry<double>>> offdiag; // [ch] hopping f^dag_N a_{N+1}
   std::vector<std::vector<Recalc_f<SC>>> ftables;               // [ch]

 public:
   using Matrix = typename traits<SC>::Matrix;
   using t_matel = typename traits<SC>::t_matel;
   SymmetrySL(const Params &P) : Symmetry<SC>(P, {td::mean("<Q>", "Q"), td::square("<Q^2>", "Q"), td::variance("<sQ^2>", "Q")}, Invar(0)) {
     initInvar({
        {"Q", additive} // charge
     });
   }

  bool triangle_inequality(const Invar &I1, const Invar &I2, const Invar &I3) const override { return u1_equality(I1.get("Q"), I2.get("Q"), I3.get("Q")); }

  void load() override {
    using namespace AbelianShell;
    if (P.substeps) throw std::invalid_argument("Symmetry SL does not support substeps.");
    shell.emplace(Kind::SL, std::size_t(P.channels));
    load_shell(*shell, In, QN, P);
    const auto K = shell->channels();
    offdiag.assign(K, {});
    ftables.assign(K, {});
    for (std::size_t ch = 0; ch < K; ++ch) {
      offdiag[ch] = shell->hop_cr(c(ch, Spin::up));
      ftables[ch] = f_table<SC>(*shell, cdag(ch, Spin::up));
    }
  }

  void make_matrix(Matrix &h, const Step &step, const SubspaceDimensions &qq, const Invar &, const InvarVec &In_, const Opch<SC> &opch, const Coef<SC> &coef) const override {
     if (coef.matrix_chain) return MatrixChain::add_quadratic(*this, P, *shell, {}, step, h, qq, In_, opch, *coef.matrix_chain);
    using namespace AbelianShell;
    const auto N = step.N();
    for (std::size_t ch = 0; ch < shell->channels(); ++ch) {
      add_hopping<SC>(*this, step, offdiag[ch], ch, 0, coef.xi(N, ch), h, qq, In_, opch);
      add_number<SC>(*this, step, *shell, ch, std::nullopt, coef.zeta(N + 1, ch), h, qq);
    }
  }

  Opch<SC> recalc_irreduc(const Step &, const DiagInfo<SC> &diag) const override {
    Opch<SC> opch(P);
    for (const auto &[Ip, eig] : diag)
      for (std::size_t ch = 0; ch < shell->channels(); ++ch)
        AbelianShell::recalc_f_block<SC>(*this, diag, Invar(Ip.get("Q") + 1), Ip, ftables[ch], opch[ch][0]);
    return opch;
  }

  MatrixElements<SC> recalc_doublet(const DiagInfo<SC> &diag, const SubspaceStructure &substruct, const MatrixElements<SC> &cold) const override {
    MatrixElements<SC> cnew;
    for (const auto &[I1, eig] : diag)
      AbelianShell::recalc_tensor<SC>(*this, *shell, diag, substruct, cold, I1, Invar(I1.get("Q") - 1), Invar(1), true, cnew);
    return cnew;
  }

  // Qtot (N - K), Qdiff (N_2 - N_1, two channels), N1, N2, N3 (N_ch - 1 of one channel)
  void recalc_global(const Step &, const DiagInfo<SC> &diag, const std::string name, MatrixElements<SC> &cnew) const override {
    using namespace AbelianShell;
    const auto K = shell->channels();
    const auto add = [&](const Operator &op) { add_site_operator<SC>(*this, *shell, diag, op, t_coef(1.0), cnew); };
    if (name == "Qtot") return add(sum_channels(*shell, charge));
    if (name == "Qdiff" && K >= 2) return add(number(1) + (-1.0) * number(0));
    for (std::size_t ch = 0; ch < K && ch < 3; ++ch)
      if (name == "N" + std::to_string(ch + 1)) return add(charge(ch));
    throw std::invalid_argument(fmt::format("Global operator {} is not supported for symmetry SL with {} channels.", name, K));
  }
};

}
