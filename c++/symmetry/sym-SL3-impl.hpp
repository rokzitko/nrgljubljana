#include <algorithm>
#include <array>
#include <cstddef>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "../apply-matrix-chain.hpp"
#include "abelian-common.hpp"

namespace NRG {

// Spinless fermions in three channels with the charge Q_ch = N_ch - 1 of each channel conserved. The coefficient tables
// are generated at run time (abelian_shell.hpp, the spin-up modes only); the Mathematica tables in coefnew/sl3 are the
// reference for test/unit/symmetry/abelian_shell.cpp. One <||f||> block per channel.
template<typename SC>
class SymmetrySL3 : public Symmetry<SC> {
  private:
   using Symmetry<SC>::P;
   using Symmetry<SC>::In;
   using Symmetry<SC>::QN;
   using t_coef = coef_traits<SC>;

   std::optional<AbelianShell::Shell> shell;
   std::array<std::vector<AbelianShell::Entry<double>>, 3> offdiag; // [ch] hopping f^dag_N a_{N+1}
   std::array<std::vector<Recalc_f<SC>>, 3> ftables;               // [ch]

   [[nodiscard]] static Invar shifted(const Invar &I, const std::size_t ch, const int d) {
     std::array<int, 3> q{I.get("Q1"), I.get("Q2"), I.get("Q3")};
     q[ch] += d;
     return Invar(q[0], q[1], q[2]);
   }

  public:
   using Matrix = typename traits<SC>::Matrix;
   using t_matel = typename traits<SC>::t_matel;
   SymmetrySL3(const Params &P) : Symmetry<SC>(P, {td::mean("<Q1>", "Q1"), td::square("<Q1^2>", "Q1"), td::variance("<sQ1^2>", "Q1"), td::mean("<Q2>", "Q2"), td::square("<Q2^2>", "Q2"), td::variance("<sQ2^2>", "Q2"), td::mean("<Q3>", "Q3"), td::square("<Q3^2>", "Q3"), td::variance("<sQ3^2>", "Q3")}, Invar(0,0,0)) {
     initInvar({
        {"Q1", additive}, // charge in channel 1
        {"Q2", additive}, // charge in channel 2
        {"Q3", additive}  // charge in channel 3
     });
   }

  bool triangle_inequality(const Invar &I1, const Invar &I2, const Invar &I3) const override {
    return u1_equality(I1.get("Q1"), I2.get("Q1"), I3.get("Q1")) && u1_equality(I1.get("Q2"), I2.get("Q2"), I3.get("Q2"))
       && u1_equality(I1.get("Q3"), I2.get("Q3"), I3.get("Q3"));
  }

  void load() override {
    using namespace AbelianShell;
    if (P.substeps || P.channels != 3) throw std::invalid_argument("Symmetry SL3 requires three channels (without substeps).");
    shell.emplace(Kind::SL3, 3);
    load_shell(*shell, In, QN, P);
    for (std::size_t ch = 0; ch < 3; ++ch) {
      offdiag[ch] = shell->hop_cr(c(ch, Spin::up));
      ftables[ch] = f_table<SC>(*shell, cdag(ch, Spin::up));
    }
  }

  void make_matrix(Matrix &h, const Step &step, const SubspaceDimensions &qq, const Invar &, const InvarVec &In_, const Opch<SC> &opch, const Coef<SC> &coef) const override {
     if (coef.matrix_chain) return MatrixChain::add_quadratic(*this, P, *shell, {}, step, h, qq, In_, opch, *coef.matrix_chain);
    using namespace AbelianShell;
    const auto N = step.N();
    for (std::size_t ch = 0; ch < 3; ++ch) {
      add_hopping<SC>(*this, step, offdiag[ch], ch, 0, coef.xi(N, ch), h, qq, In_, opch);
      add_number<SC>(*this, step, *shell, ch, std::nullopt, coef.zeta(N + 1, ch), h, qq);
    }
  }

  Opch<SC> recalc_irreduc(const Step &, const DiagInfo<SC> &diag) const override {
    Opch<SC> opch(P);
    for (const auto &[Ip, eig] : diag)
      for (std::size_t ch = 0; ch < 3; ++ch) AbelianShell::recalc_f_block<SC>(*this, diag, shifted(Ip, ch, +1), Ip, ftables[ch], opch[ch][0]);
    return opch;
  }

  // Fermion operators. An operator of channel ch changes only the charge Q_ch; the other channels are skipped.
  MatrixElements<SC> recalc_doublet(const DiagInfo<SC> &diag, const SubspaceStructure &substruct, const MatrixElements<SC> &cold) const override {
    MatrixElements<SC> cnew;
    for (std::size_t ch = 0; ch < 3; ++ch) {
      if (std::none_of(cold.begin(), cold.end(), [ch](const auto &block) { return block.first.second == shifted(block.first.first, ch, -1); })) continue;
      for (const auto &[I1, eig] : diag)
        AbelianShell::recalc_tensor<SC>(*this, *shell, diag, substruct, cold, I1, shifted(I1, ch, -1), shifted(Invar(0, 0, 0), ch, +1), true, cnew);
    }
    return cnew;
  }

  // Qtot (N - 3) and N1, N2, N3 (N_ch - 1)
  void recalc_global(const Step &, const DiagInfo<SC> &diag, const std::string name, MatrixElements<SC> &cnew) const override {
    using namespace AbelianShell;
    const auto add = [&](const Operator &op) { add_site_operator<SC>(*this, *shell, diag, op, t_coef(1.0), cnew); };
    if (name == "Qtot") return add(sum_channels(*shell, charge));
    for (std::size_t ch = 0; ch < 3; ++ch)
      if (name == "N" + std::to_string(ch + 1)) return add(charge(ch));
    throw std::invalid_argument(fmt::format("Global operator {} is not supported for symmetry SL3.", name));
  }
};

}
