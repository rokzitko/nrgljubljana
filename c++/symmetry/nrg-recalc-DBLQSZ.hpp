#include <cmath>
#include <string>
#include <vector>

namespace NRG {

// Recalculation routines for (Q1,Q2,SSZ) subspaces, with the coefficients of SU2Shell (see sym-DBLQSZ-impl.hpp).

// <I1||O||Ip> of a doublet operator O of the previous sites (of channel 1 or 2): Ip = (Q11-1, Q21, SSZ1 +- 1) with
// O ~ (1, 0, SSZ1 - SSZp), Ip = (Q11, Q21-1, SSZ1 +- 1) with O ~ (0, 1, SSZ1 - SSZp)
template<typename SC>
MatrixElements<SC> SymmetryDBLQSZ<SC>::recalc_doublet(const DiagInfo<SC> &diag, const SubspaceStructure &substruct, const MatrixElements<SC> &cold) const {
  MatrixElements<SC> cnew;
  for (const auto &[I1, eig] : diag) {
    const auto J1 = twoJ(I1);
    const auto &c = coefficients(J1);
    for (std::size_t k = 0; k < 4; ++k) {
      const auto &d = doublet_shifts[k];
      const auto Ip = invar(shifted(J1, d));
      this->recalc_table(diag, substruct, cold, I1, Ip, Invar(-d[0], -d[1], -d[2]), cnew,
                         [&, &I1 = I1] { return SU2Shell::recalc_table<SC>(*shell, c.doublet[k], I1, Ip); });
    }
  }
  return cnew;
}

// <I1||f^dag_ch||Ip> of the added sites: I1 = Ip + (charge of channel ch +1, SSZ +- 1)
template<typename SC>
Opch<SC> SymmetryDBLQSZ<SC>::recalc_irreduc(const Step &, const DiagInfo<SC> &diag) const {
  Opch<SC> opch(P);
  for (const auto &[Ip, eig] : diag) {
    const auto Jp = twoJ(Ip);
    const auto &c = coefficients(Jp);
    for (std::size_t ch = 0; ch < 2; ++ch)
      for (std::size_t k = 0; k < 2; ++k) {
        const auto I1 = invar(shifted(Jp, f_shift(ch, k)));
        this->recalc_f_table(diag, I1, Ip, opch[ch][0], [&] { return SU2Shell::recalc_ftable<SC>(c.f[ch][k]); });
      }
  }
  return opch;
}

// Global operator SZtot (S_z of the added sites)
template<typename SC>
void SymmetryDBLQSZ<SC>::recalc_global(const Step &step, const DiagInfo<SC> &diag, const std::string name, MatrixElements<SC> &cnew) const {
  if (name != "SZtot") throw std::invalid_argument(fmt::format("Global operator {} is not supported for symmetry DBLQSZ.", name));
  const auto entries = shell->site_scalar(AbelianShell::spinz(0) + AbelianShell::spinz(1));
  for (const auto &[I1, eig] : diag) {
    Matrix &cn = cnew[{I1, I1}];
    const GlobalTerms<SC> terms(*this, diag, I1, cn, psgn(step.getnn() + 1));
    for (const auto &[i1, ip, value] : entries) terms.add(i1, ip, 0, value);
  }
}

}
