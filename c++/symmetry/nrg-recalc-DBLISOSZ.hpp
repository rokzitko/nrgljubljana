#include <cmath>
#include <string>
#include <vector>

namespace NRG {

// Recalculation routines for (I1,I2,SZ) subspaces, with the coefficients of SU2Shell (see sym-DBLISOSZ-impl.hpp).

// <I1||O||Ip> of an isospinor O of the previous sites (in the isospin of channel 1 or 2): Ip = (II11 +- 1, II21,
// SSZ1 +- 1) with O ~ (2, 1, SSZ1 - SSZp), Ip = (II11, II21 +- 1, SSZ1 +- 1) with O ~ (1, 2, SSZ1 - SSZp). These
// coefficients do not depend on the parity of the site index.
template<typename SC>
MatrixElements<SC> SymmetryDBLISOSZ<SC>::recalc_doublet(const DiagInfo<SC> &diag, const SubspaceStructure &substruct, const MatrixElements<SC> &cold) const {
  MatrixElements<SC> cnew;
  for (const auto &[I1, eig] : diag) {
    const auto J1 = twoJ(I1);
    const auto &c = coefficients(0, J1);
    for (std::size_t k = 0; k < 8; ++k) {
      const auto Ip = invar(shifted(J1, doublet_shifts[k]));
      const Invar Iop = k < 4 ? Invar(2, 1, -doublet_shifts[k][2]) : Invar(1, 2, -doublet_shifts[k][2]);
      this->recalc_table(diag, substruct, cold, I1, Ip, Iop, cnew,
                         [&, &I1 = I1] { return SU2Shell::recalc_table<SC>(*shells[0], c.doublet[k], I1, Ip); });
    }
  }
  return cnew;
}

// <I1||F||Ip> of the added sites, F of channel ch: I1 = Ip +- 1 in the isospin of channel ch, SSZ +- 1
template<typename SC>
Opch<SC> SymmetryDBLISOSZ<SC>::recalc_irreduc(const Step &step, const DiagInfo<SC> &diag) const {
  Opch<SC> opch(P);
  const auto p = parity(step);
  for (const auto &[Ip, eig] : diag) {
    const auto Jp = twoJ(Ip);
    const auto &c = coefficients(p, Jp);
    for (std::size_t ch = 0; ch < 2; ++ch)
      for (std::size_t k = 0; k < 4; ++k) {
        const auto I1 = invar(shifted(Jp, f_shift(ch, k)));
        this->recalc_f_table(diag, I1, Ip, opch[ch][0], [&] { return SU2Shell::recalc_ftable<SC>(c.f[ch][k]); });
      }
  }
  return opch;
}

// Global operator SZtot (S_z of the added sites)
template<typename SC>
void SymmetryDBLISOSZ<SC>::recalc_global(const Step &step, const DiagInfo<SC> &diag, const std::string name, MatrixElements<SC> &cnew) const {
  if (name != "SZtot") throw std::invalid_argument(fmt::format("Global operator {} is not supported for symmetry DBLISOSZ.", name));
  const auto entries = shells[0]->site_scalar(AbelianShell::spinz(0) + AbelianShell::spinz(1));
  for (const auto &[I1, eig] : diag) {
    Matrix &cn = cnew[{I1, I1}];
    const GlobalTerms<SC> terms(*this, diag, I1, cn, psgn(step.getnn() + 1));
    for (const auto &[i1, ip, value] : entries) terms.add(i1, ip, 0, value);
  }
}

}
