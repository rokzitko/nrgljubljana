#include <cmath>
#include <string>
#include <vector>

namespace NRG {

// Recalculation routines for (SSZ,P) subspaces, with the coefficients of SU2Shell (see sym-SPU1LR-impl.hpp).

// <I1||O||Ip> of a doublet operator O of even parity: Ip = (SSZ1 +- 1, P1); O has SSZ = SSZ1 - SSZp
template<typename SC>
MatrixElements<SC> SymmetrySPU1LR<SC>::recalc_doublet(const DiagInfo<SC> &diag, const SubspaceStructure &substruct, const MatrixElements<SC> &cold) const {
  MatrixElements<SC> cnew;
  for (const auto &[I1, eig] : diag) {
    const auto J1 = twoJ(I1);
    const auto &c = coefficients(J1);
    for (const auto &[dssz, k] : {std::pair{+1, 0}, std::pair{-1, 1}}) {
      const Invar Ip(J1[0] + dssz, J1[1]);
      this->recalc_table(diag, substruct, cold, I1, Ip, Invar(-dssz, 1), cnew,
                         [&, &bra = I1, index = k] { return SU2Shell::recalc_table<SC>(*shell, c.doublet[index], bra, Ip); });
    }
  }
  return cnew;
}

// <I1||f^dag_ch||Ip> of the added sites: I1 = (SSZp +- 1, +-Pp); f^dag_ch has no definite parity.
template<typename SC>
Opch<SC> SymmetrySPU1LR<SC>::recalc_irreduc(const Step &, const DiagInfo<SC> &diag) const {
  Opch<SC> opch(P);
  for (const auto &[Ip, eig] : diag) {
    const auto Jp = twoJ(Ip);
    const auto &c = coefficients(Jp);
    for (std::size_t ch = 0; ch < c.f.size(); ++ch)
      for (std::size_t k = 0; k < 4; ++k) {
        const Invar I1(Jp[0] + (k % 2 == 0 ? 1 : -1), k < 2 ? Jp[1] : -Jp[1]);
        this->recalc_f_table(diag, I1, Ip, opch[ch][0], [&] { return SU2Shell::recalc_ftable<SC>(c.f[ch][k]); });
      }
  }
  return opch;
}

// <I1||O||Ip> of an operator O of even parity with SSZ = 0, +-2: Ip = (SSZ1, P1), (SSZ1 +- 2, P1)
template<typename SC>
MatrixElements<SC> SymmetrySPU1LR<SC>::recalc_triplet(const DiagInfo<SC> &diag, const SubspaceStructure &substruct, const MatrixElements<SC> &cold) const {
  MatrixElements<SC> cnew;
  for (const auto &[I1, eig] : diag) {
    const auto J1 = twoJ(I1);
    const auto &c = coefficients(J1);
    for (const auto &[dssz, k] : {std::pair{0, 0}, std::pair{+2, 1}, std::pair{-2, 2}}) {
      const Invar Ip(J1[0] + dssz, J1[1]);
      this->recalc_table(diag, substruct, cold, I1, Ip, Invar(-dssz, 1), cnew,
                         [&, &bra = I1, index = k] { return SU2Shell::recalc_table<SC>(*shell, c.triplet[index], bra, Ip); });
    }
  }
  return cnew;
}

// Global operators of the added sites: Qtot (charge, sum over channels of n_ch - 1), and the total isospin Iztot,
// Ixtot, Iptot, Imtot; the transverse components are multiplied by (-1)^N (GlobalTerms::add_iso).
template<typename SC>
void SymmetrySPU1LR<SC>::recalc_global(const Step &step, const DiagInfo<SC> &diag, const std::string name, MatrixElements<SC> &cnew) const {
  using namespace AbelianShell;
  Operator op;
  bool transverse = false;
  for (std::size_t ch = 0; ch < shell->channels(); ++ch) {
    if (name == "Qtot")
      op = op + charge(ch);
    else if (name == "Iztot")
      op = op + isospinz(ch);
    else if (name == "Ixtot" || name == "Iptot" || name == "Imtot") {
      transverse = true;
      op = op + (name == "Ixtot" ? isospinx(ch) : name == "Iptot" ? isospinplus(ch) : isospinminus(ch));
    } else
      throw std::invalid_argument(fmt::format("Global operator {} is not supported for symmetry SPU1LR.", name));
  }
  const auto entries = shell->site_scalar(op);
  for (const auto &[I1, eig] : diag) {
    Matrix &cn = cnew[{I1, I1}];
    const GlobalTerms<SC> terms(*this, diag, I1, cn, psgn(step.getnn() + 1));
    for (const auto &[i1, ip, value] : entries) {
      if (transverse)
        terms.add_iso(i1, ip, value);
      else
        terms.add(i1, ip, value);
    }
  }
}

}
