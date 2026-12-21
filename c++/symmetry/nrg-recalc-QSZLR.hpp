#include <cmath>
#include <vector>

namespace NRG {

// Recalculation routines for (Q,SSZ,P) subspaces, with the coefficients of SU2Shell (see sym-QSZLR-impl.hpp).

// <I1||f^dag_ch||Ip> of the added sites: I1 = (Qp+1, SSZp +- 1, +-Pp); f^dag_ch has no definite parity.
template<typename SC>
Opch<SC> SymmetryQSZLR<SC>::recalc_irreduc(const Step &, const DiagInfo<SC> &diag) const {
  Opch<SC> opch(P);
  for (const auto &[Ip, eig] : diag) {
    const int qp = Ip.get("Q");
    const auto Jp = twoJ(Ip);
    const auto &c = coefficients(Jp);
    for (std::size_t ch = 0; ch < 2; ++ch)
      for (std::size_t k = 0; k < 4; ++k) {
        const Invar I1(qp + 1, Jp[0] + (k % 2 == 0 ? 1 : -1), k < 2 ? Jp[1] : -Jp[1]);
        this->recalc_f_table(diag, I1, Ip, opch[ch][0], [&] { return SU2Shell::recalc_ftable<SC>(c.f[ch][k]); });
      }
  }
  return opch;
}

// <I1||O||Ip> of a doublet operator O of even parity: Ip = (Q1-1, SSZ1 +- 1, P1); O has SSZ = SSZ1 - SSZp
template<typename SC>
MatrixElements<SC> SymmetryQSZLR<SC>::recalc_doublet(const DiagInfo<SC> &diag, const SubspaceStructure &substruct, const MatrixElements<SC> &cold) const {
  MatrixElements<SC> cnew;
  for (const auto &[I1, eig] : diag) {
    const int q1 = I1.get("Q");
    const auto J1 = twoJ(I1);
    const auto &c = coefficients(J1);
    for (const auto &[dssz, k] : {std::pair{+1, 0}, std::pair{-1, 1}}) {
      const Invar Ip(q1 - 1, J1[0] + dssz, J1[1]);
      this->recalc_table(diag, substruct, cold, I1, Ip, Invar(1, -dssz, +1), cnew,
                         [&, &bra = I1, index = k] { return SU2Shell::recalc_table<SC>(*shell, c.doublet[index], bra, Ip); });
    }
  }
  return cnew;
}

// <I1||O||Ip> of an operator O of even parity with SSZ = 0, +-2: Ip = (Q1, SSZ1, P1), (Q1, SSZ1 +- 2, P1)
template<typename SC>
MatrixElements<SC> SymmetryQSZLR<SC>::recalc_triplet(const DiagInfo<SC> &diag, const SubspaceStructure &substruct, const MatrixElements<SC> &cold) const {
  MatrixElements<SC> cnew;
  for (const auto &[I1, eig] : diag) {
    const int q1 = I1.get("Q");
    const auto J1 = twoJ(I1);
    const auto &c = coefficients(J1);
    for (const auto &[dssz, k] : {std::pair{0, 0}, std::pair{+2, 1}, std::pair{-2, 2}}) {
      const Invar Ip(q1, J1[0] + dssz, J1[1]);
      this->recalc_table(diag, substruct, cold, I1, Ip, Invar(0, -dssz, +1), cnew,
                         [&, &bra = I1, index = k] { return SU2Shell::recalc_table<SC>(*shell, c.triplet[index], bra, Ip); });
    }
  }
  return cnew;
}

}
