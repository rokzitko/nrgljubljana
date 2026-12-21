#include <cmath>
#include <vector>

namespace NRG {

// Recalculation routines for (Q,SSZ,TZ) subspaces, with the coefficients of SU2Shell (see sym-QSZTZ-impl.hpp).

template<typename SC>
MatrixElements<SC> SymmetryQSZTZ<SC>::recalc_doublet(const DiagInfo<SC> &diag, const SubspaceStructure &substruct, const MatrixElements<SC> &cold) const {
  return recalc_doublet_masked(diag, substruct, cold, qsztz_transfer::all);
}

// <I1||O||Ip> of a doublet operator O of the previous sites with the transfers (bra - ket) (dSSZ, dTZ) in the mask:
// Ip = (Q1-1, SSZ1 - dSSZ, TZ1 - dTZ), O ~ (1, dSSZ, dTZ)
template<typename SC>
MatrixElements<SC> SymmetryQSZTZ<SC>::recalc_doublet_masked(const DiagInfo<SC> &diag, const SubspaceStructure &substruct,
                                                           const MatrixElements<SC> &cold, unsigned mask) const {
  MatrixElements<SC> cnew;
  if (mask == qsztz_transfer::none) return cnew;
  for (const auto &[I1, eig] : diag) {
    const int q1 = I1.get("Q");
    const auto J1 = twoJ(I1);
    const auto &c = coefficients(J1);
    for (std::size_t s = 0; s < 2; ++s)
      for (std::size_t k = 0; k < 3; ++k) {
        const int dssz = s == 0 ? -1 : 1, dtz = orbital_charge[k];
        if (!(mask & qsztz_transfer::bit(dssz, dtz))) continue;
        const Invar Ip(q1 - 1, J1[0] - dssz, J1[1] - dtz);
        this->recalc_table(diag, substruct, cold, I1, Ip, Invar(1, dssz, dtz), cnew,
                           [&, &bra = I1] { return SU2Shell::recalc_table<SC>(*shell, c.doublet[s][k], bra, Ip); });
      }
  }
  return cnew;
}

// <I1||f^dag||Ip> of the added sites, all channels in block 0 of channel 0: I1 = (Qp+1, SSZp +- 1, TZp + T_z of the
// channel)
template<typename SC>
Opch<SC> SymmetryQSZTZ<SC>::recalc_irreduc(const Step &, const DiagInfo<SC> &diag) const {
  Opch<SC> opch(P);
  for (const auto &[Ip, eig] : diag) {
    const int qp = Ip.get("Q");
    const auto Jp = twoJ(Ip);
    const auto &c = coefficients(Jp);
    for (std::size_t s = 0; s < 2; ++s)
      for (std::size_t k = 0; k < 3; ++k) {
        const Invar I1(qp + 1, Jp[0] + (s == 0 ? 1 : -1), Jp[1] + orbital_charge[k]);
        this->recalc_f_table(diag, I1, Ip, opch[0][0], [&] { return SU2Shell::recalc_ftable<SC>(c.f[s][k]); });
      }
  }
  return opch;
}

// <I1||O||Ip> of an operator O with SSZ = 0, -2, +2 and TZ = 0: Ip = (Q1, SSZ1, TZ1), (Q1, SSZ1 +- 2, TZ1)
template<typename SC>
MatrixElements<SC> SymmetryQSZTZ<SC>::recalc_triplet(const DiagInfo<SC> &diag, const SubspaceStructure &substruct, const MatrixElements<SC> &cold) const {
  MatrixElements<SC> cnew;
  for (const auto &[I1, eig] : diag) {
    const int q1 = I1.get("Q");
    const auto J1 = twoJ(I1);
    const auto &c = coefficients(J1);
    for (const auto &[dssz, k] : {std::pair{0, 0}, std::pair{+2, 1}, std::pair{-2, 2}}) {
      const Invar Ip(q1, J1[0] + dssz, J1[1]);
      this->recalc_table(diag, substruct, cold, I1, Ip, Invar(0, -dssz, 0), cnew,
                         [&, &bra = I1, index = k] { return SU2Shell::recalc_table<SC>(*shell, c.triplet[index], bra, Ip); });
    }
  }
  return cnew;
}

}
