#include <cmath>
#include <vector>

namespace NRG {

// Recalculation routines for (Q,S,T) subspaces, with the coefficients of SU2Shell (see sym-QST-impl.hpp).

// <I1||O||Ip> of a doublet operator O of the previous sites that is an orbital triplet (like f): Ip = (Q1-1,
// SS1 +- 1, T1 + 0, +-1), O ~ (1, 2, 1)
template<typename SC>
MatrixElements<SC> SymmetryQST<SC>::recalc_doublet(const DiagInfo<SC> &diag, const SubspaceStructure &substruct, const MatrixElements<SC> &cold) const {
  MatrixElements<SC> cnew;
  for (const auto &[I1, eig] : diag) {
    const int q1 = I1.get("Q");
    const auto J1 = twoJ(I1);
    const auto &c = coefficients(J1);
    for (std::size_t s = 0; s < 2; ++s)
      for (std::size_t k = 0; k < 3; ++k) {
        const Invar Ip(q1 - 1, J1[0] + 1 + (s == 0 ? 1 : -1), I1.get("T") + doublet_dt[k]);
        this->recalc_table(diag, substruct, cold, I1, Ip, Invar(1, 2, 1), cnew,
                           [&, &bra = I1] { return SU2Shell::recalc_table<SC>(*shell, c.doublet[s][k], bra, Ip); });
      }
  }
  return cnew;
}

// <I1||f^dag||Ip> of the added sites (block 0 of channel 0): I1 = (Qp+1, SSp +- 1, Tp + 0, +-1)
template<typename SC>
Opch<SC> SymmetryQST<SC>::recalc_irreduc(const Step &, const DiagInfo<SC> &diag) const {
  Opch<SC> opch(P);
  for (const auto &[Ip, eig] : diag) {
    const int qp = Ip.get("Q");
    const auto Jp = twoJ(Ip);
    const auto &c = coefficients(Jp);
    for (std::size_t s = 0; s < 2; ++s)
      for (std::size_t k = 0; k < 3; ++k) {
        const Invar I1(qp + 1, Jp[0] + 1 + (s == 0 ? 1 : -1), Ip.get("T") + f_dt[k]);
        this->recalc_f_table(diag, I1, Ip, opch[0][0], [&] { return SU2Shell::recalc_ftable<SC>(c.f[s][k]); });
      }
  }
  return opch;
}

// <I1||O||Ip> of a spin-triplet, orbital-singlet operator O: Ip = (Q1, SS1, T1), (Q1, SS1 +- 2, T1)
template<typename SC>
MatrixElements<SC> SymmetryQST<SC>::recalc_triplet(const DiagInfo<SC> &diag, const SubspaceStructure &substruct, const MatrixElements<SC> &cold) const {
  MatrixElements<SC> cnew;
  for (const auto &[I1, eig] : diag) {
    const int q1 = I1.get("Q");
    const auto J1 = twoJ(I1);
    const auto &c = coefficients(J1);
    for (const auto &[dss, k] : {std::pair{0, 0}, std::pair{+2, 1}, std::pair{-2, 2}}) {
      const Invar Ip(q1, J1[0] + 1 + dss, I1.get("T"));
      this->recalc_table(diag, substruct, cold, I1, Ip, Invar(0, 3, 0), cnew,
                         [&, &bra = I1, index = k] { return SU2Shell::recalc_table<SC>(*shell, c.triplet[index], bra, Ip); });
    }
  }
  return cnew;
}

// <I1||O||Ip> of a spin-singlet, orbital-triplet operator O: Ip = (Q1, SS1, T1), (Q1, SS1, T1 +- 1)
template<typename SC>
MatrixElements<SC> SymmetryQST<SC>::recalc_orb_triplet(const DiagInfo<SC> &diag, const SubspaceStructure &substruct, const MatrixElements<SC> &cold) const {
  MatrixElements<SC> cnew;
  for (const auto &[I1, eig] : diag) {
    const int q1 = I1.get("Q");
    const auto J1 = twoJ(I1);
    const auto &c = coefficients(J1);
    for (std::size_t k = 0; k < 3; ++k) {
      const Invar Ip(q1, J1[0] + 1, I1.get("T") + orb_dt[k]);
      this->recalc_table(diag, substruct, cold, I1, Ip, Invar(0, 1, 1), cnew,
                         [&, &bra = I1] { return SU2Shell::recalc_table<SC>(*shell, c.orb_triplet[k], bra, Ip); });
    }
  }
  return cnew;
}

}
