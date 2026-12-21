#include <cmath>
#include <vector>

namespace NRG {

// Recalculation routines for (Q,J) subspaces, with the coefficients of SU2Shell (see sym-QJ-impl.hpp).

// <I1||O||Ip> of a doublet operator O of the previous sites: Ip = (Q1-1, JJ1 +- 1)
template<typename SC>
MatrixElements<SC> SymmetryQJ<SC>::recalc_doublet(const DiagInfo<SC> &diag, const SubspaceStructure &substruct, const MatrixElements<SC> &cold) const {
  MatrixElements<SC> cnew;
  for (const auto &[I1, eig] : diag) {
    const int q1 = I1.get("Q"), jj1 = I1.get("JJ");
    const auto &c = coefficients(jj1 - 1);
    for (const auto &[d, k] : {std::pair{+1, 0}, std::pair{-1, 1}}) {
      const Invar Ip(q1 - 1, jj1 + d);
      this->recalc_table(diag, substruct, cold, I1, Ip, Invar(1, 2), cnew,
                         [&, &bra = I1, index = k] { return SU2Shell::recalc_table<SC>(*shell, c.doublet[index], bra, Ip); });
    }
  }
  return cnew;
}

// <I1||O||Ip> of a quadruplet (J = 3/2) operator O of the previous sites: Ip = (Q1-1, JJ1 + 3, 1, -1, -3)
template<typename SC>
MatrixElements<SC> SymmetryQJ<SC>::recalc_quadruplet(const DiagInfo<SC> &diag, const SubspaceStructure &substruct, const MatrixElements<SC> &cold) const {
  MatrixElements<SC> cnew;
  for (const auto &[I1, eig] : diag) {
    const int q1 = I1.get("Q"), jj1 = I1.get("JJ");
    const auto &c = coefficients(jj1 - 1);
    for (std::size_t d = 0; d < 4; ++d) {
      const Invar Ip(q1 - 1, jj1 + shifts[d]);
      this->recalc_table(diag, substruct, cold, I1, Ip, Invar(1, 4), cnew,
                         [&, &bra = I1] { return SU2Shell::recalc_table<SC>(*shell, c.quadruplet[d], bra, Ip); });
    }
  }
  return cnew;
}

// <I1||T^j||Ip> of the added sites: doublet (j = 1/2, block 0 of channel 0, I1 = (Qp+1, JJp +- 1)) and quadruplet
// (j = 3/2, block 0 of channel 1, I1 = (Qp+1, JJp + 3, 1, -1, -3))
template<typename SC>
Opch<SC> SymmetryQJ<SC>::recalc_irreduc(const Step &, const DiagInfo<SC> &diag) const {
  Opch<SC> opch(P);
  for (const auto &[Ip, eig] : diag) {
    const int qp = Ip.get("Q"), jjp = Ip.get("JJ");
    const auto &c = coefficients(jjp - 1);
    for (std::size_t k = 0; k < 2; ++k)
      for (std::size_t d = 0; d < 4; ++d) {
        if (k == 0 && (shifts[d] == 3 || shifts[d] == -3)) continue;
        const Invar I1(qp + 1, jjp + shifts[d]);
        this->recalc_f_table(diag, I1, Ip, opch[k][0], [&] { return SU2Shell::recalc_ftable<SC>(c.f[k][d]); });
      }
  }
  return opch;
}

}
