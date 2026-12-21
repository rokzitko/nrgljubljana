#include <cmath>
#include <string>
#include <vector>

namespace NRG {

// Recalculation routines for (Q,S) subspaces, with the coefficients of SU2Shell (see sym-QS-impl.hpp).

// <I1||O||Ip> of a doublet operator O of the previous sites: Ip = (Q1-1, SS1 +- 1)
template<typename SC>
MatrixElements<SC> SymmetryQS<SC>::recalc_doublet(const DiagInfo<SC> &diag, const SubspaceStructure &substruct, const MatrixElements<SC> &cold) const {
  MatrixElements<SC> cnew;
  for (const auto &[I1, eig] : diag) {
    const int q1 = I1.get("Q");
    const int ss1 = I1.get("SS");
    const auto &c = coefficients(ss1 - 1);
    for (const auto &[dss, k] : {std::pair{+1, 0}, std::pair{-1, 1}}) {
      const Invar Ip(q1 - 1, ss1 + dss);
      this->recalc_table(diag, substruct, cold, I1, Ip, Invar(1, 2), cnew, [&, &bra = I1, index = k] { return table(c.doublet[index], bra, Ip); });
    }
  }
  return cnew;
}

// <I1||f^dag||Ip> of the added site(s), I1 = (Qp+1, SSp +- 1), for channel ch of the shell, stored as channel ch_opch
template<typename SC>
Opch<SC> SymmetryQS<SC>::recalc_irreduc(const Step &, const DiagInfo<SC> &diag) const {
  Opch<SC> opch(P);
  for (const auto &[Ip, eig] : diag) {
    const int qp = Ip.get("Q");
    const int ssp = Ip.get("SS");
    const auto &c = coefficients(ssp - 1);
    for (std::size_t ch = 0; ch < shell->channels(); ++ch)
      for (const auto &[dss, k] : {std::pair{+1, 0}, std::pair{-1, 1}}) {
        const Invar I1(qp + 1, ssp + dss);
        this->recalc_f_table(diag, I1, Ip, opch[ch][0], [&, index = k] { return ftable(c.f[ch][index]); });
      }
  }
  return opch;
}

// substeps=true: the shell is one site of channel M
template<typename SC>
OpchChannel<SC> SymmetryQS<SC>::recalc_irreduc_substeps(const Step &, const DiagInfo<SC> &diag, const int M) const {
  Opch<SC> opch(P);
  for (const auto &[Ip, eig] : diag) {
    const int qp = Ip.get("Q");
    const int ssp = Ip.get("SS");
    const auto &c = coefficients(ssp - 1);
    for (const auto &[dss, k] : {std::pair{+1, 0}, std::pair{-1, 1}}) {
      const Invar I1(qp + 1, ssp + dss);
      this->recalc_f_table(diag, I1, Ip, opch[M][0], [&, index = k] { return ftable(c.f[0][index]); });
    }
  }
  return opch[M];
}

// <I1||O||Ip> of a triplet operator O of the previous sites: Ip = (Q1, SS1), (Q1, SS1+2), (Q1, SS1-2)
template<typename SC>
MatrixElements<SC> SymmetryQS<SC>::recalc_triplet(const DiagInfo<SC> &diag, const SubspaceStructure &substruct, const MatrixElements<SC> &cold) const {
  MatrixElements<SC> cnew;
  for (const auto &[I1, eig] : diag) {
    const int q1 = I1.get("Q");
    const int ss1 = I1.get("SS");
    const auto &c = coefficients(ss1 - 1);
    for (const auto &[dss, k] : {std::pair{0, 0}, std::pair{+2, 1}, std::pair{-2, 2}}) {
      const Invar Ip(q1, ss1 + dss);
      this->recalc_table(diag, substruct, cold, I1, Ip, Invar(0, 3), cnew, [&, &bra = I1, index = k] { return table(c.triplet[index], bra, Ip); });
    }
  }
  return cnew;
}

// Global operators of the added sites: Qtot (charge, sum over channels of n_ch - 1), Q1 and Q2 (numbers of electrons
// in channels 1 and 2), Qdiff (Q2 - Q1).
template<typename SC>
void SymmetryQS<SC>::recalc_global(const Step &step, const DiagInfo<SC> &diag, std::string name, MatrixElements<SC> &cnew) const {
  using namespace AbelianShell;
  const auto K = shell->channels();
  const auto occupation = [&](std::size_t ch) { return site_number(ch, step.first_channel(), K); };
  Operator op;
  if (name == "Qtot") {
    for (std::size_t ch = 0; ch < K; ++ch) op = op + charge(ch);
  } else if (name == "Q1") {
    op = occupation(0);
  } else if (name == "Q2" && P.channels >= 2) {
    op = occupation(1);
  } else if (name == "Qdiff" && P.channels >= 2) {
    op = occupation(1) + (-1.0) * occupation(0);
  } else {
    throw std::invalid_argument(fmt::format("Global operator {} is not supported for symmetry QS with {} channels.", name, P.channels));
  }
  const auto entries = shell->site_scalar(op);
  for (const auto &[I1, eig] : diag) {
    Matrix &cn = cnew[{I1, I1}];
    const GlobalTerms<SC> terms(*this, diag, I1, cn, psgn(step.added_site()));
    for (const auto &[i1, ip, value] : entries) terms.add(i1, ip, value);
  }
}

}
