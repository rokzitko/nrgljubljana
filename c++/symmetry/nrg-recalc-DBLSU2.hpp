#include <cmath>
#include <complex>
#include <string>
#include <type_traits>
#include <vector>

namespace NRG {

// Recalculation routines for (I1,I2) subspaces, with the coefficients of SU2Shell (see sym-DBLSU2-impl.hpp).

// <I1||O||Ip> of an isospinor O of the previous sites (in the isospin of channel 1 or 2): Ip = (II11 +- 1, II21) with
// O ~ (2,1), Ip = (II11, II21 +- 1) with O ~ (1,2). These coefficients do not depend on the parity of the site index.
template<typename SC>
MatrixElements<SC> SymmetryDBLSU2<SC>::recalc_doublet(const DiagInfo<SC> &diag, const SubspaceStructure &substruct, const MatrixElements<SC> &cold) const {
  MatrixElements<SC> cnew;
  for (const auto &[I1, eig] : diag) {
    const auto J1 = twoJ(I1);
    const auto &c = coefficients(0, J1);
    for (std::size_t k = 0; k < 4; ++k) {
      const auto Ip = invar(Qn{J1[0] + doublet_shifts[k][0], J1[1] + doublet_shifts[k][1]});
      this->recalc_table(diag, substruct, cold, I1, Ip, k < 2 ? Invar(2, 1) : Invar(1, 2), cnew,
                         [&, &I1 = I1] { return SU2Shell::recalc_table<SC>(*shells[0], c.doublet[k], I1, Ip); });
    }
  }
  return cnew;
}

// <I1||F_type||Ip> of the added sites, F of channel ch: I1 = Ip +- 1 in the isospin of channel ch
template<typename SC>
Opch<SC> SymmetryDBLSU2<SC>::recalc_irreduc(const Step &step, const DiagInfo<SC> &diag) const {
  Opch<SC> opch(P);
  const auto p = parity(step);
  for (const auto &[Ip, eig] : diag) {
    const auto Jp = twoJ(Ip);
    const auto &c = coefficients(p, Jp);
    for (std::size_t ch = 0; ch < 2; ++ch)
      for (std::size_t type = 0; type < 2; ++type)
        for (std::size_t d = 0; d < 2; ++d) {
          Qn J1 = Jp;
          J1[ch] += d == 0 ? 1 : -1;
          const auto I1 = invar(J1);
          this->recalc_f_table(diag, I1, Ip, opch[ch][type], [&] { return SU2Shell::recalc_ftable<SC>(c.f[ch][type][d]); });
        }
  }
  return opch;
}

// Global operators of the added sites: the total spin SZtot, SXtot, and (complex data) SYtot
template<typename SC>
void SymmetryDBLSU2<SC>::recalc_global(const Step &step, const DiagInfo<SC> &diag, const std::string name, MatrixElements<SC> &cnew) const {
  using namespace AbelianShell;
  Operator op;
  coef_traits<SC> factor = 1.0;
  for (std::size_t ch = 0; ch < 2; ++ch) {
    if (name == "SZtot")
      op = op + spinz(ch);
    else if (name == "SXtot")
      op = op + spinx(ch);
    else if (name == "SYtot" && std::is_same_v<SC, std::complex<double>>)
      op = op + 0.5 * (spinplus(ch) + (-1.0) * spinminus(ch)); // S_y = -i (S_+ - S_-)/2, real matrix elements
    else
      throw std::invalid_argument(fmt::format("Global operator {} is not supported for symmetry DBLSU2 (SYtot requires complex data).", name));
  }
  if (name == "SYtot") {
    if constexpr (std::is_same_v<SC, std::complex<double>>) factor = coef_traits<SC>(0.0, -1.0);
  }
  const auto entries = shells[0]->site_scalar(op);
  for (const auto &[I1, eig] : diag) {
    Matrix &cn = cnew[{I1, I1}];
    const GlobalTerms<SC> terms(*this, diag, I1, cn, psgn(step.getnn() + 1));
    for (const auto &[i1, ip, value] : entries) terms.add(i1, ip, 0, factor * value);
  }
}

}
