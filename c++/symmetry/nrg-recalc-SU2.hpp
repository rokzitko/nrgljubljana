#include <cmath>
#include <complex>
#include <string>
#include <type_traits>
#include <vector>

namespace NRG {

// Recalculation routines for (I) subspaces, with the coefficients of SU2Shell (see sym-SU2-impl.hpp).

// <I1||O||Ip> of an isospinor O of the previous sites: Ip = (II1 +- 1). These coefficients do not depend on the parity
// of the site index.
template<typename SC>
MatrixElements<SC> SymmetrySU2<SC>::recalc_doublet(const DiagInfo<SC> &diag, const SubspaceStructure &substruct, const MatrixElements<SC> &cold) const {
  MatrixElements<SC> cnew;
  for (const auto &[I1, eig] : diag) {
    const int ii1 = I1.get("II");
    const auto &c = coefficients(0, ii1 - 1);
    for (const auto &[dii, k] : {std::pair{+1, 0}, std::pair{-1, 1}}) {
      const Invar Ip(ii1 + dii);
      this->recalc_table(diag, substruct, cold, I1, Ip, Invar(2), cnew,
                         [&, &bra = I1, index = k] { return SU2Shell::recalc_table<SC>(*shells[0], c.doublet[index], bra, Ip); });
    }
  }
  return cnew;
}

// <I1||F_type||Ip> of the added sites: I1 = (IIp +- 1), blocks 0 (type 1) and 1 (type 2) of <||f||>
template<typename SC>
Opch<SC> SymmetrySU2<SC>::recalc_irreduc(const Step &step, const DiagInfo<SC> &diag) const {
  Opch<SC> opch(P);
  const auto p = parity(step);
  for (const auto &[Ip, eig] : diag) {
    const int iip = Ip.get("II");
    const auto &c = coefficients(p, iip - 1);
    for (std::size_t ch = 0; ch < c.f.size(); ++ch)
      for (std::size_t type = 0; type < 2; ++type)
        for (const auto &[dii, k] : {std::pair{+1, 0}, std::pair{-1, 1}}) {
          const Invar I1(iip + dii);
          this->recalc_f_table(diag, I1, Ip, opch[ch][type], [&, index = k] { return SU2Shell::recalc_ftable<SC>(c.f[ch][type][index]); });
        }
  }
  return opch;
}

// Global operators of the added sites: the total spin SZtot, SXtot, and (complex data) SYtot
template<typename SC>
void SymmetrySU2<SC>::recalc_global(const Step &step, const DiagInfo<SC> &diag, const std::string name, MatrixElements<SC> &cnew) const {
  using namespace AbelianShell;
  Operator op;
  coef_traits<SC> factor = 1.0;
  for (std::size_t ch = 0; ch < shells[0]->channels(); ++ch) {
    if (name == "SZtot")
      op = op + spinz(ch);
    else if (name == "SXtot")
      op = op + spinx(ch);
    else if (name == "SYtot" && std::is_same_v<SC, std::complex<double>>)
      op = op + 0.5 * (spinplus(ch) + (-1.0) * spinminus(ch)); // S_y = -i (S_+ - S_-)/2, real matrix elements
    else
      throw std::invalid_argument(fmt::format("Global operator {} is not supported for symmetry SU2 (SYtot requires complex data).", name));
  }
  if (name == "SYtot") {
    if constexpr (std::is_same_v<SC, std::complex<double>>) factor = coef_traits<SC>(0.0, -1.0);
  }
  const auto entries = shells[0]->site_scalar(op);
  for (const auto &[I1, eig] : diag) {
    Matrix &cn = cnew[{I1, I1}];
    const GlobalTerms<SC> terms(*this, diag, I1, cn, psgn(step.getnn() + 1));
    for (const auto &[i1, ip, value] : entries) terms.add(i1, ip, factor * value);
  }
}

}
