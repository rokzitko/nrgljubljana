#include <cmath>
#include <string>
#include <vector>

namespace NRG {

// Recalculation routines for (I,SZ) subspaces, with the coefficients of SU2Shell (see sym-ISOSZ-impl.hpp).

// <I1||O||Ip> of a doublet operator O of the previous sites: Ip = (II1 +- 1, SSZ1 +- 1); the operator has
// SSZ = SSZ1 - SSZp. These coefficients do not depend on the parity of the site index.
template<typename SC>
MatrixElements<SC> SymmetryISOSZ<SC>::recalc_doublet(const DiagInfo<SC> &diag, const SubspaceStructure &substruct, const MatrixElements<SC> &cold) const {
  MatrixElements<SC> cnew;
  for (const auto &[I1, eig] : diag) {
    const auto J1 = twoJ(I1);
    const auto &c = coefficients(0, J1);
    for (std::size_t k = 0; k < 4; ++k) {
      const auto Ip = invar(shifted(J1, doublet_shifts[k]));
      this->recalc_table(diag, substruct, cold, I1, Ip, Invar(2, -doublet_shifts[k][1]), cnew,
                         [&, &bra = I1] { return SU2Shell::recalc_table<SC>(*shells[0], c.doublet[k], bra, Ip); });
    }
  }
  return cnew;
}

// <I1||F||Ip> of the added site(s), I1 = (IIp +- 1, SSZp +- 1)
template<typename SC>
Opch<SC> SymmetryISOSZ<SC>::recalc_irreduc(const Step &step, const DiagInfo<SC> &diag) const {
  Opch<SC> opch(P);
  const auto p = parity(step);
  for (const auto &[Ip, eig] : diag) {
    const auto Jp = twoJ(Ip);
    const auto &c = coefficients(p, Jp);
    for (std::size_t ch = 0; ch < c.f.size(); ++ch)
      for (std::size_t k = 0; k < 4; ++k) {
        const auto I1 = invar(shifted(Jp, doublet_shifts[k]));
        this->recalc_f_table(diag, I1, Ip, opch[ch][0], [&] { return SU2Shell::recalc_ftable<SC>(c.f[ch][k]); });
      }
  }
  return opch;
}

// <I1||O||Ip> of an isospin-singlet operator O of the previous sites with SSZ = 0, +-2: Ip = (II1, SSZ1), (II1, SSZ1 +- 2)
template<typename SC>
MatrixElements<SC> SymmetryISOSZ<SC>::recalc_triplet(const DiagInfo<SC> &diag, const SubspaceStructure &substruct, const MatrixElements<SC> &cold) const {
  MatrixElements<SC> cnew;
  for (const auto &[I1, eig] : diag) {
    const auto J1 = twoJ(I1);
    const auto &c = coefficients(0, J1);
    for (std::size_t k = 0; k < 3; ++k) {
      const auto Ip = invar(shifted(J1, triplet_shifts[k]));
      this->recalc_table(diag, substruct, cold, I1, Ip, Invar(1, -triplet_shifts[k][1]), cnew,
                         [&, &bra = I1] { return SU2Shell::recalc_table<SC>(*shells[0], c.triplet[k], bra, Ip); });
    }
  }
  return cnew;
}

// Global operator SZtot (S_z of the added sites, summed over the channels)
template<typename SC>
void SymmetryISOSZ<SC>::recalc_global(const Step &step, const DiagInfo<SC> &diag, const std::string name, MatrixElements<SC> &cnew) const {
  if (name != "SZtot") throw std::invalid_argument(fmt::format("Global operator {} is not supported for symmetry ISOSZ.", name));
  AbelianShell::Operator op;
  for (std::size_t ch = 0; ch < shells[0]->channels(); ++ch) op = op + AbelianShell::spinz(ch);
  const auto entries = shells[0]->site_scalar(op);
  for (const auto &[I1, eig] : diag) {
    Matrix &cn = cnew[{I1, I1}];
    const GlobalTerms<SC> terms(*this, diag, I1, cn, psgn(step.getnn() + 1));
    for (const auto &[i1, ip, value] : entries) terms.add(i1, ip, value);
  }
}

}
