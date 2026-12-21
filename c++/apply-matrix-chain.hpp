#ifndef _apply_matrix_chain_hpp_
#define _apply_matrix_chain_hpp_

#include "symmetry.hpp"

namespace NRG::MatrixChain {

template<scalar S> S value_as(Complex value) {
  if constexpr (is_complex<S>::value) return value;
  else {
    if (value.imag() != 0.) throw std::logic_error("Complex coefficient in real matrix-chain calculation");
    return value.real();
  }
}

template<scalar S, typename Shell>
void add_quadratic(const Symmetry<S> &sym, const Params &P, const Shell &shell, const std::array<int,3> &sector, const Step &step,
                   Matrix_traits<S> &h, const SubspaceDimensions &qq, const InvarVec &anc, const Opch<S> &opch, const Chain &chain) {
  const auto [n, active] = P.substeps ? step.NM() : std::pair{step.N(), std::size_t{0}};
  const auto spins = static_cast<std::size_t>(P.spin);
  const auto begin = active * spins;
  const auto count = P.substeps ? spins : P.channels * spins;
  const auto apply = [&, site = n, active_channel = active](Term term, std::size_t i, std::size_t j, Complex value, bool bond) {
    if (value == Complex{}) return;
    const RowKey key{bond ? sector : std::array<int,3>{}, (site + 1) % 2, i, j, term};
    for (const auto &[bra, ket, channel, block, factor] : sym.matrix_shell_cache.rows(shell, P.symtype.value(), key)) {
      if (bond && !qq.offdiag_contributes(bra, ket)) continue;
      const auto coefficient = value_as<S>(value * factor);
      if (bond)
        sym.offdiag_function_impl(step, bra, ket, P.substeps ? active_channel : channel, block, coefficient, h, qq, anc, opch);
      else if (anc[bra-1] == anc[ket-1])
        sym.diag_offdiag_function(step, bra, ket, coefficient, h, qq);
    }
  };
  const auto &onsite = chain.onsite[n+1], &pairing = chain.pairing[n+1];
  const auto &hopping = chain.hopping[n], &anomalous = chain.anomalous[n];
  for (std::size_t i = 0; i < count; ++i)
    for (std::size_t j = 0; j < count; ++j) {
      const auto row = begin+i, col = begin+j;
      apply(Term::number, i, j, onsite(row,col), false);
      if (pairing.size() && i < j) {
        apply(Term::create_pair, i, j, pairing(row,col), false);
        apply(Term::annihilate_pair, i, j, std::conj(pairing(row,col)), false);
      }
      // The block builder uses an old creation operator; the onsite Fock
      // operator stands to its right. The Hermitian adjoint is implicit.
      apply(Term::hop, i, j, std::conj(hopping(row,col)), true);
      if (anomalous.size()) apply(Term::anomalous_hop, i, j, -anomalous(row,col), true);
    }
}

} // namespace NRG::MatrixChain

#endif
