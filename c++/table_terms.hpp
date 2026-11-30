// Apply shell coefficients to Hamiltonian blocks and global operators.

#ifndef _table_terms_hpp_
#define _table_terms_hpp_

#include <cstddef>
#include <optional>

#include "coef.hpp"
#include "invar.hpp"
#include "operators.hpp"
#include "step.hpp"
#include "subspaces.hpp"
#include "symmetry.hpp"
#include "traits.hpp"

namespace NRG {

// With substeps, the shell is a single site of channel M (step.NM()). The local channel index then refers to M.
template<scalar S>
class ShellTerms {
 protected:
   using Matrix = Matrix_traits<S>;
   using t_coef = coef_traits<S>;
   const Symmetry<S> &sym;
   const Step &step;
   Matrix &h;
   const SubspaceDimensions &qq;
   const InvarVec &In;
   const Opch<S> &opch;
   const Coef<S> &coef;
   std::size_t N;                // index of the previous site; the added site is N+1
   std::optional<std::size_t> M; // channel of the added site with substeps
   [[nodiscard]] std::size_t chan(const std::size_t ch) const { return M ? *M : ch; }
   // Hopping between the added site and the previous site, through the block (ch, fnr) of <||f||>
   void hop(const std::size_t i, const std::size_t j, const std::size_t ch, const std::size_t fnr, const t_coef factor) const {
     sym.offdiag_function_impl(step, i, j, ch, fnr, factor, h, qq, In, opch);
   }
 public:
   ShellTerms(const Symmetry<S> &sym, const Params &P, const Step &step, Matrix &h, const SubspaceDimensions &qq, const InvarVec &In,
              const Opch<S> &opch, const Coef<S> &coef)
     : sym(sym), step(step), h(h), qq(qq), In(In), opch(opch), coef(coef), N(P.substeps ? step.NM().first : step.N()) {
     if (P.substeps) M = step.NM().second;
   }
   [[nodiscard]] bool contributes(const std::size_t i, const std::size_t j) const { return qq.offdiag_contributes(i, j); }
   // Hopping xi between the added site and the previous one, using block 0 of <||f||>.
   void offdiag(const std::size_t i, const std::size_t j, const std::size_t ch, const t_coef factor) const {
     hop(i, j, chan(ch), 0, factor * coef.xi(N, chan(ch)));
   }
   void offdiag(const std::size_t i, const std::size_t j, const t_coef factor) const { offdiag(i, j, 0, factor); }
   // Hopping xi with an explicit <||f||> block (SU2 and DBLSU2).
   void offdiag_block(const std::size_t fnr, const std::size_t i, const std::size_t j, const std::size_t ch, const t_coef factor) const {
     hop(i, j, chan(ch), fnr, factor * coef.xi(N, chan(ch)));
   }
   // Channel-mixing terms for QS with rungs.
   void offdiag_mix(const std::size_t i, const std::size_t j, const std::size_t ch, const t_coef factor) const {
     hop(i, j, chan(ch), 0, factor * coef.xiR(N, chan(ch)));
   }
   void runghop(const std::size_t i, const std::size_t j, const t_coef factor) const {
     sym.diag_offdiag_function(step, i, j, factor * coef.zetaR(N + 1, 0), h, qq);
   }
   // Anomalous hopping kappa.
   void anomalous(const std::size_t i, const std::size_t j, const std::size_t ch, const t_coef factor) const {
     hop(i, j, chan(ch), 0, factor * coef.kappa(N, chan(ch)));
   }
   // On-site energy zeta, weighted by the number of electrons of the added site in combination i.
   void diag(const std::size_t i, const std::size_t ch, const double number) const {
     sym.diag_function(step, i, number, coef.zeta(N + 1, chan(ch)), h, qq);
   }
   void diag(const std::size_t i, const double number) const { diag(i, 0, number); }
   // On-site pairing uses the conjugate of delta. The pairing operator is twice the isospin.
   void isospinx(const std::size_t i, const std::size_t j, const std::size_t ch, const t_coef factor) const {
     const t_coef delta = coef.delta(N + 1, chan(ch));
     sym.diag_offdiag_function(step, i, j, factor * 2.0 * conj_me(delta), h, qq);
   }
};

// Accumulate the added sites' contribution to a global operator within subspace I. The transverse isospin
// components are multiplied by 'iso', the sign of the isospin of the added site on a bipartite chain.
template<scalar S>
class GlobalTerms {
   using t_coef = coef_traits<S>;
   const Symmetry<S> &sym;
   const DiagInfo<S> &diag;
   const Invar &I;
   Matrix_traits<S> &cn;
   double iso;
 public:
   GlobalTerms(const Symmetry<S> &sym, const DiagInfo<S> &diag, const Invar &I, Matrix_traits<S> &cn, const double iso = 1.0)
     : sym(sym), diag(diag), I(I), cn(cn), iso(iso) {}
   void add(const std::size_t i1, const std::size_t ip, const t_coef value) const {
     sym.recalc1_global(diag, I, cn, i1, ip, value);
   }
   void add_iso(const std::size_t i1, const std::size_t ip, const t_coef value) const {
     sym.recalc1_global(diag, I, cn, i1, ip, value * iso);
   }
};

} // namespace NRG

#endif
