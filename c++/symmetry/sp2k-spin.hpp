#ifndef NRG_SP2K_SPIN_HPP
#define NRG_SP2K_SPIN_HPP

#include "su2_shell.hpp"
#include "symplectic.hpp"

namespace NRG::SP2K {

// Spin- and Sp-reduced Nambu fermion of a complete shell. The staggered
// phase is +1 on Wilson site zero and -1 on the preceding impurity site.
inline double shell_creation(const Symplectic::Coefficients &coeff, const int rank, const int bra, const int ket, const int phase) {
  const int j = rank-ket;
  const double fock = bra > ket ? 1. : phase / std::sqrt(j+1.);
  return coeff.local_creation(bra,ket) * fock / SU2Shell::clebsch_gordan(j,-j,1,1,rank-bra,1-j);
}

// All labels are doubled. Project a tensor on the first member of a
// coupled pair at highest bra and ket weights, tracing over spectator l.
inline double tensor_factor(const int k, const int J, const int K, const int a, const int b, const int l) {
  using SU2Shell::clebsch_gordan;
  double sum = 0.;
  for (int m = -l; m <= l; m += 2)
    sum += clebsch_gordan(a,J-m,l,m,J,J) * clebsch_gordan(b,K-m,l,m,K,K) * clebsch_gordan(b,K-m,k,J-K,a,J-m);
  return sum / clebsch_gordan(K,K,k,J-K,J,J);
}

// Interchange the two members in both CG coefficients.
inline double second_factor(const int k, const int J, const int K, const int a, const int b, const int l) {
  return ((a+b+2*l-J-K)/2%2 ? -1. : 1.) * tensor_factor(k,J,K,a,b,l);
}

inline double hopping_spin(const int J, const int A, const int B, const int old_a, const int old_b) {
  using SU2Shell::clebsch_gordan;
  double result = 0.;
  for (int m = -A; m <= A; m += 2) {
    result += clebsch_gordan(old_a,J-m,A,m,J,J)
            * clebsch_gordan(old_b,J-m-1,B,m+1,J,J)
            * clebsch_gordan(old_b,J-m-1,1,1,old_a,J-m)
            * clebsch_gordan(A,m,1,1,B,m+1);
  }
  return result;
}

} // namespace NRG::SP2K
#endif
