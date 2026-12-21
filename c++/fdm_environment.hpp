#ifndef NRG_FDM_ENVIRONMENT_HPP
#define NRG_FDM_ENVIRONMENT_HPP

#include "operators.hpp"
#include "eigen.hpp"

namespace NRG {

// Infinite-temperature mean over the entire space represented by a global singlet.
template<scalar S, typename MF>
S singlet_mean(const MatrixElements<S> &m, MF mult) {
  S trace{};
  size_t dim = 0;
  for (const auto &[II, block] : m) {
    const auto d = mult(II.first);
    add_state_count(dim, d, size1(block));
    trace += d * block.trace();
  }
  my_assert(dim > 0);
  return trace / double(dim);
}

// For an earlier discard, the next site is a maximally mixed, degenerate
// environment. A -> A x 1 + 1 x a. Normalized means and covariances add
// under this extension, so their changes determine the site traces even
// when the actual site operators are represented in a coupled basis.
template<scalar S>
class FDMEnvironment {
  const MatrixElements<S> &A, &B;
  const bool global_a, global_b;
  struct Moments {
    S a{}, b{}, cov{};
  };
  Moments kept;
  double mass = 0.;
  S sum_a{}, sum_b{}; // first moments of all earlier discards, including their environments so far

  template<typename MF>
  Moments moments(MF mult) const {
    Moments m;
    if (global_a) m.a = singlet_mean(A, mult);
    if (global_b) m.b = singlet_mean(B, mult);
    if (global_a && global_b) {
      S product{};
      size_t dim = 0;
      for (const auto &[II, block] : A) {
        const auto d = mult(II.first);
        add_state_count(dim, d, size1(block));
        product += d * block.conjugate().cwiseProduct(B.at(II)).sum();
      }
      m.cov = product / double(dim) - conj_me(m.a) * m.b;
    }
    return m;
  }
 public:
  S elastic{}; // increment in <A^dagger B> due solely to the added site
  FDMEnvironment(const MatrixElements<S> &a, const MatrixElements<S> &b, bool ga, bool gb) : A(a), B(b), global_a(ga), global_b(gb) {}

  template<typename MF>
  void before_recalc(MF mult) {
    if (mass != 0.) kept = moments(mult);
  }

  template<typename MF, typename Diagonal>
  void after_recalc(MF mult, const Diagonal &discarded, double covariance_correction = 0.) {
    elastic = S{};
    if (mass != 0.) {
      const auto full = moments(mult); // before truncation and projection
      const auto a = full.a - kept.a, b = full.b - kept.b;
      elastic = conj_me(sum_a) * b + conj_me(a) * sum_b + mass * conj_me(a) * b + (mass + covariance_correction) * (full.cov - kept.cov);
      sum_a += mass * a;
      sum_b += mass * b;
    }
    // The current discards already contain this site. Only subsequent sites
    // can contribute further elastic weight to these states.
    for (const auto &[I, weights] : discarded) {
      const auto &ma = A.at({I,I}), &mb = B.at({I,I});
      for (const auto i : range0(weights.size())) {
        const auto w = mult(I) * weights[i];
        if (w == 0.) continue;
        mass += w;
        sum_a += w * ma(i, i);
        sum_b += w * mb(i, i);
      }
    }
  }
};

} // namespace NRG

#endif
