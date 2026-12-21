#ifndef NRG_LANCZOS_HPP
#define NRG_LANCZOS_HPP

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include <gmp.h>

namespace NRG {

// For t_n ~ Lambda^(-n/2), errors in high-energy components grow roughly
// as the product of 1/t_n. Allow guard bits for the prefactors and rounding.
inline unsigned int lanczos_precision(double lambda, size_t nmax) {
  const double n = static_cast<double>(nmax);
  const double bits = std::ceil(n * (n + 1.) * std::log2(lambda) / 4. + 2. * (n + 1.) + 256.);
  if (!std::isfinite(bits) || bits > std::numeric_limits<int>::max())
    throw std::invalid_argument("Automatic Lanczos precision out of range; check Lambda and Nmax.");
  return static_cast<unsigned int>(std::max(4096., bits));
}

[[noreturn]] inline void lanczos_error(size_t n, const std::string &reason) {
  throw std::runtime_error("Lanczos breakdown at n=" + std::to_string(n) + ": " + reason +
                           ". Check star support and mMAX, increase preccpp or use tridiag_method=rkpw.");
}

// The three-term recurrence can return positive hoppings even after it has
// converged to a second copy of an earlier pole. Double precision suffices
// for detecting large overlaps, independently of the shape of the bath.
class LanczosChecks {
  std::vector<std::vector<double>> basis;
 public:
  template<typename V>
  void add(V &positive, V &negative) {
    std::vector<double> q;
    q.reserve(2 * positive.size());
    for (size_t m = 0; m < positive.size(); ++m) {
      q.push_back(mpf_get_d(positive[m]));
      q.push_back(mpf_get_d(negative[m]));
    }
    for (const auto &prev : basis) {
      double overlap = 0.;
      for (size_t i = 0; i < q.size(); ++i) overlap += prev[i] * q[i];
      if (!(std::abs(overlap) <= 1e-8)) lanczos_error(basis.size() - 1, "loss of orthogonality");
    }
    basis.push_back(std::move(q));
  }
};

inline void check_lanczos_coefficients(size_t n, double xi, double zeta, double scaled_xi, double scaled_zeta) {
  if (!(xi > 0. && scaled_xi > 0.) || !std::isfinite(scaled_xi) || !std::isfinite(scaled_zeta) || (zeta != 0. && scaled_zeta == 0.))
    lanczos_error(n, "invalid or underflowed chain coefficient");
}

} // namespace NRG

#endif
