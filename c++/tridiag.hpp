// tridiag.h - Tridiagonalisation code
// Copyright (C) 2009-2020 Rok Zitko

#ifndef _tridiag_hpp_
#define _tridiag_hpp_

#include <cstddef>
#include <cmath>
#include <complex>
#include <iostream>
#include <ostream>
#include <stdexcept>
#include <vector>

#include "mp.hpp"
#include "lanczos.hpp"
#include "coef.hpp"
#include "params.hpp"
#include "star-to-chain.hpp"

namespace NRG {

inline size_t effective_lanczos_precision(const Params &P, size_t nmax) {
  // Direct C++ assignment sets the value without marking an input parameter supplied.
  return P.preccpp.supplied() || P.preccpp.value() != 4096 ? P.preccpp.value() : lanczos_precision(P.Lambda, nmax);
}

template<scalar S>
class Tridiag {
 public:
   Tridiag(Coef<S> &coef, const size_t Nmax_, const Params &P_) : Nmax(Nmax_), P(P_) {
     my_assert(P.coefchannels >= 1);
     for (unsigned int alpha = 0; alpha < P.coefchannels; alpha++) tridiag_ch(alpha, coef);
   }
 private:
   size_t Nmax;
   const Params &P;
   void tridiag_ch(const size_t alpha, Coef<S> &coef);
};

// Fix normalization of u_{n,m}, v_{n,m} to 1. IMPORTANT: pass by reference!
inline void fix_norm(vmpf &up, vmpf &um, const unsigned int mMAX, const size_t n = 0) {
  // Constants
  my_mpf mpZERO, mpONE;
  mpf_set_str(mpONE, "1.e0", 10);

  my_mpf sum, temp, tempsq;

  mpf_set(sum, mpZERO);
  for (unsigned int m = 0; m <= mMAX; m++) {
    mpf_mul(tempsq, up[m], up[m]);
    mpf_add(sum, sum, tempsq);
    mpf_mul(tempsq, um[m], um[m]);
    mpf_add(sum, sum, tempsq);
  }
  if (mpf_cmp_d(sum, 0.) <= 0) lanczos_error(n, "zero vector norm");
  mpf_sqrt(temp, sum);

  for (unsigned int m = 0; m <= mMAX; m++) {
    mpf_div(up[m], up[m], temp);
    mpf_div(um[m], um[m], temp);
  }
}

// Tridiagonalisation of the discretization coefficients; GMP Lanczos remains the default.
template<scalar S>
void Tridiag<S>::tridiag_ch(const size_t alpha, Coef<S> &coef) {
  std::cout << "Tridiagonalisation, ch=" << alpha << ".";
  if (P.tridiag_method == "rkpw")
    std::cout << " Using scalar RKPW (preccpp unused)." << std::endl;
  else
    std::cout << " Using GMP version " << gmp_version << std::endl;

  const unsigned int mMAX = coef.em.max(alpha);
  std::cout << "mMAX=" << mMAX << std::endl;

  my_assert(coef.ep.max(alpha) == mMAX);
  my_assert(coef.u0p.max(alpha) == mMAX);
  my_assert(coef.u0m.max(alpha) == mMAX);

  if (P.tridiag_method == "rkpw") {
    if (!std::isfinite(P.bandrescale.value()) || P.bandrescale <= 0.0)
      throw std::invalid_argument("rkpw: bandrescale must be positive and finite.");
    std::vector<StarPoint> star;
    star.reserve(2 * (static_cast<size_t>(mMAX) + 1));
    // Preserve shell order and the existing real-only contract for complex S.
    for (size_t m = 0; m <= mMAX; ++m) {
      star.push_back({real_part_with_check(coef.ep(m, alpha)), real_part_with_check(coef.u0p(m, alpha))});
      star.push_back({-real_part_with_check(coef.em(m, alpha)), real_part_with_check(coef.u0m(m, alpha))});
    }
    const auto chain = scalar_star_to_chain(star, Nmax + 1);
    // Validate the full channel before publishing any scaled coefficients.
    for (size_t n = 0; n < chain.xi.size(); ++n) {
      const auto xi = chain.xi[n] * P.bandrescale;
      const auto zeta = chain.zeta[n] * P.bandrescale;
      if (!std::isfinite(xi) || !std::isfinite(zeta) || (chain.xi[n] != 0.0 && xi == 0.0)
          || (chain.zeta[n] != 0.0 && zeta == 0.0))
        throw std::runtime_error("rkpw: scaled coefficient is nonfinite or underflowed.");
    }
    for (size_t n = 0; n < chain.xi.size(); ++n) {
      coef.xi.set(n, alpha, chain.xi[n] * P.bandrescale);
      coef.zeta.set(n, alpha, chain.zeta[n] * P.bandrescale);
      std::cout << "  xi(" << n << ")=" << HIGHPREC(chain.xi[n]) << std::endl;
      std::cout << "zeta(" << n << ")=" << HIGHPREC(chain.zeta[n]) << std::endl;
    }
    return;
  }

  const auto bits = effective_lanczos_precision(P, Nmax);
  mpf_set_default_prec(bits);
  std::cout << "Using precision of " << bits << " bits." << std::endl;
  LanczosChecks checks;
  std::vector<double> xi, zeta;

  // Constants
  my_mpf mpZERO;

  // Temporary MP variables
  my_mpf temp, tempsq, sum;

  my_mpf mpxi;   // xi
  my_mpf xi2;    // xi^2
  my_mpf mpzeta; // zeta

  my_mpf xi_prev, xi2_prev; // values in previous iteration

  vmpf up(mMAX + 1);
  vmpf up_prev(mMAX + 1);
  vmpf up_prev2(mMAX + 1);

  vmpf um(mMAX + 1);
  vmpf um_prev(mMAX + 1);
  vmpf um_prev2(mMAX + 1);

  vmpf ep1(mMAX + 1);
  vmpf em1(mMAX + 1);

  vmpf ep2(mMAX + 1);
  vmpf em2(mMAX + 1);

  for (unsigned int m = 0; m <= mMAX; m++) {
    // Only real parameters are supported in this code [8.10.2009]
    const auto set = [](my_mpf &dest, const S &value) {
      if (!std::isfinite(std::real(value)) || !std::isfinite(std::imag(value)))
        throw std::invalid_argument("Lanczos: nonfinite star coefficient.");
      mpf_set_d(dest, real_part_with_check(value));
    };
    set(up_prev[m], coef.u0p(m, alpha));
    set(um_prev[m], coef.u0m(m, alpha));
    set(ep1[m], coef.ep(m, alpha));
    set(em1[m], coef.em(m, alpha));
    mpf_mul(ep2[m], ep1[m], ep1[m]);
    mpf_mul(em2[m], em1[m], em1[m]);
  }

  fix_norm(up_prev, um_prev, mMAX);
  checks.add(up_prev, um_prev);

  for (unsigned int n = 0; n <= Nmax; n++) {
    // Calculate zeta_n, xi2_n and xi_n
    mpf_set(mpzeta, mpZERO);
    mpf_set(xi2, mpZERO);
    for (unsigned int m = 0; m <= mMAX; m++) {
      // up_prev = u^+_{n,m}
      mpf_mul(tempsq, up_prev[m], up_prev[m]);
      mpf_mul(temp, tempsq, ep2[m]);
      mpf_add(xi2, xi2, temp);
      mpf_mul(temp, tempsq, ep1[m]);
      mpf_add(mpzeta, mpzeta, temp);

      // um_prev = u^-_{n,m}
      mpf_mul(tempsq, um_prev[m], um_prev[m]);
      mpf_mul(temp, tempsq, em2[m]);
      mpf_add(xi2, xi2, temp);
      mpf_mul(temp, tempsq, em1[m]);
      mpf_sub(mpzeta, mpzeta, temp);
    }

    // subtract xi^2_{n-1}
    mpf_sub(xi2, xi2, xi2_prev);

    // subtract zeta^2_n
    mpf_mul(tempsq, mpzeta, mpzeta);
    mpf_sub(xi2, xi2, tempsq);

    if (mpf_cmp_d(xi2, 0.) <= 0) lanczos_error(n, "non-positive squared hopping");
    mpf_sqrt(mpxi, xi2);

    // compute u_{n+1,m}, v_{n+1,m}
    for (unsigned int m = 0; m <= mMAX; m++) {
      // zeta=zeta_n
      mpf_sub(temp, ep1[m], mpzeta);
      // up_prev[m]=u_{n,m}
      mpf_mul(up[m], temp, up_prev[m]);

      // xi_prev=xi_{n-1}, up_prev2=u_{n-1,m}
      mpf_mul(temp, xi_prev, up_prev2[m]);
      mpf_sub(up[m], up[m], temp);

      // xi=xi_n
      mpf_div(up[m], up[m], mpxi);

      mpf_neg(temp, em1[m]);
      mpf_sub(temp, temp, mpzeta);
      mpf_mul(um[m], temp, um_prev[m]);
      mpf_mul(temp, xi_prev, um_prev2[m]);
      mpf_sub(um[m], um[m], temp);
      mpf_div(um[m], um[m], mpxi);
    }

    fix_norm(up, um, mMAX, n);
    checks.add(up, um);

    // Recalculate xi, xi2
    mpf_set(sum, mpZERO);
    for (unsigned int m = 0; m <= mMAX; m++) {
      mpf_mul(temp, up[m], up_prev[m]);
      mpf_mul(temp, temp, ep1[m]);
      mpf_add(sum, sum, temp);
      mpf_mul(temp, um[m], um_prev[m]);
      mpf_mul(temp, temp, em1[m]);
      mpf_sub(sum, sum, temp);
    }
    mpf_set(mpxi, sum);
    mpf_mul(xi2, mpxi, mpxi);

    // Save results
    double dxi       = mpf_get_d(mpxi);
    double dzeta     = mpf_get_d(mpzeta);
    double coef_xi   = dxi * P.bandrescale;
    double coef_zeta = dzeta * P.bandrescale;
    check_lanczos_coefficients(n, dxi, dzeta, coef_xi, coef_zeta);

    xi.push_back(coef_xi);
    zeta.push_back(coef_zeta);

    std::cout << "  xi(" << n << ")=" << HIGHPREC(dxi) << std::endl;
    std::cout << "zeta(" << n << ")=" << HIGHPREC(dzeta) << std::endl;

    // Store results from previous iteration
    mpf_set(xi_prev, mpxi);
    mpf_set(xi2_prev, xi2);

    for (unsigned int m = 0; m <= mMAX; m++) {
      mpf_set(um_prev2[m], um_prev[m]);
      mpf_set(up_prev2[m], up_prev[m]);
      mpf_set(um_prev[m], um[m]);
      mpf_set(up_prev[m], up[m]);
    }
  }
  for (size_t n = 0; n < xi.size(); ++n) {
    coef.xi.set(n, alpha, xi[n]);
    coef.zeta.set(n, alpha, zeta[n]);
  }
}

} // namespace

#endif // _tridiag_hpp_
