#ifndef _tools_common_star_length_hpp_
#define _tools_common_star_length_hpp_

#include <algorithm>
#include <cmath>
#include <iostream>
#include <sstream>
#include <string>

namespace NRG::Tools {

// Default index of the last interval of the star. The minimum of 80 is that of the initializers. With a hard gap the
// tables of representative energies must cover all intervals, and an interval must be wider than the rounding error.
inline constexpr unsigned default_star_length(const unsigned Nmax, const bool finite_gap) {
  return finite_gap ? 2 * Nmax : std::max(80U, 2 * Nmax);
}

inline constexpr const char *default_star_length_rule(const bool finite_gap) { return finite_gap ? "2*Nmax" : "max(80,2*Nmax)"; }

// Relative error of the last hopping coefficient of a Wilson chain with Nmax sites after the first one, tridiagonalized
// from a star with the intervals 0..mMAX on each side of the Fermi level. The energies omitted from the star are of the
// order of Lambda^-mMAX, the last hopping of the order of Lambda^(-Nmax/2). The estimate agrees within a factor of five with
// the error found for a flat band and 1.5 <= Lambda <= 5. It does not apply to a band with a gap.
inline double star_length_error(const double Lambda, const unsigned Nmax, const unsigned mMAX) {
  return std::pow(Lambda, 0.5 * Nmax - mMAX - 2.0);
}

// A warning and not an error, because a chain with all levels of a short star is exact for this star, which is used for
// comparisons with other solutions of the same finite system.
inline void check_star_length(const double Lambda, const unsigned Nmax, const unsigned mMAX, std::ostream &warnings = std::cerr) {
  constexpr double acceptable = 1e-4, recommended = 1e-6;
  const auto error = star_length_error(Lambda, Nmax, mMAX);
  if (!(error > acceptable)) return;
  const auto sufficient = static_cast<unsigned>(std::ceil(0.5 * Nmax - 2.0 - std::log(recommended) / std::log(Lambda)));
  std::ostringstream message;
  message.precision(1);
  message << "mMAX=" << mMAX << (2 * mMAX <= Nmax ? " is too small" : " is small") << " for Nmax=" << Nmax << ": the relative error of the last hopping coefficients is of the order of " << std::scientific << error
          << ". Use mMAX>=" << sufficient << " for an error of 1e-6.";
  warnings << "WARNING: " << message.str() << std::endl;
}

} // namespace NRG::Tools

#endif
