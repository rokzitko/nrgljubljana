#ifndef NRG_INSTANTIATE_SP2K_BAND_HPP
#define NRG_INSTANTIATE_SP2K_BAND_HPP

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

#include "../common/tabulated.hpp"
#include "nrgchain.hpp"

namespace NRG::Tools {

// Normalized positive-branch cumulative W(e)=e^p, e=|omega|/D, p=1+r.
// The Z representative satisfies W(E(x)) = integral_x^{x+1} W(eps(y)) dy.
inline NrgChain::StarData powerlaw_star(double r, double lambda, double z, unsigned mmax, bool yoshida) {
  if (!std::isfinite(r) || r <= -1.) throw std::invalid_argument("powerlaw requires a finite exponent > -1");
  const double p = 1. + r;
  const double log_lambda = std::log(lambda);
  const double retained = -std::expm1(-p * log_lambda * (mmax + z));
  std::cout << "# Power-law exponent " << r << ", retained DOS weight " << retained << '\n';
  NrgChain::StarData star;
  for (unsigned m = 0; m <= mmax; ++m) {
    const double width = m == 0 ? z : 1.;
    const double log_upper = m == 0 ? 0. : -(m - 1 + z) * log_lambda;
    const double s = p * width * log_lambda;
    const double mass_fraction = -std::expm1(-s);
    const double amplitude = std::exp(0.5 * p * log_upper) * std::sqrt(mass_fraction / (2. * retained));
    double energy;
    if (yoshida) {
      // First moment divided by the mass of this interval.
      energy = std::exp(log_upper) * (p / (p + 1.)) * (-std::expm1(-(p + 1.) * width * log_lambda) / mass_fraction);
    } else {
      // The first integration interval spends 1-z at the upper band edge.
      double log_mean;
      if (s < 1e-4) {
        const double mean_minus_one = s * (-0.5 + s * (1./6 - s/24));
        log_mean = std::log1p(width * mean_minus_one);
      } else {
        log_mean = std::log((1. - width) + width * (mass_fraction / s));
      }
      energy = std::exp(log_upper + log_mean / p);
    }
    if (!(energy > 0. && std::isfinite(energy) && amplitude > 0. && std::isfinite(amplitude)))
      throw std::invalid_argument("Power-law star outside floating-point range at shell " + std::to_string(m));
    star.ep.push_back(energy);
    star.u0p.push_back(amplitude);
  }
  star.em = star.ep;
  star.u0m = star.u0p;
  return star;
}

inline void validate_sp2k_asymode(const std::filesystem::path &dos, const std::filesystem::path &solpath) {
  const auto read = [](const std::filesystem::path &path) {
    std::ifstream input(path);
    if (!input) throw std::invalid_argument("Cannot open " + path.string());
    return read_strict_pairs(input, path.string());
  };
  auto rows = read(dos);
  std::sort(rows.begin(), rows.end());
  for (size_t i = 0; i < rows.size(); ++i) {
    const auto [x, rho] = rows[i];
    const auto [mirror, density] = rows[rows.size() - 1 - i];
    if (rho < 0. || x != -mirror || rho != density || (i && x == rows[i-1].first))
      throw std::invalid_argument("SP2K requires nonnegative DOS samples on a mirrored grid with rho(-w)=rho(w)");
  }
  if (read(solpath / "FSOL.dat") != read(solpath / "FSOLNEG.dat"))
    throw std::invalid_argument("SP2K requires identical positive and negative representative-energy tables");
}

} // namespace NRG::Tools

#endif
