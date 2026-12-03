#include "dmft.hpp"
#include "evaluator.hpp"

#include <boost/math/quadrature/gauss_kronrod.hpp>
#include <boost/math/tools/roots.hpp>
#include <boost/range/irange.hpp>

#include <algorithm>
#include <cmath>
#include <numbers>
#include <numeric>
#include <stdexcept>

namespace NRG::Initializer {
namespace {

namespace WL = Wolfram;

bool defines_value(const WL::Expression &expr) {
  return expr.is_call("Set", 2) || expr.is_call("SetDelayed", 2) || std::ranges::any_of(expr.parts, defines_value);
}

template <typename Function>
double integrate_shell(Function integrand, const WL::Location &location) {
  double error = 0.0;
  const auto integral = boost::math::quadrature::gauss_kronrod<double, 31>::integrate(integrand, 0.0, 1.0, 18, 1e-12, &error);
  if (!std::isfinite(integral) || !std::isfinite(error) || error > 1e-9 * integral)
    location.fail("Could not integrate the hybridization shell to the required accuracy");
  return integral;
}

} // namespace

DmftStar discretize_dmft_star(const WL::Expression &gamma, const std::size_t channel, const double lambda,
                             const double z, const unsigned mmax, const double checksum_tolerance,
                             const Tools::NrgChain::FlatBandDiscretization scheme) {
  if (defines_value(gamma)) gamma.location.fail("Expected a scalar hybridization expression without assignments");
  if (!(std::isfinite(lambda) && lambda > 1.0 && z > 0.0 && z <= 1.0))
    throw std::invalid_argument("DMFT discretization requires finite Lambda > 1 and 0 < z <= 1");

  WL::Evaluator evaluator;
  evaluator.bind("ch", WL::Exact(channel));
  const auto density = [&](const double energy) {
    evaluator.bind("eps", energy);
    const auto value = WL::real(evaluator.evaluate(gamma), gamma.location);
    if (value < 0.0) gamma.location.fail("DMFT hybridization must be nonnegative throughout the band");
    return value;
  };
  static_cast<void>(density(-1.0));
  static_cast<void>(density(1.0));

  DmftStar result{};
  long double retained = 0.0;
  long double tail = 0.0;
  const auto branch = [&](const double sign, std::vector<double> &energies, std::vector<double> &amplitudes) {
    double upper = 1.0;
    for (const auto m : boost::irange(0u, mmax + 1)) {
      const auto lower = std::pow(lambda, -z - m);
      if (!(lower > 0.0 && lower < upper))
        throw std::invalid_argument("Unrepresentable DMFT shell; check Lambda, z, and mMAX");
      // This substitution smooths a square-root edge at the upper end of either branch.
      const auto energy = [lower, upper](const double t) { return std::lerp(upper, lower, t * t); };
      const auto integrand = [&](const double t) { return 2.0 * t * density(sign * energy(t)); };
      const auto weight = integrate_shell(integrand, gamma.location);
      const auto mass = static_cast<long double>(upper - lower) * weight;
      retained += mass;
      amplitudes.push_back(std::sqrt(weight));
      if (weight == 0.0) {
        energies.push_back(std::midpoint(lower, upper));
      } else {
        const bool campo = scheme == Tools::NrgChain::FlatBandDiscretization::C;
        const auto moment = integrate_shell([&](const double t) {
          const auto ratio = energy(t) / upper;
          return (campo ? 1.0 / ratio : ratio) * integrand(t);
        }, gamma.location);
        energies.push_back(upper * (campo ? weight / moment : moment / weight));
      }
      upper = lower;
    }
    // Include the omitted low-energy mass in the checksum. Integrating between
    // shell edges keeps jumps at those edges out of the quadrature intervals.
    tail += static_cast<long double>(upper) * integrate_shell([&](const double t) { return density(sign * upper * t); }, gamma.location);
  };
  branch(1.0, result.star.ep, result.star.u0p);
  branch(-1.0, result.star.em, result.star.u0m);

  result.theta = static_cast<double>(retained + tail);
  if (!(std::isfinite(result.theta) && result.theta > 0.0))
    gamma.location.fail("Integrated DMFT hybridization weight must be positive and finite");
  if (!(retained > 0.0) || tail / (retained + tail) > checksum_tolerance)
    gamma.location.fail("DMFT discretization checksum failed; check mMAX and [dmft] discchecksum");
  const auto normalization = static_cast<double>(std::sqrt(retained));
  for (auto *amplitudes : {&result.star.u0p, &result.star.u0m}) {
    double upper = 1.0;
    for (const auto m : boost::irange(0u, mmax + 1)) {
      const auto lower = std::pow(lambda, -z - m);
      auto &root_weight = (*amplitudes)[m];
      const auto amplitude = (std::sqrt(upper - lower) / normalization) * root_weight;
      if (root_weight > 0.0 && amplitude == 0.0) gamma.location.fail("DMFT shell amplitude underflows machine arithmetic");
      root_weight = amplitude;
      upper = lower;
    }
  }
  return result;
}

void set_cosine_z_poles(Tools::NrgChain::StarData &star, const double lambda, const double z, const WL::Location &location) {
  constexpr auto normalization = std::numbers::pi_v<double> / 2.0;
  constexpr double regularizer = 1e-5;
  const auto log_lambda = std::log(lambda);
  for (const auto m : boost::irange(std::size_t{0}, star.ep.size())) {
    const auto x = 1.0 + static_cast<double>(m) + z;
    const auto plateau = std::max(0.0, 2.0 - x);
    const auto upper = std::exp(-log_lambda * std::max(0.0, x - 2.0));
    const auto width = 1.0 - plateau;
    // Scale both masses by the same factor to retain accuracy in the small-energy tail.
    const auto scale = std::min(1.0, 2.0 * upper);
    const auto primitive = [scale](const double ratio) {
      const auto energy = ratio * scale;
      const auto asin_over_energy = energy == 0.0 ? 1.0 : std::asin(energy) / energy;
      return ratio * (asin_over_energy + std::sqrt((1.0 - energy) * (1.0 + energy))) / 2.0;
    };
    // The integrated Z equation equates the regularized mass up to the pole
    // with the average unregularized mass up to e(t) over t in [x, x+1].
    const auto mass = plateau / 2.0 + width * integrate_shell([&](const double t) {
      return primitive((upper / scale) * std::exp(-log_lambda * width * t)) / normalization;
    }, location);
    const auto residual = [&](const double ratio) {
      return (primitive(ratio) + regularizer * ratio) / (normalization + 2.0 * regularizer) - mass;
    };
    const auto [low, high] = boost::math::tools::bisect(residual, 0.0, 1.0, boost::math::tools::eps_tolerance<double>(48));
    star.ep[m] = scale * std::midpoint(low, high);
  }
  star.em = star.ep;
}

} // namespace NRG::Initializer
