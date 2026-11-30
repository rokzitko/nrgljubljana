#ifndef NRG_Z_STENCIL_HPP
#define NRG_Z_STENCIL_HPP

#include <cmath>
#include <stdexcept>

namespace NRG {

struct ZStencil {
  double first, second, weight_first, weight_second;

  ZStencil(double z, double first_, double second_) : first(first_), second(second_) {
    if (!(z > 0.0 && z <= 1.0 && first > 0.0 && first <= 1.0 && second > 0.0 && second <= 1.0) ||
        first == z || second == z || first == second)
      throw std::invalid_argument("Invalid z finite-difference stencil.");
    const auto a = first - z, b = second - z;
    weight_first = (-b / a) / (a - b);
    weight_second = (-a / b) / (b - a);
    if (!std::isfinite(weight_first) || !std::isfinite(weight_second))
      throw std::invalid_argument("Unrepresentable z finite-difference weights.");
  }

  [[nodiscard]] static ZStencil choose(double z, double step) {
    if (!(step > 0.0 && step <= 0.25)) throw std::invalid_argument("adaptive_dz must be in (0, 0.25].");
    if (z - step <= 0.0) return {z, z + step, z + 2.0 * step};
    if (z + step > 1.0) return {z, z - step, z - 2.0 * step};
    return {z, z - step, z + step};
  }

  [[nodiscard]] double derivative(double base, double at_first, double at_second) const {
    return weight_first * (at_first - base) + weight_second * (at_second - base);
  }
};

} // namespace NRG

#endif
