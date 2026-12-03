#ifndef NRGLJUBLJANA_INIT_SPIN_KET_HPP
#define NRGLJUBLJANA_INIT_SPIN_KET_HPP

#include <Eigen/Core>
#include <boost/range/irange.hpp>

#include <cmath>
#include <complex>

namespace NRG::Initializer {

enum class SpinComponent { identity, x, y, z, raising, lowering };

// Rows and columns run from m=j down to m=-j, as in SNEG.
inline ::Eigen::MatrixXcd spin_matrix(const int two_j, const SpinComponent component) {
  const auto size = two_j + 1;
  if (component == SpinComponent::identity) return ::Eigen::MatrixXcd::Identity(size, size);
  ::Eigen::MatrixXcd matrix = ::Eigen::MatrixXcd::Zero(size, size);
  if (component == SpinComponent::z) {
    for (const auto i : boost::irange(0, size)) matrix(i, i) = 0.5 * two_j - i;
    return matrix;
  }
  for (const auto i : boost::irange(1, size)) matrix(i - 1, i) = std::sqrt(static_cast<double>(i) * (size - i));
  switch (component) {
    case SpinComponent::x: return (matrix + matrix.adjoint()) * 0.5;
    case SpinComponent::y: return (matrix - matrix.adjoint()) * std::complex<double>(0.0, -0.5);
    case SpinComponent::lowering: return matrix.adjoint();
    default: return matrix;
  }
}

} // namespace NRG::Initializer

#endif
