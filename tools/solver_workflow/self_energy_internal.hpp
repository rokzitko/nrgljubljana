#ifndef NRG_SELF_ENERGY_INTERNAL_HPP
#define NRG_SELF_ENERGY_INTERNAL_HPP

#include <nrgljubljana/solver_self_energy.hpp>
#include <Eigen/Core>
#include <stdexcept>

namespace NRG::Workflow::detail {

using Complex = std::complex<double>;
using Matrix = Eigen::Matrix<Complex, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

inline auto matrix(std::span<const Complex> values, std::size_t n) {
  if (!n || n > values.size() / n || values.size() != n * n) throw std::invalid_argument("Wrong self-energy matrix size.");
  Eigen::Map<const Matrix> m(values.data(), n, n);
  if (!m.allFinite()) throw std::invalid_argument("Nonfinite self-energy matrix.");
  return m;
}

inline FdmMatrix flatten(const Matrix &m) {
  if (!m.allFinite()) throw std::runtime_error("Nonfinite self-energy result.");
  return {m.data(), m.data() + m.size()};
}

// Eigen's complex isZero(0) squares the entries and can underflow.
inline bool empty_weight(const auto &m) { return (m.array() == Complex{}).all(); }

void thermal_convolution(NRG::Numerics::Table &, double, std::size_t);
CorrelatorSpectrum pooled(std::span<const CorrelatorSpectrum>);

} // namespace NRG::Workflow::detail
#endif
