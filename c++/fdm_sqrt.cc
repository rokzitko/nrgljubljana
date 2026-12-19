#include "fdm_sqrt.hpp"
#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace NRG::detail {

template<scalar S> EigenMatrix<S> fdm_density_root(const EigenMatrix<S> &rho) {
  if (rho.rows() != rho.cols() || !rho.allFinite()) throw std::runtime_error("Invalid FDM density block.");
  if (!rho.rows()) return {};
  // Successive partial traces project larger blocks into weakly populated
  // sectors. Their absolute roundoff scale is set by the parent density
  // (total trace <= 1), even for a nearly empty child block.
  const double tol = 64 * std::numeric_limits<double>::epsilon() * std::max(1., rho.rows() * rho.cwiseAbs().maxCoeff());
  const auto error = (rho - rho.adjoint()).cwiseAbs().maxCoeff();
  if (error > tol) {
    std::ostringstream message;
    message << "Non-Hermitian FDM density block: dimension=" << rho.rows() << " defect=" << error << " tolerance=" << tol;
    throw std::runtime_error(message.str());
  }
  ::Eigen::SelfAdjointEigenSolver<EigenMatrix<S>> eig((rho + rho.adjoint()) * 0.5);
  if (eig.info() != ::Eigen::Success || eig.eigenvalues().minCoeff() < -tol)
    throw std::runtime_error("Cannot form the positive square root of the FDM density block.");
  const auto &v = eig.eigenvectors();
  return v * eig.eigenvalues().cwiseMax(0.).cwiseSqrt().asDiagonal() * v.adjoint();
}

template EigenMatrix<double> fdm_density_root(const EigenMatrix<double> &);
template EigenMatrix<std::complex<double>> fdm_density_root(const EigenMatrix<std::complex<double>> &);

} // namespace NRG::detail
