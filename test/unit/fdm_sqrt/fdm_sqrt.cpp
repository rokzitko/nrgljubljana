#include <gtest/gtest.h>
#include "fdm_sqrt.hpp"

TEST(FdmSqrt, PrincipalRoot) {
  using namespace NRG;
  EigenMatrix<double> d = EigenMatrix<double>::Zero(3,3);
  d(0,0) = 0.25;
  d(2,2) = 0.0625;
  EXPECT_EQ(detail::fdm_density_root(d), d.cwiseSqrt());
  EigenMatrix<std::complex<double>> a(3,2);
  a << 0.25, std::complex<double>(0.,0.3), 0.3, -0.07, std::complex<double>(0.12,-0.1), 0.17;
  const EigenMatrix<std::complex<double>> rho = a*a.adjoint();
  const auto root = detail::fdm_density_root(rho);
  EXPECT_LT((root*root-rho).norm(), 1.e-14);
  EXPECT_LT((root-root.adjoint()).norm(), 1.e-14);
  EXPECT_GE(root.selfadjointView<Eigen::Lower>().eigenvalues().minCoeff(), -1.e-14);
  EXPECT_EQ(detail::fdm_density_root(EigenMatrix<double>{}).size(), 0);
  d(0,1) = .01;
  EXPECT_THROW(detail::fdm_density_root(d), std::runtime_error);
  d(0,1) = 0.;
  d(1,1) = -0.01;
  EXPECT_THROW(detail::fdm_density_root(d), std::runtime_error);
}
