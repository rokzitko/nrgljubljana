#include <string>
#include <sstream>
#include <cmath>
#include <complex>
#include <vector>
#include <gtest/gtest.h>

#include "test_common.hpp"
#include <params.hpp>
#include <diag.hpp>

using namespace NRG;

TEST(Diag, diagonalise) { // NOLINT
  Params P;
  auto DP = DiagParams(P, 0.5);
}

TEST(Diag, copy_val) {
  const std::vector<double> s { 1.0, 2.0, 3.0 };
  std::vector<double> d;
  copy_val(s, d, s.size());
  EXPECT_EQ(d.size(), 3);
  EXPECT_DOUBLE_EQ(d[0], 1.0);
  EXPECT_DOUBLE_EQ(d[1], 2.0);
  EXPECT_DOUBLE_EQ(d[2], 3.0);
}

TEST(Diag, copy_val_M) {
  const std::vector<double> s { 1.0, 2.0, 3.0 };
  std::vector<double> d;
  copy_val(s, d, 2);
  EXPECT_EQ(d.size(), 2);
  EXPECT_DOUBLE_EQ(d[0], 1.0);
  EXPECT_DOUBLE_EQ(d[1], 2.0);
}

TEST(Diag, copy_vec) {
  const std::vector<double> m { 1.0, 2.0, 3.0, 4.0 };
  Matrix_traits<double> vec;
  copy_vec(data(m), vec, 2, 2);
  EXPECT_EQ(size1(vec), 2);
  EXPECT_EQ(size2(vec), 2);
  EXPECT_DOUBLE_EQ(vec(0,0), 1.0);
  EXPECT_DOUBLE_EQ(vec(0,1), 2.0);
  EXPECT_DOUBLE_EQ(vec(1,0), 3.0);
  EXPECT_DOUBLE_EQ(vec(1,1), 4.0);
}

TEST(Diag, copy_results) {
  const std::vector<double> val { 1.0, 2.0 };
  const std::vector<double> vec { 1.0, 0.0, 0.0, 1.0 };
  const auto res = copy_results<double>(val, data(vec), 'V', 2, 2);
  res.check_diag();
  EXPECT_EQ(res.getnrcomputed(), 2);
  EXPECT_EQ(res.getdim(), 2);
}

TEST(Diag, sort_eigenpairs_by_value) {
  std::vector<double> val { 3.0, 1.0, 2.0 };
  std::vector<double> vec { 30.0, 31.0, 10.0, 11.0, 20.0, 21.0 };
  sort_eigenpairs_by_value(val, data(vec), 'V', 2, 3);
  EXPECT_DOUBLE_EQ(val[0], 1.0);
  EXPECT_DOUBLE_EQ(val[1], 2.0);
  EXPECT_DOUBLE_EQ(val[2], 3.0);
  EXPECT_DOUBLE_EQ(vec[0], 10.0);
  EXPECT_DOUBLE_EQ(vec[1], 11.0);
  EXPECT_DOUBLE_EQ(vec[2], 20.0);
  EXPECT_DOUBLE_EQ(vec[3], 21.0);
  EXPECT_DOUBLE_EQ(vec[4], 30.0);
  EXPECT_DOUBLE_EQ(vec[5], 31.0);
}

TEST(Diag, check_is_matrix_upper) {
  Matrix_traits<double> m(2,2);
  m(0,0) = m(0,1) = m(1,1) = 1.0;
  m(1,0) = 0.0;
  EXPECT_TRUE(is_square(m));
  EXPECT_TRUE(is_matrix_upper(m));
}

const double sq2 = 1.0/std::sqrt(2.0);

TEST(Diag, dsyev) {
  {
    Matrix_traits<double> m(2,2); // Sigma_Z
    m(0,0) = -1.0; m(1,1) = +1.0;
    m(1,0) = m(0,1) = 0.0;
    const auto res = diagonalise_dsyev(m);
    EXPECT_EQ(res.getnrcomputed(), 2);
    EXPECT_EQ(res.getdim(), 2);
    EXPECT_DOUBLE_EQ(res.val[0], -1.0);
    EXPECT_DOUBLE_EQ(res.val[1], +1.0);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(0,0)), 1.0);
    EXPECT_DOUBLE_EQ(res.vec(0,1), 0.0);
    EXPECT_DOUBLE_EQ(res.vec(1,0), 0.0);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(1,1)), 1.0);
  }
  {
    Matrix_traits<double> m(2,2); // Sigma_X
    m(0,0) = m(1,1) = m(1,0) = 0.0;
    m(0,1) = 1.0;
    const auto res = diagonalise_dsyev(m);
    EXPECT_EQ(res.getnrcomputed(), 2);
    EXPECT_EQ(res.getdim(), 2);
    EXPECT_DOUBLE_EQ(res.val[0], -1.0);
    EXPECT_DOUBLE_EQ(res.val[1], +1.0);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(0,0)), sq2);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(0,1)), sq2);
    EXPECT_DOUBLE_EQ(res.vec(0,0)*res.vec(0,1), -0.5);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(1,0)), sq2);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(1,1)), sq2);
    EXPECT_DOUBLE_EQ(res.vec(1,0)*res.vec(1,1), +0.5);
  }
}

// Partial diagonalisation: at least the fraction diagratio and at least 'minimum' eigenpairs; the eigenvalue pass
// returns all eigenvalues and no eigenvector matrix (see DiagParams).
TEST(Diag, partial_minimum_and_values_only) {
  const auto make = [] {
    Matrix_traits<double> m = Matrix_traits<double>::Zero(10, 10);
    for (size_t i = 0; i < 10; i++) {
      m(i, i) = double(i) * 0.37 - 1.0;
      if (i + 1 < 10) m(i, i + 1) = 0.1 * double(i + 1); // upper triangle
    }
    return m;
  };
  Params P;
  P.diag = "dsyevr";
  auto DP = DiagParams(P, 0.2);
  EXPECT_TRUE(DP.partial());
  {
    auto m = make();
    EXPECT_EQ(diagonalise(m, DP, -1).getnrcomputed(), 2u); // ceil(0.2*10)
  }
  {
    auto m = make();
    EXPECT_EQ(diagonalise(m, DP, -1, 1).getnrcomputed(), 2u); // minimum below the fraction
  }
  {
    auto m = make();
    const auto res = diagonalise(m, DP, -1, 7);
    EXPECT_EQ(res.getnrcomputed(), 7u);
    EXPECT_EQ(res.getdim(), 10u);
  }
  auto all = make();
  const auto full = diagonalise_dsyevd(all);
  auto values_DP = DP;
  values_DP.values_only = true;
  auto m = make();
  const auto values = diagonalise(m, values_DP, -1);
  ASSERT_EQ(values.val.size(), 10u);
  EXPECT_EQ(values.vec.size(), 0);
  for (size_t i = 0; i < 10; i++) EXPECT_NEAR(values.val[i], full.val[i], 1e-12);
  EXPECT_FALSE(DiagParams(P, 1.0).partial());
}

TEST(Diag, dsyevr) {
  {
    Matrix_traits<double> m(2,2); // Sigma_Z
    m(0,0) = -1.0; m(1,1) = +1.0;
    m(1,0) = m(0,1) = 0.0;
    const auto res = diagonalise_dsyevr(m);
    EXPECT_EQ(res.getnrcomputed(), 2);
    EXPECT_EQ(res.getdim(), 2);
    EXPECT_DOUBLE_EQ(res.val[0], -1.0);
    EXPECT_DOUBLE_EQ(res.val[1], +1.0);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(0,0)), 1.0);
    EXPECT_DOUBLE_EQ(res.vec(0,1), 0.0);
    EXPECT_DOUBLE_EQ(res.vec(1,0), 0.0);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(1,1)), 1.0);
  }
  {
    Matrix_traits<double> m(2,2); // Sigma_X
    m(0,0) = m(1,1) = m(1,0) = 0.0;
    m(0,1) = 1.0;
    const auto res = diagonalise_dsyevr(m);
    EXPECT_EQ(res.getnrcomputed(), 2);
    EXPECT_EQ(res.getdim(), 2);
    EXPECT_DOUBLE_EQ(res.val[0], -1.0);
    EXPECT_DOUBLE_EQ(res.val[1], +1.0);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(0,0)), sq2);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(0,1)), sq2);
    EXPECT_DOUBLE_EQ(res.vec(0,0)*res.vec(0,1), -0.5);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(1,0)), sq2);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(1,1)), sq2);
    EXPECT_DOUBLE_EQ(res.vec(1,0)*res.vec(1,1), +0.5);
  }
}

TEST(Diag, dsyevd) {
  {
    Matrix_traits<double> m(2,2); // Sigma_Z
    m(0,0) = -1.0; m(1,1) = +1.0;
    m(1,0) = m(0,1) = 0.0;
    const auto res = diagonalise_dsyevd(m);
    EXPECT_EQ(res.getnrcomputed(), 2);
    EXPECT_EQ(res.getdim(), 2);
    EXPECT_DOUBLE_EQ(res.val[0], -1.0);
    EXPECT_DOUBLE_EQ(res.val[1], +1.0);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(0,0)), 1.0);
    EXPECT_DOUBLE_EQ(res.vec(0,1), 0.0);
    EXPECT_DOUBLE_EQ(res.vec(1,0), 0.0);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(1,1)), 1.0);
  }
  {
    Matrix_traits<double> m(2,2); // Sigma_X
    m(0,0) = m(1,1) = m(1,0) = 0.0;
    m(0,1) = 1.0;
    const auto res = diagonalise_dsyevd(m);
    EXPECT_EQ(res.getnrcomputed(), 2);
    EXPECT_EQ(res.getdim(), 2);
    EXPECT_DOUBLE_EQ(res.val[0], -1.0);
    EXPECT_DOUBLE_EQ(res.val[1], +1.0);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(0,0)), sq2);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(0,1)), sq2);
    EXPECT_DOUBLE_EQ(res.vec(0,0)*res.vec(0,1), -0.5);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(1,0)), sq2);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(1,1)), sq2);
    EXPECT_DOUBLE_EQ(res.vec(1,0)*res.vec(1,1), +0.5);
  }
}

// A convergence failure of the primary solver (simulated: it overwrites the matrix and throws) is recovered by the
// fallback, which must receive the original matrix. With the fallback disabled, the failure is reported.
TEST(Diag, convergence_fallback) {
  Matrix_traits<double> m(2,2); // Sigma_X, upper triangle
  m(0,0) = m(1,1) = m(1,0) = 0.0;
  m(0,1) = 1.0;
  const auto original = m;
  auto failing = [](Matrix_traits<double> &a) -> RawEigen<double> {
    a(0,0) = a(0,1) = a(1,0) = a(1,1) = 42.0; // LAPACK may overwrite its input before giving up
    throw lapack_convergence_error("dsyevd failed to converge. INFO=3.");
  };
  bool fallback_saw_original = false;
  auto fallback = [&](Matrix_traits<double> &a) {
    fallback_saw_original = a(0,0) == original(0,0) && a(0,1) == original(0,1) && a(1,1) == original(1,1);
    return diagonalise_dsyev(a);
  };
  {
    auto a = m;
    const auto res = diagonalise_with_fallback(a, true, "dsyev", failing, fallback);
    EXPECT_TRUE(fallback_saw_original);
    ASSERT_EQ(res.getnrcomputed(), 2);
    EXPECT_DOUBLE_EQ(res.val[0], -1.0);
    EXPECT_DOUBLE_EQ(res.val[1], +1.0);
  }
  {
    auto a = m;
    try {
      diagonalise_with_fallback(a, false, "dsyev", failing, fallback);
      FAIL() << "expected an exception";
    } catch (const std::runtime_error &e) {
      EXPECT_NE(std::string(e.what()).find("diag_fallback=false"), std::string::npos) << e.what();
    }
  }
  { // Invalid-argument errors (INFO < 0) and other exceptions are not caught by the fallback.
    auto a = m;
    auto invalid = [](Matrix_traits<double> &) -> RawEigen<double> { throw std::runtime_error("dsyevd failed. INFO=-4"); };
    EXPECT_THROW(diagonalise_with_fallback(a, true, "dsyev", invalid, fallback), std::runtime_error);
  }
  { // The default parameters enable the fallback.
    Params P;
    EXPECT_TRUE(DiagParams(P).diag_fallback);
  }
}

TEST(Diag, zheev) {
  {
    Matrix_traits<std::complex<double>> m(2,2); // Sigma_Z
    m(0,0) = -1.0; m(1,1) = +1.0;
    m(1,0) = m(0,1) = 0.0;
    const auto res = diagonalise_zheev(m);
    EXPECT_EQ(res.getnrcomputed(), 2);
    EXPECT_EQ(res.getdim(), 2);
    EXPECT_DOUBLE_EQ(res.val[0], -1.0);
    EXPECT_DOUBLE_EQ(res.val[1], +1.0);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(0,0)), 1.0);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(0,1)), 0.0);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(1,0)), 0.0);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(1,1)), 1.0);
  }
  {
    Matrix_traits<std::complex<double>> m(2,2); // Sigma_X
    m(0,0) = m(1,1) = m(1,0) = 0.0;
    m(0,1) = 1.0;
    const auto res = diagonalise_zheev(m);
    EXPECT_EQ(res.getnrcomputed(), 2);
    EXPECT_EQ(res.getdim(), 2);
    EXPECT_DOUBLE_EQ(res.val[0], -1.0);
    EXPECT_DOUBLE_EQ(res.val[1], +1.0);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(0,0)), sq2);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(0,1)), sq2);
    EXPECT_DOUBLE_EQ((res.vec(0,0)*res.vec(0,1)).real(), -0.5);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(1,0)), sq2);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(1,1)), sq2);
    EXPECT_DOUBLE_EQ((res.vec(1,0)*res.vec(1,1)).real(), +0.5);
  }
  {
    Matrix_traits<std::complex<double>> m(2,2); // Sigma_Y
    m(0,0) = m(1,1) = m(1,0) = 0.0;
    m(0,1) = std::complex<double>(0.0,1.0);
    const auto res = diagonalise_zheev(m);
    EXPECT_EQ(res.getnrcomputed(), 2);
    EXPECT_EQ(res.getdim(), 2);
    EXPECT_DOUBLE_EQ(res.val[0], -1.0);
    EXPECT_DOUBLE_EQ(res.val[1], +1.0);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(0,0)), sq2);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(0,1)), sq2);
    EXPECT_DOUBLE_EQ((res.vec(0,0)*res.vec(0,1)).imag(), -0.5);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(1,0)), sq2);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(1,1)), sq2);
    EXPECT_DOUBLE_EQ((res.vec(1,0)*res.vec(1,1)).imag(), +0.5);
  }
}

TEST(Diag, zheevd) {
  {
    Matrix_traits<std::complex<double>> m(2,2); // Sigma_Z
    m(0,0) = -1.0; m(1,1) = +1.0;
    m(1,0) = m(0,1) = 0.0;
    const auto res = diagonalise_zheevd(m);
    EXPECT_EQ(res.getnrcomputed(), 2);
    EXPECT_EQ(res.getdim(), 2);
    EXPECT_DOUBLE_EQ(res.val[0], -1.0);
    EXPECT_DOUBLE_EQ(res.val[1], +1.0);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(0,0)), 1.0);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(0,1)), 0.0);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(1,0)), 0.0);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(1,1)), 1.0);
  }
  {
    Matrix_traits<std::complex<double>> m(2,2); // Sigma_X
    m(0,0) = m(1,1) = m(1,0) = 0.0;
    m(0,1) = 1.0;
    const auto res = diagonalise_zheevd(m);
    EXPECT_EQ(res.getnrcomputed(), 2);
    EXPECT_EQ(res.getdim(), 2);
    EXPECT_DOUBLE_EQ(res.val[0], -1.0);
    EXPECT_DOUBLE_EQ(res.val[1], +1.0);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(0,0)), sq2);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(0,1)), sq2);
    EXPECT_DOUBLE_EQ((res.vec(0,0)*res.vec(0,1)).real(), -0.5);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(1,0)), sq2);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(1,1)), sq2);
    EXPECT_DOUBLE_EQ((res.vec(1,0)*res.vec(1,1)).real(), +0.5);
  }
  {
    Matrix_traits<std::complex<double>> m(2,2); // Sigma_Y
    m(0,0) = m(1,1) = m(1,0) = 0.0;
    m(0,1) = std::complex<double>(0.0,1.0);
    const auto res = diagonalise_zheevd(m);
    EXPECT_EQ(res.getnrcomputed(), 2);
    EXPECT_EQ(res.getdim(), 2);
    EXPECT_DOUBLE_EQ(res.val[0], -1.0);
    EXPECT_DOUBLE_EQ(res.val[1], +1.0);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(0,0)), sq2);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(0,1)), sq2);
    EXPECT_DOUBLE_EQ((res.vec(0,0)*res.vec(0,1)).imag(), -0.5);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(1,0)), sq2);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(1,1)), sq2);
    EXPECT_DOUBLE_EQ((res.vec(1,0)*res.vec(1,1)).imag(), +0.5);
  }
}

TEST(Diag, zheevr) {
  {
    Matrix_traits<std::complex<double>> m(2,2); // Sigma_Z
    m(0,0) = -1.0; m(1,1) = +1.0;
    m(1,0) = m(0,1) = 0.0;
    const auto res = diagonalise_zheevr(m);
    EXPECT_EQ(res.getnrcomputed(), 2);
    EXPECT_EQ(res.getdim(), 2);
    EXPECT_DOUBLE_EQ(res.val[0], -1.0);
    EXPECT_DOUBLE_EQ(res.val[1], +1.0);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(0,0)), 1.0);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(0,1)), 0.0);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(1,0)), 0.0);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(1,1)), 1.0);
  }
  {
    Matrix_traits<std::complex<double>> m(2,2); // Sigma_X
    m(0,0) = m(1,1) = m(1,0) = 0.0;
    m(0,1) = 1.0;
    const auto res = diagonalise_zheevr(m);
    EXPECT_EQ(res.getnrcomputed(), 2);
    EXPECT_EQ(res.getdim(), 2);
    EXPECT_DOUBLE_EQ(res.val[0], -1.0);
    EXPECT_DOUBLE_EQ(res.val[1], +1.0);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(0,0)), sq2);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(0,1)), sq2);
    EXPECT_DOUBLE_EQ((res.vec(0,0)*res.vec(0,1)).real(), -0.5);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(1,0)), sq2);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(1,1)), sq2);
    EXPECT_DOUBLE_EQ((res.vec(1,0)*res.vec(1,1)).real(), +0.5);
  }
  {
    Matrix_traits<std::complex<double>> m(2,2); // Sigma_Y
    m(0,0) = m(1,1) = m(1,0) = 0.0;
    m(0,1) = std::complex<double>(0.0,1.0);
    const auto res = diagonalise_zheevr(m);
    EXPECT_EQ(res.getnrcomputed(), 2);
    EXPECT_EQ(res.getdim(), 2);
    EXPECT_DOUBLE_EQ(res.val[0], -1.0);
    EXPECT_DOUBLE_EQ(res.val[1], +1.0);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(0,0)), sq2);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(0,1)), sq2);
    EXPECT_DOUBLE_EQ((res.vec(0,0)*res.vec(0,1)).imag(), -0.5);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(1,0)), sq2);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(1,1)), sq2);
    EXPECT_DOUBLE_EQ((res.vec(1,0)*res.vec(1,1)).imag(), +0.5);
  }
}

#if NRG_ENABLE_CUDA
TEST(Diag, cuda_dsyevd) {
  if (cuda_available_device_count() == 0) GTEST_SKIP() << "No CUDA accelerator available";
  Matrix_traits<double> m(2,2); // Sigma_X
  m(0,0) = m(1,1) = m(1,0) = 0.0;
  m(0,1) = 1.0;
  const auto res = diagonalise_cuda_dsyevd(m);
  EXPECT_EQ(res.getnrcomputed(), 2);
  EXPECT_EQ(res.getdim(), 2);
  EXPECT_NEAR(res.val[0], -1.0, 1e-12);
  EXPECT_NEAR(res.val[1], +1.0, 1e-12);
  EXPECT_NEAR(std::abs(res.vec(0,0)), sq2, 1e-12);
  EXPECT_NEAR(std::abs(res.vec(0,1)), sq2, 1e-12);
  EXPECT_NEAR(res.vec(0,0)*res.vec(0,1), -0.5, 1e-12);
  EXPECT_NEAR(std::abs(res.vec(1,0)), sq2, 1e-12);
  EXPECT_NEAR(std::abs(res.vec(1,1)), sq2, 1e-12);
  EXPECT_NEAR(res.vec(1,0)*res.vec(1,1), +0.5, 1e-12);
}

TEST(Diag, cuda_zheevd) {
  if (cuda_available_device_count() == 0) GTEST_SKIP() << "No CUDA accelerator available";
  Matrix_traits<std::complex<double>> m(2,2); // Sigma_Y
  m(0,0) = m(1,1) = m(1,0) = 0.0;
  m(0,1) = std::complex<double>(0.0,1.0);
  const auto res = diagonalise_cuda_zheevd(m);
  EXPECT_EQ(res.getnrcomputed(), 2);
  EXPECT_EQ(res.getdim(), 2);
  EXPECT_LE(res.val[0], res.val[1]);
  EXPECT_NEAR(res.val[0], -1.0, 1e-12);
  EXPECT_NEAR(res.val[1], +1.0, 1e-12);
  EXPECT_NEAR(std::abs(res.vec(0,0)), sq2, 1e-12);
  EXPECT_NEAR(std::abs(res.vec(0,1)), sq2, 1e-12);
  EXPECT_NEAR((res.vec(0,0)*res.vec(0,1)).imag(), -0.5, 1e-12);
  EXPECT_NEAR(std::abs(res.vec(1,0)), sq2, 1e-12);
  EXPECT_NEAR(std::abs(res.vec(1,1)), sq2, 1e-12);
  EXPECT_NEAR((res.vec(1,0)*res.vec(1,1)).imag(), +0.5, 1e-12);
}
#endif

TEST(Diag, diagonalise_complex) {
  Params P;
  auto DP = DiagParams(P, 0.5);
  {
    Matrix_traits<std::complex<double>> m(2,2); // Sigma_Z
    m(0,0) = -1.0; m(1,1) = +1.0;
    m(1,0) = m(0,1) = 0.0;
    const auto res = diagonalise(m, DP, -1);
    EXPECT_EQ(res.getnrcomputed(), 2);
    EXPECT_EQ(res.getdim(), 2);
    EXPECT_DOUBLE_EQ(res.val[0], -1.0);
    EXPECT_DOUBLE_EQ(res.val[1], +1.0);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(0,0)), 1.0);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(0,1)), 0.0);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(1,0)), 0.0);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(1,1)), 1.0);
  }
  {
    Matrix_traits<std::complex<double>> m(2,2); // Sigma_X
    m(0,0) = m(1,1) = m(1,0) = 0.0;
    m(0,1) = 1.0;
    const auto res = diagonalise(m, DP, -1);
    EXPECT_EQ(res.getnrcomputed(), 2);
    EXPECT_EQ(res.getdim(), 2);
    EXPECT_DOUBLE_EQ(res.val[0], -1.0);
    EXPECT_DOUBLE_EQ(res.val[1], +1.0);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(0,0)), sq2);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(0,1)), sq2);
    EXPECT_DOUBLE_EQ((res.vec(0,0)*res.vec(0,1)).real(), -0.5);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(1,0)), sq2);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(1,1)), sq2);
    EXPECT_DOUBLE_EQ((res.vec(1,0)*res.vec(1,1)).real(), +0.5);
  }
  {
    Matrix_traits<std::complex<double>> m(2,2); // Sigma_Y
    m(0,0) = m(1,1) = m(1,0) = 0.0;
    m(0,1) = std::complex<double>(0.0,1.0);
    const auto res = diagonalise(m, DP, -1);
    EXPECT_EQ(res.getnrcomputed(), 2);
    EXPECT_EQ(res.getdim(), 2);
    EXPECT_DOUBLE_EQ(res.val[0], -1.0);
    EXPECT_DOUBLE_EQ(res.val[1], +1.0);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(0,0)), sq2);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(0,1)), sq2);
    EXPECT_DOUBLE_EQ((res.vec(0,0)*res.vec(0,1)).imag(), -0.5);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(1,0)), sq2);
    EXPECT_DOUBLE_EQ(std::abs(res.vec(1,1)), sq2);
    EXPECT_DOUBLE_EQ((res.vec(1,0)*res.vec(1,1)).imag(), +0.5);
  }
}

// LAPACK returns degenerate levels in ascending order only up to the rounding error.
TEST(Diag, copy_val_order) {
  const auto output = [](const std::vector<double> &values) {
    std::vector<double> copy;
    ::testing::internal::CaptureStdout();
    copy_val(values, copy, values.size());
    EXPECT_EQ(copy, values);
    return ::testing::internal::GetCapturedStdout();
  };
  EXPECT_EQ(output({}), "");
  EXPECT_EQ(output({-3.0, 0.1, 0.1, 7.0}), "");
  EXPECT_EQ(output({-3.0, 0.1, 0.1 - 1e-16, 7.0}), "");
  EXPECT_EQ(output({-1e-15, -1.2e-15, 7.0}), "");
  EXPECT_NE(output({-3.0, 0.1, 0.1 - 1e-12, 7.0}).find("not in ascending order"), std::string::npos);
  EXPECT_NE(output({2.0, 1.0}).find("not in ascending order"), std::string::npos);
}

TEST(Diag, routine_for_type) {
  for (const auto *diag : {"default", "dsyev", "dsyevd", "dsyevr"}) EXPECT_NO_THROW(validate_diagonalisation_routine<double>(diag));
  for (const auto *diag : {"default", "zheev", "zheevd", "zheevr"}) EXPECT_NO_THROW(validate_diagonalisation_routine<std::complex<double>>(diag));
  for (const auto *diag : {"zheev", "dsyevx", ""}) EXPECT_THROW(validate_diagonalisation_routine<double>(diag), std::invalid_argument);
  EXPECT_THROW(validate_diagonalisation_routine<std::complex<double>>("dsyev"), std::invalid_argument);
}

int main(int argc, char **argv) {
   ::testing::InitGoogleTest(&argc, argv);
   return RUN_ALL_TESTS(); // NOLINT
}
