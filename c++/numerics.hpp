// numerics.h - Miscelaneous numerical routines
// Copyright (C) 2005-2026 Rok Zitko

// This header should be included in all other headers where vector/matrix
// objects are manipulated.

#ifndef _numerics_hpp_
#define _numerics_hpp_

#include <algorithm>
#include <concepts>
#include <array>
#include <cassert>
#include <cmath>
#include <complex>
#include <cstddef>
#include <iomanip>
#include <vector>
#include <fstream>
#include <iostream>
#include <limits>
#include <ostream>
#include <string>
#include <utility>
#include <stdexcept>
#include <range/v3/all.hpp>
#include <boost/io/ios_state.hpp>
#include <boost/math/special_functions/sign.hpp>
#include <boost/range/irange.hpp>

#include "traits.hpp"

#include <Eigen/Dense>

#ifndef NRG_ENABLE_CUDA
#define NRG_ENABLE_CUDA 0
#endif

#if NRG_ENABLE_CUDA
#include <cuda_runtime.h>
#include <cublas_v2.h>
#include <cuComplex.h>
#endif

// Serialization support (used for storing to files and for MPI)
#include <boost/archive/binary_iarchive.hpp>
#include <boost/archive/binary_oarchive.hpp>
#include <boost/serialization/vector.hpp>
#include <boost/serialization/complex.hpp>

#include <fmt/format.h>

#include "portabil.hpp"
#include "misc.hpp"
#include "traits.hpp"
#include "blas_gemm.hpp"

namespace NRG {

template <typename T>
std::complex<T> operator*(const std::integral auto &a, const std::complex<T> &b)
{
  return std::complex<T>(a*b.real(), a*b.imag());
}

template <typename T>
std::complex<T> operator*(const std::complex<T> &b, const std::integral auto &a)
{
  return std::complex<T>(a*b.real(), a*b.imag());
}

template <typename T>
std::complex<T> operator/(const std::integral auto &a, const std::complex<T> &b)
{
  return a*(1.0/b);
}

template <typename T>
std::complex<T> operator-(const std::integral auto &a, const std::complex<T> &b)
{
  return std::complex<T>(a-b.real(), -b.imag());
}

template <typename T>
std::complex<T> operator-(const std::complex<T> &b, const std::integral auto &a)
{
  return std::complex<T>(b.real()-a, b.imag());
}

template <typename T>
std::complex<T> operator+(const std::integral auto &a, const std::complex<T> &b)
{
  return std::complex<T>(a+b.real(), b.imag());
}

template <typename T>
std::complex<T> operator+(const std::complex<T> &b, const std::integral auto &a)
{
  return std::complex<T>(b.real()+a, b.imag());
}

template<typename T>
auto reim(const std::complex<T> &z) {
  return std::array<T, 2>{z.real(), z.imag()};
}

template<typename U, typename V>
V sum2(const std::vector<std::pair<U,V>> &v) { // sum second elements of a vector of pairs
    return ranges::accumulate(v, V{}, {}, [](const auto el) { return el.second; });
}
 
[[nodiscard]] constexpr std::complex<double> conj_me(const std::complex<double> &z) { return std::conj(z); } // conjugation
[[nodiscard]] constexpr double conj_me(const double x) { return x; }    // no op

template<scalar S, typename Matrix = Matrix_traits<S>>
auto empty_matrix() { return Matrix(); }

// Accumulator abstraction: automatically initialized to 0, result checked for finiteness.
template <scalar T> class generic_bucket {
private:
  T value{};
public:
  generic_bucket() = default;
  // Can be constructured from a STL vector of pairs, by summing the second elements.
  template <scalar T1> 
  explicit generic_bucket(std::vector<std::pair<T1, T>> v) {
    for (const auto &i : v) value += i.second;
  }
  constexpr T operator+=(T x) { return value += x; }
  [[nodiscard]] constexpr operator T() const { return value; }
};
using bucket = generic_bucket<double>;

template <typename T>
constexpr bool is_odd(const T n) { return n & 1; } // must return bool
template <typename T>
constexpr bool is_even(const T n) { return !is_odd(n); } // must return bool

inline int my_fcmp(const double x, const double y, const double small_epsilon, const double rel_epsilon) {
  if (x == 0.0 && y == 0.0) return 0.0; // evidently equal
  if (std::abs(x) < small_epsilon && std::abs(y) < small_epsilon) return 0; // If both x and y are small, we ASSUME them to be equivalent
  if (std::abs(x-y) < rel_epsilon * (std::abs(x)+std::abs(y))) return 0;
  return boost::math::sign(x-y);
}

inline int my_fcmp(const double x, const double y, const double epsilon) { return my_fcmp(x, y, epsilon, epsilon); }

// Test if two numbers are equal to within numerical errors. (Use this for comparing values that are expected to be
// of order 1.)
inline auto num_equal(const double a, const double b, const double check_precision = 1.e-12) {
  return my_fcmp(a, b, check_precision) == 0;
}

inline auto num_equal(const std::complex<double> &a, const std::complex<double> &b, const double check_precision = 1.e-12) {
  return (my_fcmp(a.real(), b.real(), check_precision) == 0) && (my_fcmp(a.imag(), b.imag(), check_precision) == 0);
}

inline auto are_conjugate(const double a, const double b) { return num_equal(a, b); }

inline auto are_conjugate(const std::complex<double> &a, const std::complex<double> &b) { return num_equal(a.real(), b.real()) && num_equal(a.imag(), -b.imag()); }

template<matrix M> auto frobenius_norm(const M &m) { // Frobenius norm (without taking the final square root!)
  double sum{};
  for (auto i = 0; i < size1(m); i++)
    for (auto j = 0; j < size2(m); j++) sum += std::pow(std::abs(m(i, j)),2);
  return sum;
}

template<matrix M> bool is_square(const M &m) { return size1(m) == size2(m); }

// Is m upper triangular? In the lower triangle, all elements must be 0.
template<matrix M> auto is_matrix_upper(const M &m) {
  if (!is_square(m)) return false;
  for (auto i = 1; i < size1(m); i++)
    for (auto j = 0; j < i; j++) // j < i
      if (!num_equal(m(i, j), 0.0)) return false;
  return true;
}

// (-1)^n
constexpr auto psgn(const std::integral auto n) { return n % 2 == 0 ? 1.0 : -1.0; }

// Dump a matrix with full numerical precision. The columns are aligned for easier inspection. Expect large output!
template<matrix M> inline void dump_matrix(const M &m, std::ostream &F = std::cout,
                                           const int header_width = 7, const int column_width = 23) {
  boost::io::ios_base_all_saver ofs(F);
  F << std::setprecision(std::numeric_limits<double>::max_digits10);
  F << fmt::format("Matrix: {}x{}\n", size1(m), size2(m));
  for (auto r1 = 0; r1 < size1(m); r1++) {
    F << std::setw(header_width) << r1 << ":";
    for (auto r2 = 0; r2 < size2(m); r2++) F << std::setw(column_width) << m(r1, r2) << " ";
    F << std::endl;
  }
}

template<matrix M> inline void dump_diagonal_matrix(const M &m, const size_t max_nr, std::ostream &F = std::cout) {
  const size_t nr = (max_nr == 0 ? size1(m) : max_nr); // max_nr=0 => all!
  for (const auto r : range0(std::min(size1(m), nr))) F << m(r,r) << ' ';
  F << std::endl;
}

// Chop numerical noise
template <scalar T> constexpr T chop(const T x, const double xlimit = 1.e-8) { return std::abs(x) < xlimit ? 0.0 : x; }

// Powers, such as (-1)^n, appear in the coupling coefficients.
constexpr double Power(const double i, const double nn) { return std::pow(i, nn); }

   constexpr double Abs(const double x) { return std::abs(x); }

// Check if the value x is real [for complex number calculations].
constexpr auto is_real([[maybe_unused]] const double x) { return true; }
constexpr auto is_real(const std::complex<double> z, const double check_real_tolerance = 1e-8) {
  return std::abs(z.imag()) <= check_real_tolerance;
}

// Check if x is real and return the real part, i.e. x.real().
constexpr auto real_part_with_check(double x) { return x; }
constexpr auto real_part_with_check(std::complex<double> z) {
  if (!is_real(z)) std::cout << "Warning: expected real number, but got " << z << std::endl;
  return z.real();
}

template <matrix M> auto trace_real(const M &m) {
  assert(is_square(m));
  return ranges::accumulate(range0(size1(m)), 0.0, {}, [&m](const auto i){ return real_part_with_check(m(i, i)); });
}

inline auto csqrt(const std::complex<double> z) { return std::sqrt(z); } // sqrt() not constexpr for complex (C++17, but it is in C++26)

template<matrix R> // 2D matrix or matrix view
auto finite_size(const R &m) { return size1(m) && size2(m); }

// 'v' is any 1D range we can iterate over
template<typename R, matrix M>
auto trace_exp(R && v, const M &m, const double factor) { // Tr[exp(-factor*v) m]
  assert(v.size() == size1(m) && v.size() == size2(m));
  using std::exp;
  return ranges::accumulate(range0(v.size()), typename M::value_type{}, {}, [&v, &m, factor](const auto i){ return exp(-factor * v[i]) * m(i, i); });
}

// 'values' is any 1D range we can iterate over
template<typename R>
auto sum_of_exp(R && values, const double factor) // sum exp(-factor*x)
{
  using std::exp;
  return ranges::accumulate(values, 0.0, {}, [factor](const auto &x){ return exp(-factor*x); });
}      

template<matrix M>
auto trace_contract(const M &A, const M &B, const size_t range) // Tr[AB]
{
  typename M::value_type sum{};
  for (const auto i : range0(range))
       for (const auto j : range0(range))
      sum += A(i, j) * B(j, i);
  return sum;
}

} // namespace

#include "mult_backend.hpp"
#include "numerics_Eigen.hpp"
#include "numerics_CUDA.hpp"

namespace NRG {

// Backend named by a 'mult' string, after checking that CUDA is available if requested. The solver uses
// Params::mult_backend() instead and checks the CUDA request once at startup (nrg-general.hpp).
[[nodiscard]] inline MultBackend mult_backend(const std::string &mult) {
  if (mult == "blas") return MultBackend::blas;
  if (mult == "cuda") {
    validate_cuda_multiplication_request(mult);
    return MultBackend::cuda;
  }
  throw std::invalid_argument(fmt::format("Unsupported mult backend: {}", mult));
}

template<scalar S, Eigen_matrix EM, typename t_coef = coef_traits<S>>
void product(const MultBackend mult, EM &M, const t_coef factor, const EM &A, const EM &B) {
  if (mult == MultBackend::cuda)
    product_CUDA<S>(M, factor, A, B);
  else
    product_Eigen<S>(M, factor, A, B);
}

template<scalar S, Eigen_matrix EM, typename t_coef = coef_traits<S>>
void transform(const MultBackend mult, EM &M, const t_coef factor, const EM &A, const EM &O, const EM &B) {
  if (mult == MultBackend::cuda)
    transform_CUDA<S>(M, factor, A, O, B);
  else
    transform_Eigen<S>(M, factor, A, O, B);
}

template<scalar S, Eigen_matrix EM, Eigen_matrix U_type, typename t_coef = coef_traits<S>>
void rotate(const MultBackend mult, EM &M, const t_coef factor, const U_type &U, const EM &O) {
  if (mult == MultBackend::cuda)
    rotate_CUDA<S>(M, factor, U, O);
  else
    rotate<S>(M, factor, U, O);
}

template<scalar S, Eigen_matrix EM, typename t_coef = coef_traits<S>>
void product(const std::string &mult, EM &M, const t_coef factor, const EM &A, const EM &B) {
  product<S>(mult_backend(mult), M, factor, A, B);
}

template<scalar S, Eigen_matrix EM, typename t_coef = coef_traits<S>>
void transform(const std::string &mult, EM &M, const t_coef factor, const EM &A, const EM &O, const EM &B) {
  transform<S>(mult_backend(mult), M, factor, A, O, B);
}

template<scalar S, Eigen_matrix EM, Eigen_matrix U_type, typename t_coef = coef_traits<S>>
void rotate(const std::string &mult, EM &M, const t_coef factor, const U_type &U, const EM &O) {
  rotate<S>(mult_backend(mult), M, factor, U, O);
}

template<scalar S>
[[nodiscard]] auto zero_matrix(const size_t size) {
  return NRG::zero_matrix<S>(size, size);
}

template<matrix M>
[[nodiscard]] auto trim_matrix(const M &mat, const size_t new_size1, const size_t new_size2) {
  const auto old_size1 = size1(mat);
  const auto old_size2 = size2(mat);
  if (old_size1 == 0 || old_size2 == 0) return mat;                 // trimming not necessary
  assert(new_size1 <= old_size1 && new_size2 <= old_size2);
  if (new_size1 == old_size1 && new_size2 == old_size2) return mat; // trimming not necessary
  const auto sub = submatrix_const(mat, {0, new_size1}, {0, new_size2});
  M new_mat = sub;
  return new_mat;
} 

template<matrix M, matrix N>
  bool has_lesseq_rows(const M &A, const N &B) {
    return size1(A) <= size1(B) && size2(A) == size2(B);
}

// M = A*B, size of A is adapted to the size of B
template<matrix M>
auto prod_fit_left(const M &A, const M &B) {
  using T = typename M::value_type;
  assert(size1(B) <= size2(A));
  if (size1(A) == 0 || size2(B) == 0) return empty_matrix<T>();
  const auto Asub = submatrix_const(A, {0, size1(A)}, {0, size1(B)});
  return matrix_prod<T>(Asub, B);
}

// M = A*B, size of B is adapted to the size of A
template<matrix M>
auto prod_fit_right(const M &A, const M &B) {
  using T = typename M::value_type;
  assert(size1(B) >= size2(A));
  if (size1(A) == 0 || size2(B) == 0) return empty_matrix<T>();
  const auto Bsub = submatrix_const(B, {0, size2(A)}, {0, size2(B)});
  return matrix_prod<T>(A, Bsub);
}

template<matrix M>
auto prod_fit(const M &A, const M &B) {
  return size1(B) <= size2(A) ? prod_fit_left(A, B) : prod_fit_right(A, B);
}

// M = A^\dag*B, size of A is adapted to the size of B
template<matrix M>
inline auto prod_adj_fit_left(const M &A, const M &B) {
  using T = typename M::value_type;
  assert(size1(B) <= size1(A));
  if (size2(A) == 0 || size2(B) == 0) return empty_matrix<T>();
  const auto Asub = submatrix_const(A, {0, size1(B)}, {0, size2(A)});
  return matrix_adj_prod<T>(Asub, B);
}

constexpr double WEIGHT_TOL = 1e-8; // where to switch to l'Hospital rule form

// weight=(exp(-beta Em)-exp(-beta En))/(beta En-beta Em). NOTE: arguments En, Em are order omega_N, while beta is
// order 1/omega_N, thus the combinations betaEn and betaEm are order 1. Also En>0, Em>0, since these are excitation
// energies !
inline auto chit_weight(const double En, const double Em, const double beta) {
  const auto betaEn = beta * En;
  const auto betaEm = beta * Em;
  const auto x      = betaEn - betaEm;
  if (std::abs(x) > WEIGHT_TOL) {
    // If one of {betaEm,betaEn} is small, one of exp() will have a value around 1, the other around 0, thus the
    // overall result will be approximately +-1/x.
    return (std::exp(-betaEm) - std::exp(-betaEn)) / x;
  } else {
    // Special case for Em~En. In this case, we are integrating a constant over tau\in{0,\beta}, and dividing this by
    // beta we get 1. What remains is the Boltzmann weight exp(-betaEm).
    return std::exp(-betaEm);
  }
}

// Note: with dsyevr I have experienced orthogonality between eigenvectors below 1e-12. We thus use a more conservative
// epsilon for orthogonality tests of 1e-10.
// Addendum (2021): with dysevr, orthogonality can even go below 1e-10. Is it even safe to go beyond this point??
template <scalar S, typename Matrix = Matrix_traits<S>>
bool is_unitary(const Matrix &vec,
                const double NORMALIZATION_EPSILON = 1e-12,
                const double ORTHOGONALITY_EPSILON = 1e-10) {
  const auto M = nrvec(vec);
  const auto d = dim(vec);
  // Check normalization
  for (const auto r : range0(M)) {
    S sumabs{};
    for (const auto j : range0(d)) sumabs += conj_me(vec(r, j)) * vec(r, j);
    if (!num_equal(std::abs(sumabs), 1.0, NORMALIZATION_EPSILON)) {
      std::cout << "is_unitary() r=" << r << " : 1-|sumabs|=" << 1.0-std::abs(sumabs) << std::endl;
      return false;
    }
  }
  // Check orthogonality
  for (const auto r1 : range0(M)) {
    for (const auto r2 : boost::irange(r1 + 1, M)) {
      S skpdt{};
      for (const auto j : range0(d)) skpdt += conj_me(vec(r1, j)) * vec(r2, j);
      if (!num_equal(std::abs(skpdt), 0.0, ORTHOGONALITY_EPSILON)) {
        std::cout << "is_unitary() r1=" << r1 << " r2=" << r2 << " : |skpdt|=" << std::abs(skpdt) << std::endl;
        return false;
      }
    }
  }
  return true;
}

template <scalar S, typename Matrix = Matrix_traits<S>>
bool is_unitary_blocks(const std::vector<Matrix> &U,
                       const double NORMALIZATION_EPSILON = 1e-12,
                       const double ORTHOGONALITY_EPSILON = 1e-10) {
  assert(U.size() > 0);
  const auto M = nrvec(U[0]);
  // Check normalization
  for (const auto r : range0(M)) {
    S sumabs{};
    for (const auto i : range0(U.size())) {
      const auto d = dim(U[i]);
      assert(M == nrvec(U[i]));
      for (const auto j : range0(d)) sumabs += conj_me(U[i](r, j)) * U[i](r, j);
    }
    if (!num_equal(std::abs(sumabs), 1.0, NORMALIZATION_EPSILON)) return false;
  }
  // Check orthogonality
  for (const auto r1 : range0(M)) {
    for (const auto r2 : boost::irange(r1 + 1, M)) {
      S skpdt{};
      for (const auto i : range0(U.size())) {
        const auto d = dim(U[i]);
        for (const auto j : range0(d)) skpdt += conj_me(U[i](r1, j)) * U[i](r2, j);
      }
      if (!num_equal(std::abs(skpdt), 0.0, ORTHOGONALITY_EPSILON)) return false;
    }
  }
  return true;
}

template <scalar S, typename RVector = RVector_traits<S>, typename Matrix = Matrix_traits<S>>
void check_diag(const RVector &val, const Matrix &vec) {
  assert(val.size() == nrvec(vec));
  for (const auto v: val) assert_isfinite(v);
  assert(is_unitary<S>(vec));
}

inline double myexp(double x) {
  if (x < -700)
    return 0.0;
  if (x > 700)
    throw std::runtime_error("myexp trap");
  return std::exp(x);
}

} // namespace

#endif
