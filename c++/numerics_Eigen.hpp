//Don't include directly, include numerics.hpp with define USE_EIGEN instead

#ifndef _NUMERICS_EIGEN_HPP_
#define _NUMERICS_EIGEN_HPP_

#include <cassert>
#include <cstddef>
#include <ios>
#include <istream>
#include <limits>
#include <stdexcept>
#include <utility>

#include <Eigen/Dense>

#include <boost/archive/binary_iarchive.hpp>
#include <boost/archive/binary_oarchive.hpp>

#include "basicio.hpp"

namespace NRG {

template <scalar S>
[[nodiscard]] EigenMatrix<S> generate_Eigen(const size_t size1, const size_t size2) {
  return EigenMatrix<S>(size1, size2);
}

// Generators
template <scalar S>
[[nodiscard]] EigenMatrix<S> generate_matrix(const size_t size1, const size_t size2) {
  return EigenMatrix<S>(size1, size2);
}

template <scalar S>
[[nodiscard]] EigenMatrix<S> zero_matrix(const size_t size1, const size_t size2) {
  return EigenMatrix<S>::Zero(size1, size2);
}

template <scalar S>
[[nodiscard]] EigenMatrix<S> id_matrix(const size_t size) {
  return EigenMatrix<S>::Identity(size, size);
}

// XXX: return view instead?
template <scalar S> EigenMatrix<S> herm(const EigenMatrix<S> &m) { return m.adjoint(); }
template <scalar S> EigenMatrix<S> trans(const EigenMatrix<S> &m) { return m.transpose(); }

// Access the low-level data storage in the matrix (used in diag.hpp)
template<scalar S> S * data(EigenMatrix<S> &m) {
  return m.data();
}

// Matrices are written to binary archives as their dimensions followed by the contiguous row-major storage in one
// block (the in-memory representation of double or std::complex<double>), not element by element.
template <scalar T>
void save(boost::archive::binary_oarchive &oa, const EigenMatrix<T> &m) {
  const size_t rows = size1(m);
  const size_t cols = size2(m);
  oa << rows << cols;
  if (rows != 0 && cols != 0) oa.save_binary(m.data(), rows * cols * sizeof(T));
}

template <scalar T>
auto load_Eigen(boost::archive::binary_iarchive &ia) {
  const auto isize1 = read_one<size_t>(ia);
  const auto isize2 = read_one<size_t>(ia);
  if (isize2 != 0 && isize1 > std::numeric_limits<size_t>::max() / sizeof(T) / isize2)
    throw std::runtime_error("Matrix dimensions in archive are too large.");
  auto m = EigenMatrix<T>(isize1, isize2);
  if (isize1 != 0 && isize2 != 0) ia.load_binary(m.data(), isize1 * isize2 * sizeof(T));
  return m;
}

template <scalar T>
auto load(boost::archive::binary_iarchive &ia) { return load_Eigen<T>(ia); }

// Read 'size' values of type T into an Eigen vector<T>.
template <scalar T> auto read_Eigen_vector(std::istream &F, const size_t size) {
  Eigen::VectorX<T> vec(size);
  for (auto j = 0; j < size; j++)
    vec[j] = read_one<T>(F);
  if (F.fail()) throw std::runtime_error("read_vector() error. Input file is corrupted.");
  return vec;
}

// Read values of type T into an Eigen vector<T>. 'nr' is either vector dimension or the value of maximum index
template <scalar T> auto read_Eigen_vector(std::istream &F, const bool nr_is_max_index = false) {
  const auto nr = read_one<size_t>(F);
  const auto len = nr_is_max_index ? nr+1 : nr;
  return read_Eigen_vector<T>(F, len);
}

// Read 'size1' x 'size2' Eigen matrix of type T.
template <scalar T> auto read_Eigen_matrix(std::istream &F, const size_t size1, const size_t size2) {
  EigenMatrix<T> m(size1, size2);
  for (auto j1 = 0; j1 < size1; j1++)
    for (auto j2 = 0; j2 < size2; j2++) {
      const auto value = read_one<T>(F);
      if (!my_isfinite(value)) throw std::runtime_error("Non-finite number in matrix input.");
      m(j1, j2) = value;
    }
  if (F.fail()) throw std::runtime_error("read_matrix() error. Input file is corrupted.");
  return m;
}

template <scalar T> auto read_matrix(std::istream &F, const size_t size1, const size_t size2) {
  return read_Eigen_matrix<T>(F, size1, size2);
}

template<scalar S, Eigen_matrix EM, typename t_coef = coef_traits<S>>
void product_Eigen(EM &M, const t_coef factor, const EM &A, const EM &B) {
  if (finite_size(A) && finite_size(B)) {
    assert(size1(M) == size1(A) && size2(A) == size2(B) && size1(B) == size2(M));
    assert(my_isfinite(factor));
    gemm_nh<S>(factor, A, B, S(1), M);
  }
}

template<scalar S, Eigen_matrix EM, typename t_coef = coef_traits<S>>
void transform_Eigen(EM &M, const t_coef factor, const EM &A, const EM &O, const EM &B) {
  if (finite_size(A) && finite_size(B)) {
    assert(size1(M) == size1(A) && size2(A) == size1(O) && size2(O) == size2(B) && size1(B) == size2(M));
    assert(my_isfinite(factor));
    EM temp(size1(A), size2(O));
    gemm_nn<S>(S(1), A, O, S(0), temp);
    gemm_nh<S>(factor, temp, B, S(1), M);
  }
}

template<scalar S, typename U_type, Eigen_matrix EM, typename t_coef = coef_traits<S>> // XXX: U_type
void rotate(EM &M, const t_coef factor, const U_type &U, const EM &O) {
  if (finite_size(U)) {
    assert(size1(M) == size2(U) && size1(U) == size1(O) && size2(O) == size1(U) && size2(U) == size2(M));
    assert(my_isfinite(factor));
    EM temp(size2(U), size2(O));
    gemm_hn<S>(S(1), U, O, S(0), temp);
    gemm_nn<S>(factor, temp, U, S(1), M);
  }
}

// M += factor U^H diag(w) U. For real non-negative factor and weights w (the Boltzmann weights of the discarded states
// in the FDM density matrix) this is the Hermitian rank-k update with A = diag(sqrt(w)) U, which takes half the
// operations of the general product.
template<scalar S, typename U_type, Eigen_matrix EM, typename t_coef = coef_traits<S>>
void rotate_diagonal(EM &M, const t_coef factor, const U_type &U, const std::vector<double> &w) {
  if (finite_size(U)) {
    assert(size1(M) == size2(U) && size1(U) == w.size() && size2(U) == size2(M));
    assert(my_isfinite(factor));
    const bool rank_k = std::imag(factor) == 0.0 && std::real(factor) >= 0.0 && ranges::all_of(w, [](const double x) { return x >= 0.0; });
    EigenMatrix<S> temp(size1(U), size2(U));
    for (const auto i : range0(size1(U))) {
      const auto wi = rank_k ? std::sqrt(w[i]) : w[i];
      for (const auto j : range0(size2(U))) temp(i, j) = wi * U(i, j);
    }
    if (rank_k)
      herk_hn<S>(std::real(factor), temp, M);
    else
      gemm_hn<S>(factor, U, temp, S(1), M);
  }
}

template<scalar S>
auto submatrix_const(const EigenMatrix<S> &M, const std::pair<size_t,size_t> &r1, const std::pair<size_t,size_t> &r2)
{
  return M.block(r1.first, r2.first, r1.second - r1.first, r2.second - r2.first);
}

template<scalar S>
auto submatrix(EigenMatrix<S> &M, const std::pair<size_t,size_t> &r1, const std::pair<size_t,size_t> &r2)
{
  return M.block(r1.first, r2.first, r1.second - r1.first, r2.second - r2.first);
}


template<scalar S>
void resize(EigenMatrix<S> &m, const size_t new_size1, const size_t new_size2) {
  assert(new_size1 <= size1(m) && new_size2 <= size2(m));
  m.conservativeResize(new_size1, new_size2);
}

template<scalar T, Eigen_matrix U, Eigen_matrix V>
EigenMatrix<T> matrix_prod(const U &A, const V &B) {
  assert(size2(A) == size1(B));
  EigenMatrix<T> result(size1(A), size2(B));
  gemm_nn<T>(T(1), A, B, T(0), result);
  return result;
}

template<scalar T, Eigen_matrix U, Eigen_matrix V>
EigenMatrix<T> matrix_adj_prod(const U &A, const V &B) {
  assert(size1(A) == size1(B));
  EigenMatrix<T> result(size2(A), size2(B));
  gemm_hn<T>(T(1), A, B, T(0), result);
  return result;
}

} // namespace

#endif
