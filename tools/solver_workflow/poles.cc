#include "self_energy_internal.hpp"
#include "../common/parallel.hpp"
#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace NRG::Workflow {
using namespace detail;
namespace {

constexpr double eps = std::numeric_limits<double>::epsilon();

// On complex matrices Eigen 3.4's /= promotes the divisor to complex.
// Its vectorized (x*s)/(s*s) can underflow even when x/s is normal.
// Binary / keeps the divisor real, including for row and column views.
void divide_by_real(auto &&x, double s) { x = x / s; }

struct Term {
  double energy;
  Matrix weight;
  bool rank_one = false;
};

// Keep the root as an offset from the nearer endpoint, even if its rounded
// absolute position coincides with that endpoint. Residues need the offset.
struct Root {
  double origin, offset;
};

struct Sum {
  double value = 0., error = 0.;
  void add(double v) {
    const auto y = v - error;
    const auto next = value + y;
    error = (next - value) - y;
    value = next;
  }
};

struct Pivot {
  std::vector<double> e, g;
  std::vector<const Matrix *> w;

  Root zero(std::size_t k) const {
    const double half = (e[k+1] - e[k]) * 0.5;
    if (!(half > 0. && std::isfinite(half))) throw std::runtime_error("Unresolvable pole spacing.");
    Sum midpoint;
    for (std::size_t j = 0; j < g.size(); ++j) midpoint.add(g[j] * (half / ((e[k] - e[j]) + half)));
    const auto p = midpoint.value > 0. ? k+1 : k;
    const double sign = p == k ? 1. : -1.;
    double spacing = e[k+1] - e[k];
    if (p) spacing = std::min(spacing, e[p]-e[p-1]);
    if (p+1 < e.size()) spacing = std::min(spacing, e[p+1]-e[p]);
    double lo = 0., hi = half, d = half;
    for (unsigned iter = 0; iter < 128; ++iter) {
      // Newton on d * sign * G(e_p + sign*d). Removing the endpoint
      // singularity lets a root approach a very weak pole in a few steps.
      Sum background;
      double t = 0., magnitude = 0.;
      for (std::size_t j = 0; j < g.size(); ++j) {
        if (j == p) continue;
        const double q = d / (sign * (e[p] - e[j]) + d);
        background.add(g[j] * q);
        magnitude += g[j] * std::abs(q);
        t += g[j] * q * q;
      }
      double b = background.value;
      double next = 0.;
      if (magnitude > 128*(g[p]+t) && d <= 0.5*spacing) {
        // A weak pole near a zero of the background splits it into two
        // zeros. Directly summing the shifted terms can lose the entire
        // shift. Use d/(y+d) = d/y - d^2/(y*(y+d)), y = sign*(e_p-e_j).
        // In u=d/spacing the equation is g_p + B*u - C(u)*u^2 = 0.
        // C is positive. Near the endpoint, solve the local quadratic
        // without cancellation. Farther away C can change rapidly, so
        // use the full Newton derivative with the same stable residual.
        Sum below, above, curvature;
        for (std::size_t j = 0; j < g.size(); ++j) {
          if (j == p) continue;
          const double y = sign*(e[p]-e[j]);
          const double v = g[j]*(spacing/y);
          (j < p ? below : above).add(v);
          curvature.add(v*(spacing/(y+d)));
        }
        const double B = below.value + above.value, C = curvature.value;
        const double u = d/spacing;
        b = u*(B-u*C);
        if (u <= 0.25) {
          const double disc = std::hypot(0.5*B, std::sqrt(g[p])*std::sqrt(C));
          next = spacing*(B > 0. ? (disc + 0.5*B)/C : g[p]/(disc - 0.5*B));
        }
      }
      if (next == 0. && t > b) next = d*((g[p]+t)/(t-b));
      const auto f = g[p] + b;
      // For a subnormal displacement the nearest representable step may
      // already be zero while the relative residual is still appreciable.
      if (std::abs(f) <= 16*eps*(g[p]+t) || next == d) return {e[p], sign*d};
      if (f > 0.) lo = d;
      else hi = d;
      if (hi-lo <= 8*eps*hi || std::nextafter(lo, hi) == hi) return {e[p], sign*hi};
      d = lo < next && next < hi ? next : std::midpoint(lo, hi);
      if (d == 0.) break;
    }
    throw std::runtime_error("Interlacing root did not converge in gap " + std::to_string(k));
  }

  Term residue(std::size_t k, const Matrix &constant, bool symmetric) const {
    const auto x = zero(k);
    const auto n = constant.rows()-1;
    Matrix left = Matrix::Zero(n, 1);
    Matrix right = x.offset * constant.block(0, 1, 1, n);
    Matrix correction = Matrix::Zero(2,n);
    double derivative = 0.;
    for (std::size_t j = 0; j < g.size(); ++j) {
      const auto q = x.offset / ((x.origin - e[j]) + x.offset);
      derivative += g[j]*q*q;
      const auto add = [q](Complex &a, Complex &err, Complex v) {
        const auto y = q*v - err, next = a + y;
        err = (next - a) - y;
        a = next;
      };
      for (Eigen::Index i = 0; i < n; ++i) {
        add(left(i,0), correction(0,i), (*w[j])(1+i,0));
        if (!symmetric) add(right(0,i), correction(1,i), (*w[j])(0,1+i));
      }
    }
    if (!(derivative > 0.)) throw std::runtime_error("Invalid derivative at a Green function zero.");
    const double scale = std::sqrt(derivative);
    divide_by_real(left, scale);
    if (symmetric) right = left.adjoint();
    else divide_by_real(right, scale);
    return {x.origin + x.offset, left * right, true};
  }
};

void merge(std::vector<Term> &terms) {
  std::stable_sort(terms.begin(), terms.end(), [](const auto &a, const auto &b) { return a.energy < b.energy; });
  std::size_t out = 0;
  for (std::size_t i = 0; i < terms.size(); ++i) {
    auto &p = terms[i];
    if (!p.weight.allFinite()) throw std::runtime_error("Nonfinite residue after elimination.");
    if (empty_weight(p.weight)) continue;
    if (out && terms[out-1].energy == p.energy) {
      terms[out-1].weight += p.weight;
      terms[out-1].rank_one = false;
    } else {
      if (i != out) terms[out] = std::move(p);
      ++out;
    }
  }
  terms.resize(out);
}

// Subtracting nearly equal entries independently in W' = W22 - W21 W12 / W11
// can leave a zero diagonal with a nonzero row. Equilibrate each operator before
// resolving the numerical rank, then project its amplitudes in the Gram factor.
Term gram_update(double energy, const Matrix &w) {
  const auto n = w.rows()-1;
  Eigen::VectorXd scale = w.diagonal().real().cwiseSqrt();
  Matrix scaled = w;
  for (Eigen::Index i = 0; i <= n; ++i) {
    if (scale[i] == 0.) {
      if (!empty_weight(w.row(i))) throw std::runtime_error("Mixed weight with zero diagonal.");
      continue;
    }
    divide_by_real(scaled.row(i), scale[i]);
    divide_by_real(scaled.col(i), scale[i]);
  }
  Eigen::SelfAdjointEigenSolver<Matrix> eig(scaled);
  const auto tol = 32*eps*w.rows();
  if (eig.info() != Eigen::Success || eig.eigenvalues().minCoeff() < -tol)
    throw std::runtime_error("Indefinite equilibrated spectral residue.");
  const auto rank = (eig.eigenvalues().array() > tol).count();
  if (rank <= 1) return {energy, Matrix::Zero(n,n)};
  const Matrix factor = eig.eigenvectors().rightCols(rank) * eig.eigenvalues().tail(rank).cwiseSqrt().asDiagonal();
  const auto pivot = factor.row(0);
  Matrix a = factor.bottomRows(n);
  a -= ((a*pivot.adjoint())/pivot.squaredNorm()).eval()*pivot;
  for (Eigen::Index i = 0; i < n; ++i) {
    if (a.row(i).norm() <= tol) a.row(i).setZero();
    else a.row(i) *= scale[i+1];
  }
  return {energy, a*a.adjoint(), rank == 2};
}

void eliminate(std::vector<Term> &terms, Matrix &constant, bool symmetric, std::size_t jobs) {
  Pivot pivot;
  std::vector<Term> result;
  const auto n = constant.rows()-1;
  Matrix column = Matrix::Zero(n, 1);
  double total = 0.;
  for (const auto &[e, w, rank_one] : terms) {
    const double g = w(0, 0).real();
    const auto left = w.block(1, 0, n, 1), right = w.block(0, 1, 1, n);
    if (g < 0.) throw std::runtime_error("Negative electron pole weight.");
    if (g == 0.) {
      if (!empty_weight(left) || !empty_weight(right)) throw std::runtime_error("Nonzero mixed residue at an empty pivot.");
      result.push_back({e, w.bottomRightCorner(n,n), rank_one});
      continue;
    }
    total += g;
    column += left;
    pivot.e.push_back(e);
    pivot.g.push_back(g);
    pivot.w.push_back(&w);
    if (rank_one) continue;
    if (symmetric && n > 1) {
      auto update = gram_update(e, w);
      if (!empty_weight(update.weight)) result.push_back(std::move(update));
      continue;
    }
    Matrix remaining = w.bottomRightCorner(n,n) - (left/std::sqrt(g)) * (right/std::sqrt(g));
    // A rank-deficient Gram matrix can leave negative roundoff after
    // elimination. Only remove cancellation noise relative to the two terms.
    for (Eigen::Index i = 0; i < n; ++i)
      for (Eigen::Index j = 0; j < n; ++j)
        if (std::abs(remaining(i,j)) <= 32*eps*std::abs(w(i+1,j+1))) remaining(i,j) = 0.;
    // For tiny g the negative eigenvalue of an indefinite 2x2 input
    // can be arbitrarily small while the Schur complement is large.
    if (symmetric && remaining(0,0).real() < 0.)
      throw std::runtime_error("Negative Schur complement of spectral residue at energy " + std::to_string(e));
    if (!empty_weight(remaining)) result.push_back({e, std::move(remaining)});
  }
  if (!(total > 0.) || !std::isfinite(total)) throw std::runtime_error("Singular electron spectral moment.");
  const auto first = result.size();
  result.resize(first + pivot.e.size()-1);
  NRG::Tools::for_each_index(pivot.e.size()-1, jobs, [&](std::size_t k) {
    result[first+k] = pivot.residue(k, constant, symmetric);
  });
  constant = (constant.bottomRightCorner(n,n) - (column/total)*constant.block(0, 1, 1, n)).eval();
  merge(result);
  // The leading 1/z coefficient must be the Schur complement of the
  // input moment. Check each scale independently, including weak orbitals.
  if (symmetric)
    for (Eigen::Index i = 0; i < n; ++i) {
      Sum before, after;
      for (const auto &p : terms) before.add(p.weight(i+1,i+1).real());
      for (const auto &p : result) after.add(p.weight(i,i).real());
      const double expected = before.value - std::norm(column(i,0)/std::sqrt(total));
      if (std::abs(after.value - expected) > 4096*eps*(n+1)*before.value)
        throw std::runtime_error("Spectral moment lost in discrete IFG elimination.");
    }
  terms = std::move(result);
}

double min_eigenvalue(const Matrix &m) {
  Eigen::SelfAdjointEigenSolver<Matrix> eig(m, Eigen::EigenvaluesOnly);
  if (eig.info() != Eigen::Success) throw std::runtime_error("Residue eigensystem failed.");
  return eig.eigenvalues().minCoeff();
}

} // namespace

SpectralDiagnostics diagnose_spectrum(const CorrelatorSpectrum &s) {
  const auto input = pooled({&s, 1});
  const auto n = 2*s.orbitals;
  Matrix moment = Matrix::Zero(n,n);
  SpectralDiagnostics d;
  for (const auto &[e, w] : input.poles) {
    const auto m = matrix(w, n);
    moment += m;
    d.max_nonhermiticity = std::max(d.max_nonhermiticity, (m-m.adjoint()).cwiseAbs().maxCoeff());
    Eigen::SelfAdjointEigenSolver<Matrix> eig((m+m.adjoint())*0.5, Eigen::EigenvaluesOnly);
    if (eig.info() != Eigen::Success) throw std::runtime_error("Residue diagnostics failed.");
    d.min_eigenvalue = std::min(d.min_eigenvalue, eig.eigenvalues().minCoeff());
    d.negative_mass -= eig.eigenvalues().cwiseMin(0.).sum();
  }
  d.moment = flatten(moment);
  return d;
}

PoleExpansion discrete_self_energy(const CorrelatorSpectrum &s, Estimator method, std::size_t jobs) {
  const bool symmetric = method == Estimator::ifg, transpose = method == Estimator::fg_right;
  if (!symmetric && !transpose && method != Estimator::fg)
    throw std::invalid_argument("Imaginary-part estimators require a continuous real-frequency mesh.");
  if (!jobs) throw std::invalid_argument("Worker count must be positive.");
  const auto input = pooled({&s, 1});
  const Eigen::Index n = s.orbitals;
  const auto hartree = matrix(input.hartree, n);
  if (symmetric && (hartree - hartree.adjoint()).cwiseAbs().maxCoeff() > 128*eps*n*hartree.cwiseAbs().maxCoeff())
    throw std::runtime_error("Non-Hermitian Hartree matrix.");
  Matrix constant = Matrix::Zero(2*n, 2*n);
  // For FG the Schur complement of [G,1; F,0] is -F G^-1.
  // Transpose the full input first for the right estimator.
  if (!symmetric) constant.topRightCorner(n,n).setIdentity();
  std::vector<Term> terms;
  for (const auto &[e, weight] : input.poles) {
    Matrix m = matrix(weight, 2*n);
    if (transpose) m.transposeInPlace();
    auto block = m.topLeftCorner(symmetric ? 2*n : n, symmetric ? 2*n : n);
    if (block.diagonal().real().minCoeff() < 0.)
      throw std::runtime_error("Negative diagonal spectral residue at energy " + std::to_string(e));
    // Equilibrate before testing positivity. This also covers a pure
    // composite block at a pole where all electron weights vanish.
    Matrix scaled = block;
    for (Eigen::Index i = 0; i < block.rows(); ++i) {
      const auto scale = std::sqrt(block(i,i).real());
      if (scale == 0.) {
        if (!empty_weight(block.row(i)) || !empty_weight(block.col(i)))
          throw std::runtime_error("Nonzero row at zero diagonal spectral residue at energy " + std::to_string(e));
      } else {
        divide_by_real(scaled.row(i), scale);
        divide_by_real(scaled.col(i), scale);
      }
    }
    const double tol = 128*eps*block.rows();
    if (!scaled.allFinite() || (scaled-scaled.adjoint()).cwiseAbs().maxCoeff() > tol)
      throw std::runtime_error("Non-Hermitian spectral residue at energy " + std::to_string(e));
    if (min_eigenvalue((scaled+scaled.adjoint())*0.5) < -tol)
      throw std::runtime_error("Non-positive spectral residue at energy " + std::to_string(e));
    block = (0.5*(block+block.adjoint())).eval();
    if (!symmetric) m.rightCols(n).setZero();
    terms.push_back({e, std::move(m)});
  }
  for (Eigen::Index k = 0; k < n; ++k) eliminate(terms, constant, symmetric, jobs);
  const auto output = [&](Matrix m) {
    if (!symmetric) m = -m;
    if (transpose) m.transposeInPlace();
    return flatten(m);
  };
  PoleExpansion result{symmetric ? input.hartree : output(constant), {}};
  for (auto &[e, w, rank_one] : terms) result.poles.push_back({e, output(std::move(w))});
  return result;
}

FdmMatrix PoleExpansion::evaluate(Complex frequency) const {
  if (!std::isfinite(std::abs(frequency))) throw std::invalid_argument("Invalid probe frequency.");
  const auto n = static_cast<std::size_t>(std::sqrt(constant.size()));
  Matrix value = matrix(constant, n);
  for (const auto &[e, w] : poles) {
    if (!std::isfinite(e) || frequency == e) throw std::invalid_argument("Invalid pole or probe on a self-energy pole.");
    value += matrix(w, n) / (frequency - e);
  }
  return flatten(value);
}

} // namespace NRG::Workflow
