#include <cmath>
#include <complex>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "test_common.hpp"
#include <tdnrg.hpp>

using namespace NRG;
using Matrix = Matrix_traits<double>;

namespace {

const Invar A(1, 1), B(2, 1), I(3, 2);

// Orthogonal matrix from the QR decomposition of a fixed matrix.
Matrix orthogonal(const long n, const double seed) {
  Matrix m(n, n);
  for (long r = 0; r < n; r++)
    for (long c = 0; c < n; c++) m(r, c) = std::sin(seed * (1 + r) + 0.7 * c * c + 0.3 * r * c);
  ::Eigen::HouseholderQR<::Eigen::MatrixXd> qr(m);
  return Matrix(qr.householderQ());
}

// Subspace I of shell m with eigenvectors U (rows) split in blocks of the given widths (ancestors A, B).
DiagInfo<double> shell(const Matrix &U, const std::vector<long> &widths) {
  DiagInfo<double> diag;
  auto &eig = diag[I] = NRG::Eigen<double>(std::vector<double>(U.rows(), 0.0), 1.0);
  eig.U.resize(widths.size());
  long offset = 0;
  for (size_t i = 0; i < widths.size(); i++) {
    eig.U.set(i, Matrix(U.middleCols(offset, widths[i])));
    offset += widths[i];
  }
  return diag;
}

const auto ancestor = [](const Invar &, const size_t i) { return i == 0 ? A : B; };

} // namespace

// Identical bases and identity overlaps of the ancestors give the identity.
TEST(TDNRG, OverlapIdentity) { // NOLINT
  const auto U = orthogonal(3, 0.37);
  const auto diag = shell(U, {2, 1});
  const OverlapBlocks<> prev{{A, Matrix::Identity(2, 2)}, {B, Matrix::Identity(1, 1)}};
  const auto S = propagate_overlap(prev, diag, diag, 2, ancestor);
  ASSERT_EQ(S.size(), 1u);
  EXPECT_LT((S.at(I) - Matrix::Identity(3, 3)).norm(), 1e-14);
}

// Different kept spaces: S = U_f blockdiag(S_A, S_B) U_i^T with rectangular ancestor overlaps.
TEST(TDNRG, OverlapAgainstDenseProduct) { // NOLINT
  const auto Uf = orthogonal(3, 0.91);              // final: ancestors keep 2 and 1 states
  const Matrix Ui = orthogonal(4, 1.73).topRows(2);  // initial: ancestors keep 3 and 1 states, 2 eigenstates computed
  const auto diag_f = shell(Uf, {2, 1});
  const auto diag_i = shell(Ui, {3, 1});
  Matrix SA(2, 3), SB(1, 1);
  SA << 0.3, -0.5, 0.8, 0.6, 0.1, -0.2;
  SB << -0.9;
  const OverlapBlocks<> prev{{A, SA}, {B, SB}};
  Matrix block = Matrix::Zero(3, 4);
  block.topLeftCorner(2, 3) = SA;
  block.bottomRightCorner(1, 1) = SB;
  const Matrix expected = Uf * block * Ui.transpose();
  const auto S = propagate_overlap(prev, diag_f, diag_i, 2, ancestor);
  EXPECT_EQ(S.at(I).rows(), 3);
  EXPECT_EQ(S.at(I).cols(), 2);
  EXPECT_LT((S.at(I) - expected).norm(), 1e-14);
  // A missing ancestor contributes nothing.
  const auto onlyA = propagate_overlap(OverlapBlocks<>{{A, SA}}, diag_f, diag_i, 2, ancestor);
  block.bottomRightCorner(1, 1).setZero();
  EXPECT_LT((onlyA.at(I) - Uf * block * Ui.transpose()).norm(), 1e-14);
  // Subspaces present in only one run are skipped; inconsistent dimensions are rejected.
  EXPECT_TRUE(propagate_overlap(prev, diag_f, DiagInfo<double>{}, 2, ancestor).empty());
  EXPECT_THROW(propagate_overlap(OverlapBlocks<>{{A, Matrix::Identity(2, 2)}}, diag_f, diag_i, 2, ancestor), std::runtime_error);
}

// Binned weights reproduce sum w cos(omega t); near-zero frequencies form the static part.
TEST(TDNRG, Spectrum) { // NOLINT
  TDNRGSpectrum spec(100000);
  const std::vector<std::pair<double, double>> terms{{0.31, 0.2}, {-0.31, 0.2}, {2.7e-3, -0.05}, {1e-14, 0.4}, {0.0, 0.1}};
  for (const auto &[omega, w] : terms) spec.add(omega, w, 1e-12);
  EXPECT_NEAR(spec.static_part(), 0.5, 1e-15);
  EXPECT_NEAR(spec.total(), 0.85, 1e-15);
  for (const double t : {0.0, 1.0, 37.0, 900.0}) {
    double expected = 0;
    for (const auto &[omega, w] : terms) expected += w * std::cos(omega * t);
    EXPECT_NEAR(spec.at(t), expected, 1e-12) << "t=" << t;
  }
}

// Nearly cancelling weights of both signs in one bin: the representative frequency stays inside the bin.
TEST(TDNRG, SpectrumCancellingWeights) { // NOLINT
  TDNRGSpectrum spec(10);
  spec.add(1.00, 1.0, 1e-12);
  spec.add(1.20, -1.0 + 1e-12, 1e-12);
  std::ostringstream S;
  spec.write_bins(S);
  std::istringstream in(S.str());
  double omega = 0, w = 0, v = 0;
  in >> omega >> w >> v; // static part
  in >> omega >> w >> v;
  EXPECT_GE(omega, 1.0);
  EXPECT_LE(omega, 1.2);
  EXPECT_NEAR(w, 1e-12, 1e-15);
}

// Per-shell weights with the damping exp(-alpha omega_m t) of Anders and Schiller; the static part is not damped.
TEST(TDNRG, ShellSpectraDamping) { // NOLINT
  TDNRGShellSpectra spec(100000);
  struct Term { size_t N; double scale, omega, w; };
  const std::vector<Term> terms{{3, 0.5, 0.31, 0.2}, {3, 0.5, 0.0, 0.3}, {7, 0.05, 2.7e-2, -0.05}, {7, 0.05, 1e-3, 0.1}};
  for (const auto &x : terms) spec.add(x.N, x.scale, x.omega, x.w, 1e-12);
  EXPECT_NEAR(spec.static_part(), 0.3, 1e-15);
  EXPECT_NEAR(spec.total(), 0.55, 1e-15);
  for (const double alpha : {0.0, 0.7})
    for (const double t : {0.0, 1.0, 37.0, 900.0}) {
      double expected = 0;
      for (const auto &x : terms) expected += x.w * std::cos(x.omega * t) * (x.omega == 0.0 ? 1.0 : std::exp(-alpha * x.scale * t));
      EXPECT_NEAR(spec.at(t, alpha), expected, 1e-12) << "alpha=" << alpha << " t=" << t;
    }
  std::ostringstream S;
  spec.write_bins(S);
  std::istringstream in(S.str());
  double omega = 0, w = 0, scale = 0, v = 0, sum = 0;
  size_t rows = 0;
  while (in >> omega >> w >> scale >> v) {
    EXPECT_EQ(v, 0.0);
    if (rows == 0) {
      EXPECT_EQ(omega, 0.0);
      EXPECT_EQ(scale, 0.0);
    } else {
      EXPECT_TRUE(scale == 0.5 || scale == 0.05);
    }
    sum += w;
    rows++;
  }
  EXPECT_EQ(rows, 4u);
  EXPECT_NEAR(sum, 0.55, 1e-15);
}

// Complex weights: c cos(omega t) + d sin(omega t) for omega of both signs, binned by |omega| (sine weight sign(omega) d).
TEST(TDNRG, SpectrumSineWeights) { // NOLINT
  TDNRGShellSpectra spec(100000);
  struct Term { double omega, c, d; };
  const std::vector<Term> terms{{0.3, 0.2, 0.05}, {-0.3, 0.2, -0.05}, {-0.02, 0.1, 0.07}, {0.0, 0.4, 0.3}, {1.7e-3, -0.03, 0.01}};
  for (const auto &x : terms) spec.add(2, 0.1, x.omega, x.c, x.d, 1e-12);
  for (const double t : {0.0, 1.0, 37.0, 900.0}) {
    double expected = 0;
    for (const auto &x : terms) expected += x.c * std::cos(x.omega * t) + (x.omega == 0.0 ? 0.0 : x.d * std::sin(x.omega * t));
    EXPECT_NEAR(spec.at(t), expected, 1e-12) << "t=" << t;
  }
  std::ostringstream S;
  spec.write_bins(S);
  std::istringstream in(S.str());
  double omega = 0, w = 0, scale = 0, v = 0, sine = 0;
  while (in >> omega >> w >> scale >> v) sine += v;
  EXPECT_NEAR(sine, 0.05 + 0.05 - 0.07 + 0.01, 1e-15);
}

// A negative ground-state shift must not fold the two sides of the edge or spoil resolution near W=0.
TEST(TDNRG, WorkDistribution) { // NOLINT
  const WorkOrigins origins{{-1.0}, {}};
  WorkDistribution work(10, origins.zero);
  work.add(origins, 0, 0, 0.1);
  work.add(origins, 0, 0.0001, 0.1);
  work.add(origins, 0.0001, 0, 0.1);
  work.add(origins, 1, 0, 0.1);
  work.add(origins, 1, 0.01, 0.1);
  work.add(origins, 1.01, 0, 0.1);
  work.add(origins, 2.0, 0, 0.1);
  work.add(origins, 2.2, 0, 0.3);
  work.add(origins, 0, 4.0, 0);
  const auto lines = work.lines();
  const std::vector<double> expected{-1.0001, -1.0, -0.9999, -0.01, 0.0, 0.01, 1.15};
  ASSERT_EQ(lines.size(), expected.size());
  for (const auto i : range0(lines.size())) {
    EXPECT_NEAR(lines[i].W, expected[i], 1e-15);
    EXPECT_NEAR(lines[i].p, i + 1 == lines.size() ? 0.4 : 0.1, 1e-15);
  }
  EXPECT_THROW(work.add(origins, 1.5, 0, -1.0), std::runtime_error);
}

TEST(TDNRG, WorkResolvesBothOrigins) {
  const double gap = std::ldexp(1., -55);
  const double t = std::acos(-1.) / gap;
  for (const double shift : {0., -0.375, -1.}) {
    const WorkOrigins origins{{shift}, {}};
    WorkDistribution work(100, origins.zero);
    work.add(origins, gap, 0., 0.5);
    work.add(origins, 0., 0., 0.5);
    const auto lines = work.lines();
    ASSERT_EQ(lines.size(), 2u);
    EXPECT_EQ(lines[0].x, 0.);
    EXPECT_EQ(lines[1].x, gap);
    EXPECT_LT(std::norm(work.amplitude(lines, t)), 1e-30);
    EXPECT_LT(std::abs(work.amplitude(lines, 1.) - std::polar(1., -shift)), 1e-15);
  }
  // Cancellation between an order-one excitation and the ground-energy difference near W=0.
  const WorkOrigins origins{{-1.}, {}};
  WorkDistribution work(100, origins.zero);
  work.add(origins, 1., gap, 0.5);
  work.add(origins, 1., 0., 0.5);
  const auto lines = work.lines();
  ASSERT_EQ(lines.size(), 2u);
  EXPECT_EQ(lines[0].W, -gap);
  EXPECT_EQ(lines[1].W, 0.);
  EXPECT_LT(std::norm(work.amplitude(lines, t)), 1e-30);
}

TEST(TDNRG, WorkShellShifts) {
  const double gap = std::ldexp(1., -55);
  Params P;
  P.Ninit = 1;
  P.Nmax = 3;
  Stats<double> stats(P, {}, -1.375);
  stats.abs_Egs[1] = -1.;
  stats.abs_Egs[2] = -2 * gap;
  const auto origins = work_origins(P, {0., -1., -1., -gap}, stats);
  EXPECT_EQ(origins[1].zero.hi, -0.375);
  EXPECT_EQ(origins[1].edge.hi, gap);
  EXPECT_EQ(origins[2].zero.hi, -0.375);
  EXPECT_EQ(origins[2].zero.lo, -gap);
  EXPECT_EQ(origins[2].edge.hi, 0.);
  auto to_final = origins[1], to_initial = origins[1];
  to_final.shift(-2 * gap);
  to_initial.shift(gap);
  EXPECT_EQ(to_final.edge.hi, -gap);
  EXPECT_EQ(to_initial.edge.hi, 2 * gap);
}

TEST(TDNRG, WorkEdgePhaseAtLongTimes) {
  // The exact product is t + 12. Rounding the product of the two leading doubles gives t + 16.
  const double t = std::ldexp(1.5, 55);
  const WorkOrigins origins{{std::nextafter(1., 2.)}, {}};
  WorkDistribution work(100, origins.zero);
  work.add(origins, 0., 0., 1.);
  const auto expected = std::polar(1., -t) * std::polar(1., -12.);
  EXPECT_LT(std::abs(work.amplitude(work.lines(), t) - expected), 1e-14);
}

TEST(TDNRG, SeedVectorsFile) { // NOLINT
  const auto saved_invdim = Invar::invdim;
  Invar::invdim = 2; // two quantum numbers (Q, 2S+1), as set by the QS symmetry in the solver
  {
    std::ofstream F("tdnrg_seed_test.vec");
    F << "# comment\nbasis 17\ndata 23\nsubspaces 2\n-1 2\n1\n0\n1\n0 1\n2\n0 0.5\n0.6 0.8\n-0.8 0.6\n";
  }
  const auto seed = read_seed_vectors("tdnrg_seed_test.vec");
  EXPECT_EQ(seed.basis, 17u);
  EXPECT_EQ(seed.data, 23u);
  ASSERT_EQ(seed.vectors.size(), 2u);
  const auto &V = seed.vectors.at(Invar(0, 1));
  EXPECT_DOUBLE_EQ(V(1, 0), -0.8);
  EXPECT_DOUBLE_EQ(seed.vectors.at(Invar(-1, 2))(0, 0), 1.0);
  {
    std::ofstream F("tdnrg_seed_test.vec");
    F << "basis 1\ndata 2\nsubspaces 1\n0 1\n2\n0 1\n1 0\n";
  }
  EXPECT_THROW(read_seed_vectors("tdnrg_seed_test.vec"), std::runtime_error);
  EXPECT_THROW(read_seed_vectors("no_such_seed.vec"), std::runtime_error);
  std::remove("tdnrg_seed_test.vec");
  Invar::invdim = saved_invdim;
}

// Spectral weights: a cell stores W exp(-i Omega t)/(omega - x + i eta) for Omega of both signs and complex W. The
// integral sum Re[W e^{-i Omega t}] and the cell sums (ac, as, bs, bc) reproduce Re and -Im of W e^{-i Omega t}.
TEST(TDNRG, SpectralCells) { // NOLINT
  TDNRGSpectral spec(1000000);
  struct Term { double x, Omega; std::complex<double> W; };
  const std::vector<Term> terms{{0.3, 0.02, {0.2, 0.05}}, {0.3, -0.02, {0.1, -0.03}}, {-0.7, 0.0, {0.4, 0.0}},
                                {1e-13, 0.11, {0.05, 0.02}}, {-0.2, 1e-14, {0.25, 0.0}}};
  for (const auto &x : terms) spec.add(x.x, x.Omega, x.W, 1e-12);
  EXPECT_EQ(spec.size(), 4u); // the first two share the cell (0.3, 0.02); Omega = 1e-14 is static
  for (const double t : {0.0, 1.0, 37.0, 900.0}) {
    double expected = 0;
    for (const auto &x : terms) expected += std::real(x.W * std::exp(std::complex<double>(0, -(std::abs(x.Omega) > 1e-12 ? x.Omega : 0.0) * t)));
    EXPECT_NEAR(spec.weight(t), expected, 1e-12) << "t=" << t;
  }
  std::ostringstream S;
  spec.write(S);
  std::istringstream in(S.str());
  double x = 0, o = 0, ac = 0, as = 0, bs = 0, bc = 0;
  size_t rows = 0;
  while (in >> x >> o >> ac >> as >> bs >> bc) {
    rows++;
    if (std::abs(x - 0.3) < 1e-9) { // a(t) = ac cos + as sin = Re sum W e^{-i Omega t}; b(t) = bs sin + bc cos = -Im
      EXPECT_NEAR(o, 0.02, 1e-15);
      const double t = 13.0;
      const auto z = std::complex<double>(0.2, 0.05) * std::exp(std::complex<double>(0, -0.02 * t)) +
                     std::complex<double>(0.1, -0.03) * std::exp(std::complex<double>(0, 0.02 * t));
      EXPECT_NEAR(ac * std::cos(o * t) + as * std::sin(o * t), z.real(), 1e-14);
      EXPECT_NEAR(bs * std::sin(o * t) + bc * std::cos(o * t), -z.imag(), 1e-14);
    }
    if (x == 0.0) { // x below the tolerance: zero bin of x
      EXPECT_NEAR(o, 0.11, 1e-15);
    }
  }
  EXPECT_EQ(rows, 4u);
}
