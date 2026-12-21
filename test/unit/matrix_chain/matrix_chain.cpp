#include <gtest/gtest.h>

#include <array>
#include <bit>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

#include "matrix-chain.hpp"
#include "nrg-lib.hpp"
#include "symmetry_traits.hpp"

namespace {
namespace fs = std::filesystem;
using NRG::MatrixChain::Complex;
using NRG::MatrixChain::Matrix;

void block(std::ostream &out, char kind, std::size_t n, const Matrix &matrix, bool complex = true) {
  for (Eigen::Index i = 0; i < matrix.rows(); ++i)
    for (Eigen::Index j = 0; j < matrix.cols(); ++j) {
      out << kind << ' ' << n << ' ' << i+1 << ' ' << j+1 << ' ' << matrix(i,j).real();
      if (complex) out << ' ' << matrix(i,j).imag();
      out << '\n';
    }
}

class MatrixChainTest : public testing::Test {
 protected:
  NRG::Workdir work{fs::temp_directory_path().string(), true};
  const fs::path directory{work.get()};
  const fs::path file = directory / "chain.dat";

  void write_chain(std::size_t modes, const Matrix &e, const Matrix &t, const Matrix &d = {}, const Matrix &a = {},
                   std::string_view extra = {}) {
    std::ofstream out(file);
    out << std::setprecision(17) << "# mixchain Wilson chain\n# channels=" << modes
        << " Nmax=1 z=1 Lambda=2 bandrescale=1 complex=1 version=2\n";
    block(out, 'E', 1, e);
    block(out, 'T', 0, t);
    block(out, 'D', 1, d);
    block(out, 'A', 0, a);
    out << extra;
  }
};

TEST_F(MatrixChainTest, AcceptsAllRegisteredSymmetriesAndRejectsBrokenHermiticity) {
  for (const auto &traits : NRG::symmetry_traits) {
    SCOPED_TRACE(traits.name);
    const auto maximum = traits.chmax ? traits.chmax : std::max(std::size_t{2}, traits.chmin);
    for (auto channels = traits.chmin; channels <= maximum; ++channels) {
      const auto modes = channels * traits.spins;
      const Matrix e = Matrix::Zero(modes, modes);
      const Matrix t = 0.25 * Matrix::Identity(modes, modes);
      write_chain(modes, e, t);
      EXPECT_NO_THROW(static_cast<void>(NRG::MatrixChain::read(file.string(), std::string(traits.name), channels, traits.spins, 0, false)));
      write_chain(modes, e, t, {}, {}, "T 0 1 1 0 0\n");
      EXPECT_THROW(static_cast<void>(NRG::MatrixChain::read(file.string(), std::string(traits.name), channels, traits.spins, 0, false)),
                   std::invalid_argument);
      auto broken = e;
      broken(0,0) = Complex(0,0.01);
      write_chain(modes, broken, t);
      EXPECT_THROW(static_cast<void>(NRG::MatrixChain::read(file.string(), std::string(traits.name), channels, traits.spins, 0, false)),
                   std::invalid_argument);
    }
  }
}

TEST_F(MatrixChainTest, HeaderVersionAndGauge) {
  const auto read_with = [&](std::string_view header) {
    std::ofstream out(file);
    out << "# mixchain Wilson chain\n# channels=1 Nmax=1 z=1 Lambda=2 bandrescale=1 complex=0 " << header << "\n"
        << "V 0 1 1 0.5\nE 1 1 1 0.1\nT 0 1 1 0.25\n";
    out.close();
    return NRG::MatrixChain::read(file.string(), "QS", 1, 2, 0, false);
  };
  const auto message = [&](std::string_view header) {
    try {
      static_cast<void>(read_with(header));
    } catch (const std::invalid_argument &error) {
      return std::string(error.what());
    }
    return std::string("accepted");
  };
  EXPECT_NO_THROW(static_cast<void>(read_with("gauge=polar")));
  EXPECT_NO_THROW(static_cast<void>(read_with("version=1 gauge=polar")));
  EXPECT_NO_THROW(static_cast<void>(read_with("version=2")));
  EXPECT_NE(message("version=2 gauge=physical").find("version 2 has no gauge field"), std::string::npos);
  EXPECT_NE(message("gauge=nambu").find("chain_version=2"), std::string::npos);
  EXPECT_NE(message("version=1").find("missing header field gauge"), std::string::npos);
  EXPECT_NE(message("version=3").find("unsupported version 3"), std::string::npos);

  const auto chain = read_with("version=2");
  ASSERT_EQ(chain.coupling.rows(), 2);
  EXPECT_EQ(chain.coupling(0,0), Complex(0.5));
  EXPECT_EQ(chain.coupling(1,1), Complex(0.5));
  EXPECT_EQ(chain.coupling(0,1), Complex(0.0));
}

TEST_F(MatrixChainTest, ValidatesSymmetryAndInterleavingOnEverySuppliedBlock) {
  Matrix e = Matrix::Zero(2, 2), t = 0.25 * Matrix::Identity(2, 2);
  e(0,0) = 1e-14;
  write_chain(2, e, t);
  const auto chain = NRG::MatrixChain::read(file.string(), "QS", 1, 2, 0, false);
  EXPECT_EQ(chain.onsite[1](0,0), chain.onsite[1](1,1));
  e(0,0) = 1e-10;
  write_chain(2, e, t);
  EXPECT_THROW(static_cast<void>(NRG::MatrixChain::read(file.string(), "QS", 1, 2, 0, false)), std::invalid_argument);

  // The terminal hopping does not enter the calculation, but it breaks spin SU(2).
  write_chain(2, Matrix::Zero(2,2), t, {}, {}, "T 1 1 1 0.2 0\nT 1 1 2 0 0\nT 1 2 1 0 0\nT 1 2 2 0.1 0\n");
  EXPECT_THROW(static_cast<void>(NRG::MatrixChain::read(file.string(), "QS", 1, 2, 0, false)), std::invalid_argument);

  e.setZero();
  t(0,1) = Complex(0.1,0.2); // a reduced two-channel, spin-independent chain
  write_chain(2, e, t);
  EXPECT_NO_THROW(static_cast<void>(NRG::MatrixChain::read(file.string(), "QS", 2, 2, 0, false)));
  EXPECT_THROW(static_cast<void>(NRG::MatrixChain::read(file.string(), "QS", 2, 2, 0, true)), std::invalid_argument);
}

Matrix creator(unsigned mode, unsigned modes) {
  const unsigned dim = 1U << modes;
  const unsigned bit = 1U << mode;
  Matrix result = Matrix::Zero(dim, dim);
  for (unsigned ket = 0; ket < dim; ++ket)
    if (!(ket & bit))
      result(ket | bit, ket) = std::popcount(ket & (bit-1)) % 2 == 0 ? 1. : -1.;
  return result;
}

void write_none_seed(const fs::path &data) {
  std::ofstream out(data);
  out << "# symtype  NONE\n#!9\n1 1 1\n0\n4\n0 0 0 0\n";
  const Matrix up = creator(0, 2), down = creator(1, 2);
  const std::array<Matrix,4> f{down, up, down.adjoint(), up.adjoint()};
  for (std::size_t i = 0; i < f.size(); ++i)
    out << "f 0 " << i << "\n1\n0 0\n" << f[i].real() << '\n';
  out << "e\n0\n";
}

TEST_F(MatrixChainTest, ComplexRunFromRealSeedMatchesIndependentFockSpace) {
  if (!NRG::symmetry_set_ALL) GTEST_SKIP() << "The independent Fock-space check uses NONE";
  Matrix e(2,2), t(2,2), d = Matrix::Zero(2,2), a(2,2);
  e << 0.2, Complex(0.13,0.27), Complex(0.13,-0.27), -0.07;
  t << Complex(0.31,0.2), Complex(-0.15,0.09), 0.08, Complex(0.2,-0.24);
  d(0,1) = Complex(0.12,0.19);
  d(1,0) = -d(0,1);
  a << Complex(0.08,0.19), 0.022, Complex(-0.13,0.23), -0.11;
  write_chain(2, e, t, d, a);
  write_none_seed(directory / "data");
  std::ofstream(directory / "param") << "[param]\nsymtype=NONE\nchain_file=chain.dat\nNmax=1\n"
    "keep=256\ncalc0=false\nabsolute=true\ndata_has_rescaled_energies=false\ndumpannotated=256\ndumpgroups=false\n"
    "dumpscaled=false\ndumpabs=true\ndumpprecision=16\ndiag=dsyevd\n";

  ASSERT_NO_THROW(NRG::run_nrg(directory.string(), directory.string()));
  ASSERT_TRUE(fs::exists(directory / "DONE"));

  const std::array<Matrix,4> f{creator(0,4), creator(1,4), creator(2,4), creator(3,4)};
  Matrix h = Matrix::Zero(16, 16), hc = Matrix::Zero(16, 16);
  for (unsigned i = 0; i < 2; ++i)
    for (unsigned j = 0; j < 2; ++j) {
      h += e(i,j) * f[i+2] * f[j+2].adjoint();
      hc += 0.5 * d(i,j) * f[i+2] * f[j+2] + t(i,j) * f[i+2] * f[j].adjoint() + a(i,j) * f[i+2] * f[j];
    }
  h += hc + hc.adjoint();
  const Eigen::SelfAdjointEigenSolver<Matrix> reference(h, Eigen::EigenvaluesOnly);
  ASSERT_EQ(reference.info(), Eigen::Success);

  std::ifstream annotated(directory / "annotated.dat");
  std::vector<double> energies;
  for (std::string line; std::getline(annotated, line);) {
    std::istringstream row(line);
    if (double energy{}; row >> energy) energies.push_back(energy);
  }
  ASSERT_EQ(energies.size(), 16);
  for (std::size_t i = 0; i < energies.size(); ++i)
    EXPECT_NEAR(energies[i], reference.eigenvalues()(i), 2e-13);
}

} // namespace
