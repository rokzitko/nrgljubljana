#include <gtest/gtest.h>

#include <cmath>
#include <complex>
#include <filesystem>
#include <fstream>
#include <vector>

#include <core.hpp>

namespace {
using namespace NRG;

// Reference: the linear scan that Bins used before the binary search (accumulation grid). Adds the weight to a copy
// of the bins.
Spikes<double> linear_scan(Spikes<double> bins, const double energy, const double weight) {
  for (size_t i = 0; i + 1 < bins.size(); i++) {
    auto &[e1, w1] = bins[i];
    auto &[e2, w2] = bins[i + 1];
    if (e1 <= energy && energy <= e2) {
      const auto dx = e2 - e1;
      if (dx != 0.0) {
        const auto reldist = (energy - e1) / dx;
        w1 += (1.0 - reldist) * weight;
        w2 += reldist * weight;
      } else {
        w1 += 0.5 * weight;
        w2 += 0.5 * weight;
      }
      break;
    }
  }
  return bins;
}

void expect_same(const Spikes<double> &a, const Spikes<double> &b) {
  ASSERT_EQ(a.size(), b.size());
  for (size_t i = 0; i < a.size(); i++) {
    EXPECT_EQ(a[i].first, b[i].first);
    EXPECT_EQ(a[i].second, b[i].second) << "bin " << i;
  }
}

// The binary search on the accumulation grid selects the same interval as the linear scan, including energies on
// grid points, below the grid, and above it.
TEST(Bins, AccumulationGridMatchesLinearScan) {
  Params P;
  P.emin = 1e-6;
  P.emax = 2.0;
  P.bins = 20;
  P.accumulation = 0.3;
  P.linstep = 0.05;
  P.discard_immediately = 0.0;
  Bins<double> grid(P);
  const Spikes<double> empty = grid.bins;
  std::vector<double> energies{0.0, -1.0, 1e-300, 3.0, 1e9, std::nan("")};
  for (const auto &[e, w] : empty) energies.push_back(e);
  for (size_t i = 0; i + 1 < empty.size(); i++) energies.push_back(0.5 * (empty[i].first + empty[i + 1].first));
  for (double e = 1e-7; e < 4.0; e *= 1.37) energies.push_back(e);
  for (const auto e : energies) {
    Bins<double> b(P);
    b.add(e, 1.25);
    SCOPED_TRACE(e);
    expect_same(b.bins, linear_scan(empty, e, 1.25));
  }
}

// One located slot gives the same result as separate additions.
TEST(Bins, SlotSharedBetweenBinnings) {
  Params P;
  P.emin = 1e-6;
  P.emax = 2.0;
  P.bins = 10;
  P.discard_immediately = 0.0;
  for (const double e : {1e-8, 3.3e-4, 0.123, 1.9, 5.0, -0.2}) {
    ChainBinning<double> a(P), b(P), c(P), d(P);
    const auto slot = a.locate(e);
    a.add(slot, 0.7, 2.0);
    b.add(slot, -0.3, 2.0);
    c.add(e, 2.0 * 0.7);
    d.add(e, 2.0 * -0.3);
    EXPECT_EQ(a.total_weight(), c.total_weight());
    EXPECT_EQ(b.total_weight(), d.total_weight());
  }
}

template<scalar S>
void check_binary_records(const std::complex<double> weight) {
  Params P;
  P.savebins = true;
  P.broaden = false;
  P.emin = 0.1;
  P.emax = 1.0;
  P.bins = 1;
  const Workdir dir{std::filesystem::temp_directory_path().string()};
  const auto file = std::filesystem::path(dir.get()) / "spectrum";
  for (const bool reim : {false, true}) {
    SCOPED_TRACE(reim);
    P.reim = reim;
    ChainBinning<S> peaks(P);
    peaks.add(1.0, weight);
    peaks.add(-1.0, -weight);
    SpectrumRealFreq<S> spectrum("A-B", "FDM", file.string(), P);
    spectrum.mergeCFS(peaks);
    spectrum.save();
    std::vector<double> expected{1.0, weight.real()};
    if (reim) expected.push_back(weight.imag());
    expected.insert(expected.end(), {-1.0, -weight.real()});
    if (reim) expected.push_back(-weight.imag());
    std::ifstream input(file.string() + ".bin", std::ios::binary);
    std::vector<double> actual(expected.size());
    ASSERT_TRUE(input.read(reinterpret_cast<char *>(actual.data()), actual.size() * sizeof(double)));
    EXPECT_EQ(actual, expected);
    EXPECT_EQ(input.peek(), std::char_traits<char>::eof());
    EXPECT_FALSE(std::filesystem::exists(file.string() + ".h5"));
  }
}

TEST(Bins, NativeRecordsWithAndWithoutImaginaryWeights) {
  check_binary_records<double>(1.25);
  check_binary_records<std::complex<double>>({1.25, -0.5});
}

} // namespace
