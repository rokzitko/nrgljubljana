#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <complex>
#include <filesystem>
#include <fstream>
#include <limits>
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

double first_moment(const Spikes<double> &bins) {
  double sum = 0.0;
  for (const auto &[e, w] : bins) sum += e * std::real(w);
  return sum;
}

// Without emax the grid is extended to the peak, and the bins below the initial end do not change.
void check_extension(const double accumulation) {
  Params P;
  P.emin = 1e-3;
  P.bins = 100;
  P.accumulation = accumulation;
  P.linstep = accumulation / 10;
  const Bins<double> initial(P);
  const auto last = initial.bins.back().first;
  ASSERT_GT(last, 1.0);
  for (const double e : {0.5 * last, last, 1.0001 * last, 3.7 * last, 1e3 * last}) {
    SCOPED_TRACE(e);
    Bins<double> b(P);
    b.add(0.5, 0.25);
    b.add(e, 0.75);
    EXPECT_NEAR(std::real(b.total_weight()), 1.0, 1e-14);
    // Exact for division in proportion to the energy, quadratic in the bin width for the logarithmic grid.
    EXPECT_NEAR(first_moment(b.bins) - 0.25 * 0.5, 0.75 * e, 1e-4 * e);
    EXPECT_GE(b.bins.back().first, e);
    EXPECT_LT(b.bins.back().first, 11.0 * std::max(e, last));
    EXPECT_EQ(b.bins.size() == initial.bins.size(), e <= last);
    for (size_t i = 0; i < initial.bins.size(); i++) EXPECT_EQ(b.bins[i].first, initial.bins[i].first);
    for (size_t i = 0; i + 1 < b.bins.size(); i++) EXPECT_LT(b.bins[i].first, b.bins[i + 1].first);

    // Bins with different numbers of points can be merged in both orders.
    Bins<double> below(P), sum(P);
    below.add(0.5, 1.0);
    sum.merge(below);
    sum.merge(b);
    b.merge(below);
    expect_same(sum.bins, b.bins);
    EXPECT_NEAR(std::real(sum.total_weight()), 2.0, 1e-14);
  }
}

TEST(Bins, GridExtendsToHighestPeak) {
  check_extension(0.0);
  check_extension(0.3);
}

TEST(Bins, GridDoesNotExtendWithoutNeed) {
  Params P;
  P.emin = 1e-3;
  P.bins = 100;
  const Bins<double> initial(P);
  const auto last = initial.bins.back().first;
  Bins<double> negligible(P);
  negligible.add(1e10 * last, 1e-20); // below discard_immediately
  EXPECT_EQ(negligible.bins.size(), initial.bins.size());
  Bins<double> infinite(P);
  infinite.add(std::numeric_limits<double>::infinity(), 0.0);
  EXPECT_EQ(infinite.bins.size(), initial.bins.size());
  // With emax the weight above the grid goes to the last bin.
  P.emax = 10.0;
  Bins<double> fixed(P);
  const auto size = fixed.bins.size();
  fixed.add(100.0, 1.0);
  EXPECT_EQ(fixed.bins.size(), size);
  EXPECT_EQ(fixed.bins.back().second, 1.0);
}

// A slot above the initial grid is valid for extended and for initial grids, and for each sign of the energy.
TEST(Bins, SlotAboveGridIsShared) {
  Params P;
  P.emin = 1e-3;
  P.bins = 100;
  P.discard_immediately = 0.0;
  const auto e = 20.0 * Bins<double>(P).bins.back().first;
  for (const double energy : {e, -e}) {
    ChainBinning<double> a(P), b(P);
    a.add(10.0 * energy, 1.0); // extends only a
    const auto slot = a.locate(energy);
    a.add(slot, 0.7, 2.0);
    b.add(slot, 0.7, 2.0);
    EXPECT_NEAR(std::real(a.total_weight()), 2.4, 1e-14);
    EXPECT_NEAR(std::real(b.total_weight()), 1.4, 1e-14);
    SpectrumRealFreq<double> spectrum("A-B", "FDM", "unused", P);
    EXPECT_NO_THROW(spectrum.mergeCFS(b));
    EXPECT_NO_THROW(spectrum.mergeCFS(a));
    EXPECT_NO_THROW(spectrum.mergeCFS(b));
  }
}

// The sensitivity bins above the initial grid have the energies and weights of the ordinary bins.
TEST(Bins, SensitivityAboveGrid) {
  Params P;
  P.emin = 1e-3;
  P.bins = 100;
  P.adaptive_broadening = true;
  P.savebins = true;
  P.broaden = false;
  P.discard_trim = 0.0;
  const Workdir dir{std::filesystem::temp_directory_path().string()};
  const auto file = std::filesystem::path(dir.get()) / "spectrum";
  const auto e = 20.0 * Bins<double>(P).bins.back().first;
  ChainBinning<double> peaks(P, true);
  peaks.add(peaks.locate(e, 0.5 * e), 0.6, 1.0);
  peaks.add(peaks.locate(-e, 0.5 * e), 0.4, 1.0);
  SpectrumRealFreq<double> spectrum("A-B", "FDM", file.string(), P, true);
  spectrum.mergeCFS(peaks);
  spectrum.save();
  const auto saved = SpectrumFile::read(file.string() + ".h5", true);
  double weight = 0.0, moment = 0.0;
  for (size_t i = 0; i < saved.sensitivities.bins.size(); i += 3) {
    weight += saved.sensitivities.bins[i + 2];
    moment += saved.sensitivities.bins[i] * saved.sensitivities.bins[i + 2];
  }
  EXPECT_NEAR(weight, 1.0, 1e-14);
  EXPECT_NEAR(moment, 0.2 * e, 1e-4 * e);
  double ordinary = 0.0;
  for (size_t i = 0; i < saved.bins.size(); i += 2) ordinary += saved.bins[i] * saved.bins[i + 1];
  EXPECT_NEAR(ordinary, moment, 1e-12 * e);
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
