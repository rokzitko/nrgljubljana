#include <cmath>
#include <complex>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include <gtest/gtest.h>
#include <impurity_entanglement.hpp>

using namespace NRG;
using namespace std::complex_literals;

TEST(ImpurityEntropy, CoherentPair) { // NOLINT
  // (|0> + i |2>)/sqrt(2) is pure. Throwing away the imaginary part would give ln 2.
  std::map<std::string, std::complex<double>> values{{"P0", 0.5}, {"P1", 0.0}, {"P2", 0.5}, {"pair_d", -0.5i}};
  const auto measure = [&] {
    return impurity_entropy({}, *find_symmetry_traits("SPSU2"), 1, [&](const auto &name) { return values.at(name); });
  };
  const auto pure = measure();
  EXPECT_DOUBLE_EQ(pure.entropy, 0.0);
  EXPECT_EQ(pure.eigenvalues, (std::vector<double>{1, 0, 0, 0}));
  values["pair_d"] = 0.0;
  EXPECT_DOUBLE_EQ(measure().entropy, std::log(2.0));
  values["pair_d"] = 0.51;
  EXPECT_THROW(measure(), std::runtime_error); // trace one, but not positive semidefinite
}

TEST(ImpurityEntropy, ProjectorChecks) { // NOLINT
  std::map<std::string, double> values{{"P0", 1.0}, {"P1", 0.0}, {"P2", -1e-15}};
  const auto measure = [&] {
    return impurity_entropy({}, *find_symmetry_traits("QS"), 1, [&](const auto &name) { return values.at(name); });
  };
  EXPECT_DOUBLE_EQ(measure().entropy, 0.0);
  values["P2"] = 0.1;
  EXPECT_THROW(measure(), std::runtime_error);
  values["P0"] = 0.5;
  values["P2"] = std::numeric_limits<double>::quiet_NaN();
  EXPECT_THROW(measure(), std::runtime_error);
}
