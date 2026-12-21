#include <cmath>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "test_common.hpp"
#include <td_truncation.hpp>

using namespace NRG;

using Levels = std::vector<std::pair<double, double>>; // (beta*E, multiplicity)

// Two-level system: computed ground state, missing doublet at beta*E = 1.
TEST(TDTruncation, TwoLevels) { // NOLINT
  const auto r = evaluate_td_truncation({{0.0, 1.0}}, {{1.0, 2.0}});
  const auto shifted = evaluate_td_truncation({{1200., 1.}}, {{1201., 2.}});
  EXPECT_DOUBLE_EQ(r.w, shifted.w);
  EXPECT_DOUBLE_EQ(r.dS, shifted.dS);
  EXPECT_DOUBLE_EQ(r.dC, shifted.dC);
  const double q = 2 * std::exp(-1.0), Z = 1 + q;
  EXPECT_NEAR(r.w, q / Z, 1e-15);
  EXPECT_NEAR(r.dS, q / Z + std::log(Z), 1e-15);            // S = <beta E> + ln Z, S(computed) = 0
  EXPECT_NEAR(r.dC, q / Z - std::pow(q / Z, 2), 1e-15);     // C = <(beta E)^2> - <beta E>^2, C(computed) = 0
}

// Nothing missing, or nothing computed: no estimate.
TEST(TDTruncation, EmptyInput) { // NOLINT
  const auto none = evaluate_td_truncation({{0.0, 1.0}, {2.0, 3.0}}, {});
  EXPECT_EQ(none.w, 0.0);
  EXPECT_EQ(none.dS, 0.0);
  EXPECT_EQ(none.dC, 0.0);
  EXPECT_EQ(evaluate_td_truncation({}, {{1.0, 1.0}}).w, 0.0);
}

// Splitting a level into degenerate copies changes nothing; far-away missing states give exponentially small changes.
TEST(TDTruncation, MultiplicityAndHighLevels) { // NOLINT
  const Levels present{{0.0, 2.0}, {0.7, 3.0}};
  const auto a = evaluate_td_truncation(present, {{2.0, 4.0}});
  const auto b = evaluate_td_truncation(present, {{2.0, 1.0}, {2.0, 3.0}});
  EXPECT_NEAR(a.w, b.w, 1e-15);
  EXPECT_NEAR(a.dS, b.dS, 1e-15);
  EXPECT_NEAR(a.dC, b.dC, 1e-15);
  const auto far = evaluate_td_truncation(present, {{30.0, 4.0}});
  EXPECT_LT(far.w, 1e-12);
  EXPECT_LT(far.dS, 1e-10);
  EXPECT_GT(far.dS, 0.0); // adding states raises the entropy
}
