#include <gtest/gtest.h>

#include "../../../tools/common/star_length.hpp"

using NRG::Tools::default_star_length;

TEST(StarLength, default_number_of_intervals) {
  EXPECT_EQ(default_star_length(1, false), 80U);
  EXPECT_EQ(default_star_length(40, false), 80U);
  EXPECT_EQ(default_star_length(41, false), 82U);
}

TEST(StarLength, default_with_a_hard_gap) {
  EXPECT_EQ(default_star_length(1, true), 2U);
  EXPECT_EQ(default_star_length(41, true), 82U);
}
