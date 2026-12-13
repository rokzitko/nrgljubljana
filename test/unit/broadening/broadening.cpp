#include <gtest/gtest.h>

#include <cmath>
#include <cstddef>

#include <broadening.hpp>

namespace {

template<typename Function>
double midpoint_integral(Function function, const double lower, const double upper,
                         const std::size_t intervals) {
  const auto width = (upper - lower) / static_cast<double>(intervals);
  auto sum = 0.0;
  for (std::size_t i = 0; i < intervals; ++i) {
    const auto frequency = lower + (static_cast<double>(i) + 0.5) * width;
    sum += function(frequency);
  }
  return sum * width;
}

} // namespace

TEST(Broadening, base_kernels) { // NOLINT
  using namespace NRG::Broadening;

  constexpr double alpha = 0.3;
  constexpr double omega0 = 0.1;
  constexpr double peak = 0.2;

  EXPECT_EQ(log_gaussian(-0.1, peak, alpha), 0.0);
  EXPECT_EQ(log_gaussian(0.1, 0.0, alpha), 0.0);
  EXPECT_EQ(log_gaussian(0.0, peak, alpha), 0.0);
  EXPECT_EQ(log_gaussian(0.0, -peak, alpha), 0.0);
  EXPECT_EQ(crossover(0.0, alpha, omega0), 0.0);
  EXPECT_DOUBLE_EQ(gaussian(peak, peak, omega0), 1.0 / (omega0 * sqrt_pi));
  EXPECT_DOUBLE_EQ(crossover(omega0, alpha, omega0), 1.0);
  EXPECT_DOUBLE_EQ(crossover(2.0 * omega0, alpha, omega0), 1.0);
}

TEST(Broadening, hybrid_kernel_at_zero_frequency) { // NOLINT
  using namespace NRG::Broadening;

  constexpr double alpha = 0.3;
  constexpr double omega0 = 0.1;
  constexpr double peak = 0.08;

  EXPECT_DOUBLE_EQ(hybrid_kernel(0.0, peak, alpha, omega0, CrossoverMode::output_frequency),
                   gaussian(0.0, peak, omega0));
  EXPECT_DOUBLE_EQ(hybrid_kernel(0.0, peak, alpha, omega0, CrossoverMode::peak_frequency),
                   (1.0 - crossover(peak, alpha, omega0)) * gaussian(0.0, peak, omega0));
  EXPECT_DOUBLE_EQ(hybrid_kernel(0.0, 0.0, alpha, omega0, CrossoverMode::peak_frequency),
                   gaussian(0.0, 0.0, omega0));
}

TEST(Broadening, crossover_mode_selects_frequency) { // NOLINT
  using namespace NRG::Broadening;

  constexpr double output = 0.03;
  constexpr double peak = 0.2;
  constexpr double alpha = 0.3;
  constexpr double omega0 = 0.1;

  const auto log_part = log_gaussian(output, peak, alpha);
  const auto gaussian_part = gaussian(output, peak, omega0);
  const auto output_h = crossover(output, alpha, omega0);
  const auto peak_h = crossover(peak, alpha, omega0);

  EXPECT_DOUBLE_EQ(hybrid_kernel(output, peak, alpha, omega0, CrossoverMode::output_frequency),
                   blend(log_part, gaussian_part, output_h));
  EXPECT_DOUBLE_EQ(hybrid_kernel(output, peak, alpha, omega0, CrossoverMode::peak_frequency),
                   blend(log_part, gaussian_part, peak_h));
  EXPECT_NE(output_h, peak_h);
}

TEST(Broadening, shifted_accumulation_coordinates) { // NOLINT
  using namespace NRG::Broadening;

  constexpr double alpha = 0.3;
  constexpr double accumulation = 0.2;

  EXPECT_DOUBLE_EQ(log_gaussian(0.5, 0.4, alpha, accumulation),
                   log_gaussian(0.3, 0.2, alpha));
  EXPECT_DOUBLE_EQ(log_gaussian(-0.5, -0.4, alpha, accumulation),
                   log_gaussian(-0.3, -0.2, alpha));
  // A peak beyond the accumulation point has no weight inside the gap.
  EXPECT_EQ(log_gaussian(0.1, 0.4, alpha, accumulation), 0.0);
  EXPECT_EQ(log_gaussian(-0.2, -0.4, alpha, accumulation), 0.0);
  // A peak inside the gap keeps the unshifted kernel.
  EXPECT_DOUBLE_EQ(log_gaussian(0.3, 0.1, alpha, accumulation),
                   log_gaussian(0.3, 0.1, alpha));
}

TEST(Broadening, shifted_accumulation_keeps_unit_weight_outside_gap) { // NOLINT
  using namespace NRG::Broadening;

  constexpr double alpha = 0.3;
  constexpr double accumulation = 0.1;
  constexpr double omega0 = 1e-6;
  // In s=log(|omega|-a) the kernel is a Gaussian times exp(s), so the
  // trapezoidal rule on a uniform grid converges spectrally.
  for (const double peak : {accumulation * (1 + 1e-4), 1.1 * accumulation, -2 * accumulation}) {
    const double distance = std::abs(peak) - accumulation;
    const double sign = peak > 0 ? 1.0 : -1.0;
    constexpr std::size_t points = 4000;
    const double first = std::log(distance) - 14 * alpha, step = 28 * alpha / points;
    double outside = 0.0;
    for (std::size_t i = 0; i <= points; ++i) {
      const double s = first + static_cast<double>(i) * step;
      outside += hybrid_kernel(sign * (accumulation + std::exp(s)), peak, alpha, omega0, CrossoverMode::peak_frequency,
                               accumulation) * std::exp(s) * step;
    }
    EXPECT_NEAR(outside, 1.0, 1e-12);
    for (std::size_t i = 0; i <= 100; ++i) {
      const double output = sign * accumulation * static_cast<double>(i) / 100;
      EXPECT_EQ(hybrid_kernel(output, peak, alpha, omega0, CrossoverMode::peak_frequency, accumulation), 0.0);
    }
  }
}

TEST(Broadening, peak_frequency_mode_conserves_full_axis_weight) { // NOLINT
  using namespace NRG::Broadening;

  constexpr double peak = 0.05;
  constexpr double alpha = 0.3;
  constexpr double omega0 = 0.1;
  constexpr std::size_t intervals = 200000;

  const auto normalized = midpoint_integral(
    [](const double output) {
      return hybrid_kernel(output, peak, alpha, omega0, CrossoverMode::peak_frequency);
    },
    -2.0, 2.0, intervals);
  const auto output_weighted = midpoint_integral(
    [](const double output) {
      return hybrid_kernel(output, peak, alpha, omega0, CrossoverMode::output_frequency);
    },
    -2.0, 2.0, intervals);

  EXPECT_NEAR(normalized, 1.0, 1e-10);
  EXPECT_GT(std::abs(output_weighted - 1.0), 0.1);
}
