#include <gtest/gtest.h>

#include <cmath>
#include <stdexcept>
#include <vector>

#include <tasks.hpp>

namespace {
using namespace NRG;

// Each task writes only its own element; the result does not depend on the number of threads.
TEST(Tasks, IndependentResults) {
  for (const size_t threads : {1, 2, 4}) {
    std::vector<double> out(100, 0.0);
    parallel_tasks(out.size(), threads, [&out](const size_t i) {
      double x = 0.0;
      for (size_t k = 0; k <= i; k++) x += std::sqrt(double(k));
      out[i] = x;
    });
    for (size_t i = 0; i < out.size(); i++) {
      double x = 0.0;
      for (size_t k = 0; k <= i; k++) x += std::sqrt(double(k));
      EXPECT_EQ(out[i], x);
    }
  }
}

TEST(Tasks, ExceptionIsRethrown) {
  for (const size_t threads : {1, 3})
    EXPECT_THROW(parallel_tasks(10, threads, [](const size_t i) { if (i == 7) throw std::runtime_error("task"); }), std::runtime_error);
}

TEST(Tasks, BlasThreadsRestored) {
  const auto before = detail::blas_thread_count();
  parallel_tasks(8, 4, [](size_t) {});
  EXPECT_EQ(detail::blas_thread_count(), before);
}

} // namespace
