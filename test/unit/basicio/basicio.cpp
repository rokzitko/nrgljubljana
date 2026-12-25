#include <gtest/gtest.h>
#include <complex>
#include <csignal>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <ios>
#include <ostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <sys/resource.h>

#include <traits.hpp>
#include <basicio.hpp>

#include "compare.hpp"

using namespace NRG;
using std::literals::string_literals::operator""s;

TEST(basicio, to_string) {
  auto res1 = to_string(std::complex(1.0,2.0));
  EXPECT_EQ(res1, "(1,2)");
  auto res2 = to_string(std::complex(1.5,2.5));
  EXPECT_EQ(res2, "(1.5,2.5)");
}

TEST(basicio, inserters1) {
  {
    std::stringstream ss;
    ss << std::make_pair(1,2);
    EXPECT_EQ(ss.str(), "1 2");
  }
  {
    std::stringstream ss;
    ss << std::vector<int>({1,2,3,4});
    EXPECT_EQ(ss.str(), "1 2 3 4 "); // trailing whitespace
  }
  {
    std::stringstream ss;
    std::set s = {1, 2, 3};
    ss << s;
    EXPECT_EQ(ss.str(), "1 2 3 "); // trailing ws
  } 
}

TEST(basicio, from_string) {
  auto str = "12.3";
  auto res = from_string<double>(str);
  EXPECT_EQ(res, 12.3);
  EXPECT_TRUE(from_string<bool>("true"));
  EXPECT_TRUE(from_string<bool>("TRUE"));
  EXPECT_TRUE(from_string<bool>("tRuE"));
  EXPECT_TRUE(from_string<bool>(" YeS "));
  EXPECT_TRUE(from_string<bool>("1"));
  EXPECT_FALSE(from_string<bool>("false"));
  EXPECT_FALSE(from_string<bool>("False"));
  EXPECT_FALSE(from_string<bool>("nO"));
  EXPECT_FALSE(from_string<bool>(" no\t"));
  EXPECT_FALSE(from_string<bool>("0"));
  EXPECT_THROW(from_string<bool>(""), std::runtime_error);
  EXPECT_THROW(from_string<bool>("NOTTRUE"), std::runtime_error);
  EXPECT_THROW(from_string<bool>("2"), std::runtime_error);
}

TEST(basicio, output) {
  auto res = prec(1.23456, 1);
  EXPECT_EQ(res, "1.2");
  auto res3 = prec3(1.23456);
  EXPECT_EQ(res3, "1.235"); // rounding!
  EXPECT_EQ(negligible_imag_part(std::complex(1.0,0.1)), false);
  EXPECT_EQ(negligible_imag_part(std::complex(1.0,1e-14)), true);
  EXPECT_EQ(negligible_imag_part(std::complex(1.0,1e-14),1e-16), false);
}

TEST(basicio, count_words_in_string) {
  EXPECT_EQ(count_words_in_string("one two three four a"s), 5);
  EXPECT_EQ(count_words_in_string(""s), 0);
}

TEST(basicio, get_dims) {
  auto file = safe_open_for_reading("txt/matrix.txt");
  auto const [dim1, dim2] = get_dims(file);
  EXPECT_EQ(dim1, 3);
  EXPECT_EQ(dim2, 4);

  auto file_comments = safe_open_for_reading("txt/matrix_comments.txt");
  auto const [comment_dim1, comment_dim2] = get_dims(file_comments);
  EXPECT_EQ(comment_dim1, 3);
  EXPECT_EQ(comment_dim2, 3);

  auto file_err = safe_open_for_reading("txt/matrix_err.txt");
  EXPECT_THROW(get_dims(file_err), std::runtime_error);
}

TEST(basicio, read_one_throws_on_truncated_input) {
  std::istringstream ss;
  EXPECT_THROW(read_one<size_t>(ss), std::runtime_error);
}

TEST(basicio, file_exists_is_non_destructive) {
  const auto missing = "file_exists_missing.tmp"s;
  const auto existing = "file_exists_existing.tmp"s;
  const auto payload = "density matrix payload\n"s;

  std::remove(missing.c_str());
  std::remove(existing.c_str());

  EXPECT_FALSE(file_exists(missing));
  EXPECT_FALSE(std::ifstream(missing, std::ios::binary | std::ios::in).good());

  {
    auto file = safe_open(existing, true);
    file << payload;
  }

  EXPECT_TRUE(file_exists(existing));

  std::ifstream file(existing, std::ios::binary | std::ios::in);
  std::stringstream buffer;
  buffer << file.rdbuf();
  EXPECT_EQ(buffer.str(), payload);

  std::remove(existing.c_str());
}

// A limit for the size of files acts like a full disk: write() fails, partly only when the stream is closed.
TEST(basicio, safe_close_reports_write_errors) { // NOLINT
  const std::string filename = "basicio_limited.dat";
  const auto write = [&filename](const std::size_t length) {
    auto file = safe_open(filename);
    file << std::string(length, 'x');
    safe_close(file, filename);
    EXPECT_FALSE(file.is_open());
    safe_close(file, filename); // does nothing for a closed file
  };
  EXPECT_NO_THROW(write(2000));

  rlimit previous{};
  ASSERT_EQ(getrlimit(RLIMIT_FSIZE, &previous), 0);
  auto *const handler = std::signal(SIGXFSZ, SIG_IGN);
  auto limited = previous;
  limited.rlim_cur = 1000;
  ASSERT_EQ(setrlimit(RLIMIT_FSIZE, &limited), 0);
  EXPECT_NO_THROW(write(500));
  std::string message;
  for (const std::size_t length : {2000, 200000}) {
    try {
      write(length);
      ADD_FAILURE() << length;
    } catch (const std::runtime_error &e) { message = e.what(); }
    EXPECT_EQ(message, "Error writing " + filename);
  }
  setrlimit(RLIMIT_FSIZE, &previous);
  std::signal(SIGXFSZ, handler);
  std::remove(filename.c_str());
}

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}
