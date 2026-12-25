// misc.h - Miscelaneous functions
// Copyright (C) 2005-2022 Rok Zitko

#ifndef _misc_hpp_
#define _misc_hpp_

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <iterator>
#include <optional>
#include <deque>
#include <vector>
#include <set>
#include <map>
#include <fstream>
#include <iomanip>
#include <ios>
#include <iostream>
#include <istream>
#include <ostream>
#include <sstream>
#include <cstring> // stdcasecmp
#include <exception>
#include <cstdio> // stdout
#include <utility>
#include <unistd.h> // isatyy


#include <fmt/format.h>
#include <boost/range/irange.hpp>
#include <range/v3/view/map.hpp>

#include "basicio.hpp"
#include "parameter_sections.hpp"
#include "portabil.hpp"

#include <Eigen/Dense>

namespace NRG {

using std::string_literals::operator""s;

inline bool is_stdout_redirected() {
  return !isatty(fileno(stdout));
}

inline auto file_exists(const char *fileName) {
  std::ifstream file(fileName);
  return file.good();
}

inline auto contains(const std::string &str, const char c) {
  return str.find(c) != std::string::npos;
}

// x raised to the power of n
template<typename T, typename N>
constexpr inline auto intpow(const T x, const N n) {
  assert(n >= 0);
  T res = 1;
  for (N i = 1; i <= n; i++) res *= x;
  return res;
}

template<typename T> auto get_back(T &d) { // usually T is list or deque
  if (d.empty()) throw std::runtime_error("Error: List empty! File: "s + (std::string)__FILE__ + " Line: "s +  std::to_string(__LINE__));
  auto i = d.back();
  d.pop_back();
  return i;
}

template<typename T> auto get_front(T &d) {
  if (d.empty()) throw std::runtime_error("Error: List empty! File: "s + (std::string)__FILE__ + " Line: "s +  std::to_string(__LINE__));
  auto i = d.front();
  d.pop_front();
  return i;
}

// switch statement with three cases
template <typename T, typename T1>
inline T switch3(const T1 x0, const T1 x1, const T y1, const T1 x2, const T y2, const T1 x3, const T y3) {
  if (x0 == x1) return y1;
  if (x0 == x2) return y2;
  if (x0 == x3) return y3;
  throw std::runtime_error("Error: No match! File: "s + (std::string)__FILE__ + " Line: "s +  std::to_string(__LINE__));
}

// Get next line from stream F, skipping empty lines and comments.
inline std::optional<std::string> nextline(std::istream &F) {
  std::string line;
  while (F) {
    std::getline(F, line);
    if (!F) return std::nullopt;              // bail out
    if (is_blank_or_comment_line(line)) continue;
    return line;
  }
  return std::nullopt;                 // error
}

// Parse a block of "keyword=value" lines.
inline auto parse_block(std::istream &F) {
  std::map<std::string, std::string> parsed_params;
  while (F) {
    if (const auto l = nextline(F)) {
      const auto line = parameter_line(l.value());
      if (line.kind == ParameterLine::Kind::header || line.kind == ParameterLine::Kind::malformed_header) // new block, we're done!
        break;
      if (line.kind != ParameterLine::Kind::entry) // no '='
        continue;
      if (parsed_params.count(line.name))
        throw std::runtime_error("Duplicate keyword: " + line.name);
      parsed_params[line.name] = line.value;
    }
  }
  return parsed_params;
}

// Locate block [name] in a file stream. Returns true if succeessful.
inline bool find_block(std::istream &F, const std::string &s) {
  F.clear();
  F.seekg(0, std::ios::beg);
  while (F) {
    if (auto l = nextline(F))
      if (const auto line = parameter_line(l.value()); line.kind == ParameterLine::Kind::header && line.name == s) { return true; }
  }
  return false;
}

// Parse the [param] block of an input file.
inline auto parser(const std::string &filename, const std::string &block) {
  auto F = safe_open_for_reading(filename);
  if (!find_block(F, block))
    throw std::runtime_error(fmt::format("Block {} not found in input file {}.", block, filename));
  return parse_block(F);
}

// Simple tokenizer class
class string_token {
 private:
   std::istringstream iss;
   std::set<std::string> l;
   mutable std::set<std::string> found; // tokens for which find() returned true
 public:
   explicit string_token(const std::string &s) : iss(s),
     l(std::istream_iterator<std::string>(iss), std::istream_iterator<std::string>()) {};
   [[nodiscard]] auto find(const std::string &x) const {
     const auto present = l.count(x) != 0;
     if (present) found.insert(x);
     return present;
   }
   // Tokens that no call of find() has asked for
   [[nodiscard]] std::vector<std::string> not_found() const {
     std::vector<std::string> result;
     std::set_difference(l.begin(), l.end(), found.begin(), found.end(), std::back_inserter(result));
     return result;
   }
};

// Skip comment lines in the input stream 'f'.
inline void skip_comments(std::istream &f, const bool output = false, std::ostream &OUT = std::cout) {
  while (f) {
    const auto ch = f.peek();
    // skip white space and line breaks
    if (ch == ' ' || ch == '\t' || ch == '\n') {
      f.ignore();
      continue;
    }
    // break the loop if a non-comment like found
    if (ch != '#') break;
    f.ignore(); // ignore '#'
    std::string line;
    std::getline(f, line);
    if (output) OUT << ">> " << line << std::endl;
  }
}

// Sort according to the first component of the pair. Second component is ignored (unlike in the default sort
// function).
struct sortfirst {
  template <typename T1, typename T2> constexpr bool operator()(const std::pair<T1, T2> &xy1, const std::pair<T1, T2> &xy2) { return xy1.first < xy2.first; }
};

// Boost integer ranges work with Clang 15 and keep range sizes integral.
template<typename T> auto range0(const T b) { return boost::irange(T{0}, b); }
template<typename T> auto range1(const T b) { return boost::irange(T{1}, b+1); }

// Returns true if the data file contains complex values
inline bool complex_data(const std::string &filename = "data") {
  std::ifstream F(filename);
  if (!F) throw std::runtime_error("Can't load initial data.");
  constexpr size_t header_scan_limit = 64;
  std::string line;
  for ([[maybe_unused]] const auto line_no : range0(header_scan_limit)) {
    if (!std::getline(F, line)) break;
    const auto trimmed = strip_leading_whitespace(line);
    if (trimmed.empty()) continue;
    if (trimmed[0] != '#') return false;
    if (trimmed.find("COMPLEX") != std::string::npos) return true;
  }
  return false;
}

template<typename K, typename V>
auto vector_of_keys(const std::map<K,V> &container)
{
  std::vector<K> keys;
  for (const auto &k: container | ranges::views::keys)
    keys.push_back(k);
  return keys;
}

inline double atof(const std::string &s) { return std::atof(s.c_str()); }
inline int atoi(const std::string &s) { return std::atoi(s.c_str()); }

// Read data from stream F.
template <typename T1, typename T2>
std::vector<std::pair<T1, T2>> readtable(const std::string &filename, const bool verbose = false)
{
  auto F = safe_open_for_reading(filename);
  std::vector<std::pair<T1, T2>> v;
  while (F)
  {
      skip_comments(F);
      if (F.peek() == std::char_traits<char>::eof()) break;
      const auto x = read_one<T1>(F);
      const auto y = read_one<T2>(F);
      assert(std::isfinite(x) && std::isfinite(y));
      v.push_back(std::make_pair(x, y));
  }
  if (verbose) std::cout << "Reading " << filename << "; " << v.size() << " lines read." << std::endl;
  return v;
}

template <typename T1, typename T2>
void writetable(const std::vector<std::pair<T1, T2>> &re, std::string filename, const int output_precision = 16) {
  auto F = safe_open(filename);
  F << std::setprecision(output_precision);
  for (const auto & [x, y] : re) F << x << " " << y << std::endl;
}

inline std::vector<std::string> split (const std::string &s, char delim) {
    std::vector<std::string> result;
    std::stringstream ss (s);
    std::string item;

    while (getline (ss, item, delim)) {
        result.push_back (item);
    }

    return result;
}

} // namespace

#endif
