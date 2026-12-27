// Comparison of the text outputs of two calculations of the same Hamiltonian, for the tests that solve it by two
// routes: the first text is the route under test, the second the reference route.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace workflow_test {

inline void check(bool condition, const std::string &message) {
  if (!condition) throw std::runtime_error(message);
}

inline std::string read(const std::filesystem::path &file) {
  std::ifstream in(file);
  check(bool(in), "Cannot read " + file.string());
  std::ostringstream text;
  text << in.rdbuf();
  return text.str();
}

// The largest relative difference |a-b|/max(|a|,|b|) between the numbers of two texts, values below floor on both
// sides counting as equal; the other tokens must be equal
inline double difference(const std::string &a, const std::string &b, const double floor, const std::string &what) {
  std::istringstream sa(a), sb(b);
  std::string ta, tb;
  double worst = 0;
  while (sa >> ta) {
    check(bool(sb >> tb), what + ": fewer tokens in the reference route");
    char *ea = nullptr, *eb = nullptr;
    const double x = std::strtod(ta.c_str(), &ea), y = std::strtod(tb.c_str(), &eb);
    if (ea != ta.c_str() && *ea == '\0' && eb != tb.c_str() && *eb == '\0') {
      if (std::abs(x) < floor && std::abs(y) < floor) continue;
      worst = std::max(worst, std::abs(x - y) / std::max(std::abs(x), std::abs(y)));
    } else
      check(ta == tb, what + ": '" + ta + "' differs from '" + tb + "'");
  }
  check(!(sb >> tb), what + ": more tokens in the reference route");
  return worst;
}

// The columns of custom or customfdm named in a, taken from b by their names (the second header line), as text
// with the same layout, so that difference() compares them: a template's data may have operators beyond ops, which
// custom lists as well
inline std::string named_columns(const std::string &a, const std::string &b, const std::string &what) {
  const auto table = [&](const std::string &text) {
    std::istringstream lines(text);
    std::string line;
    std::getline(lines, line);
    std::getline(lines, line);
    check(!line.empty() && line[0] == '#', what + ": no header of column names");
    std::istringstream header(line.substr(1));
    std::vector<std::string> names;
    for (std::string name; header >> name;) names.push_back(name);
    std::vector<std::vector<std::string>> rows;
    while (std::getline(lines, line)) {
      std::istringstream fields(line);
      std::vector<std::string> row;
      for (std::string field; fields >> field;) row.push_back(field);
      if (!row.empty()) rows.push_back(row);
    }
    return std::pair{names, rows};
  };
  const auto [names_a, rows_a] = table(a);
  const auto [names_b, rows_b] = table(b);
  check(rows_a.size() == rows_b.size(), what + ": the number of rows differs");
  std::string result;
  for (const auto &name : names_a) result += name + ' ';
  result += '\n';
  for (std::size_t r = 0; r < rows_b.size(); r++) {
    for (const auto &name : names_a) {
      const auto k = std::find(names_b.begin(), names_b.end(), name);
      check(k != names_b.end(), what + ": no column " + name + " in the reference route");
      const auto index = static_cast<std::size_t>(k - names_b.begin());
      check(index < rows_b[r].size(), what + ": a short row in the reference route");
      result += rows_b[r][index] + ' ';
    }
    result += '\n';
  }
  return result;
}

inline std::string without_first_header_line(const std::string &text) {
  const auto first = text.find('\n');
  const auto second = text.find('\n', first + 1);
  std::string names = text.substr(first + 2, second - first - 2);
  return names + text.substr(second);
}

// custom or customfdm of the chain_file route against the reference route, by column name
inline double custom_difference(const std::string &chain_file, const std::string &reference, const std::string &what) {
  return difference(without_first_header_line(chain_file), named_columns(chain_file, reference, what), 1e-10, what);
}

// tdfdm of the chain_file route against that of a coefficient route, column by column. The coefficient route adds the
// on-site term of site n > 0 as zeta_n (n_n - 1), chain_file as E_n n_n, so the absolute energies E_fdm and F_fdm of the
// chain_file route exceed those of the coefficient route by onsite, the sum of the traces of E_n over n = 1..nmax; it
// is subtracted before they are compared, to 1e-8. S_fdm = beta (E_fdm - F_fdm) and C_fdm are held to 1e-5: they differ
// mainly by the truncation error, which is not the same in the two routes. In routes.cc at z = 1 the relative difference
// of C_fdm is 6e-6, 1e-6, 1e-7 and 2e-8 for keepenergy = 6, 8, 10 and 12, and that of S_fdm is 10 to 20 times smaller.
// td, from energies relative to each shell, checks S and C to 1e-8.
inline bool tdfdm_agrees(const std::string &chain_file, const std::string &reference, const double onsite,
                         const std::string &where) {
  const auto table = [&](const std::string &text) {
    std::istringstream lines(text);
    std::string line;
    std::getline(lines, line);
    check(!line.empty() && line[0] == '#', where + ": no header of column names");
    std::istringstream header(line.substr(1));
    std::vector<std::string> names;
    for (std::string name; header >> name;) names.push_back(name);
    std::vector<std::vector<double>> rows;
    while (std::getline(lines, line)) {
      std::istringstream fields(line);
      std::vector<double> row;
      for (double x; fields >> x;) row.push_back(x);
      if (!row.empty()) rows.push_back(row);
    }
    return std::pair{names, rows};
  };
  const auto [names, rows_c] = table(chain_file);
  const auto [names_r, rows_r] = table(reference);
  check(names == names_r && rows_c.size() == rows_r.size() && !rows_c.empty(), where + ": the columns or rows differ");
  bool passed = true;
  for (std::size_t k = 0; k < names.size(); k++) {
    const bool energy = names[k] == "E_fdm" || names[k] == "F_fdm";
    double worst = 0;
    for (std::size_t r = 0; r < rows_c.size(); r++) {
      check(rows_c[r].size() == names.size() && rows_r[r].size() == names.size(), where + ": a short row");
      const double x = rows_c[r][k] - (energy ? onsite : 0.0), y = rows_r[r][k];
      if (std::abs(x) < 1e-10 && std::abs(y) < 1e-10) continue;
      worst = std::max(worst, std::abs(x - y) / std::max(std::abs(x), std::abs(y)));
    }
    const double tolerance = names[k] == "C_fdm" || names[k] == "S_fdm" ? 1e-5 : 1e-8;
    std::cout << where << ": " << names[k] << (energy ? " (with the on-site sum) " : " ") << worst
              << (worst <= tolerance ? "" : " FAILED") << '\n';
    passed = passed && worst <= tolerance;
  }
  return passed;
}

} // namespace workflow_test
