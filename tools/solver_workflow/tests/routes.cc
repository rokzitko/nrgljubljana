// The SIAM through the SIAM/QS template, from the same Gamma by both routes, through the workflow library only:
//   nrgchain: discretize (both branches), nrgchain_coefficients, instantiate, solve, in N1/ and N2/
//   mixchain: discretize_hybridization for both twists, then diagonal_coefficients, instantiate, solve, in M1/ and M2/
//   chain_file: the same chains, write_chain_file, generate_seed with chain_file=chain.dat, solve, in C1/ and C2/
// For z = 1/2 and 1, which lie on the FSOL grid, the chains agree to rounding (solver_workflow_vs_nrgchain), so the
// coefficients must agree to 1e-12, measured as there, and the solver's outputs to 1e-8 relative. The chain_file route
// solves the same Hamiltonian from the same chain as the mixchain route, and is held to the same 1e-8, except for tdfdm
// (see tdfdm_agrees). Its custom and customfdm are compared by column name, since the template's data has more
// operators, which custom lists as well. The floor of 1e-10 is the magnitude
// below which two values count as equal: quantities that vanish by symmetry are rounding on one side and exact zeros
// on the other. No numbers are stored.
//
// Usage: workflow_routes <work directory>, prepared by routes_test: N1, N2, M1, M2 with template/ and param (with its
// z), N1 and N2 with Delta.dat, C1 and C2 with param and model.m, and Gamma_11-re.dat (the same Gamma) in the work
// directory.

#include <nrgljubljana/solver_chain.hpp>
#include <nrgljubljana/solver_preparation.hpp>
#include <nrgljubljana/solver_workflow.hpp>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

namespace fs = std::filesystem;
using namespace NRG::Workflow;

void check(bool condition, const std::string &message) {
  if (!condition) throw std::runtime_error(message);
}

std::string read(const fs::path &file) {
  std::ifstream in(file);
  check(bool(in), "Cannot read " + file.string());
  std::ostringstream text;
  text << in.rdbuf();
  return text.str();
}

// The largest relative difference |a-b|/max(|a|,|b|) between the numbers of two texts, values below floor on both
// sides counting as equal; the other tokens must be equal
double difference(const std::string &a, const std::string &b, const double floor, const std::string &what) {
  std::istringstream sa(a), sb(b);
  std::string ta, tb;
  double worst = 0;
  while (sa >> ta) {
    check(bool(sb >> tb), what + ": fewer tokens in the mixchain route");
    char *ea = nullptr, *eb = nullptr;
    const double x = std::strtod(ta.c_str(), &ea), y = std::strtod(tb.c_str(), &eb);
    if (ea != ta.c_str() && *ea == '\0' && eb != tb.c_str() && *eb == '\0') {
      if (std::abs(x) < floor && std::abs(y) < floor) continue;
      worst = std::max(worst, std::abs(x - y) / std::max(std::abs(x), std::abs(y)));
    } else
      check(ta == tb, what + ": '" + ta + "' differs from '" + tb + "'");
  }
  check(!(sb >> tb), what + ": more tokens in the mixchain route");
  return worst;
}

// The columns of custom or customfdm named in a, taken from b by their names (the second header line), as text
// with the same layout, so that difference() compares them: the template's data has operators beyond ops, which
// custom lists as well
std::string named_columns(const std::string &a, const std::string &b, const std::string &what) {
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
      check(k != names_b.end(), what + ": no column " + name + " in the mixchain route");
      const auto index = static_cast<std::size_t>(k - names_b.begin());
      check(index < rows_b[r].size(), what + ": a short row in the mixchain route");
      result += rows_b[r][index] + ' ';
    }
    result += '\n';
  }
  return result;
}

std::string without_first_header_line(const std::string &text) {
  const auto first = text.find('\n');
  const auto second = text.find('\n', first + 1);
  std::string names = text.substr(first + 2, second - first - 2);
  return names + text.substr(second);
}

// tdfdm of the chain_file route against that of the mixchain route, column by column. The coefficient route adds the
// on-site term of site n > 0 as zeta_n (n_n - 1), chain_file as E_n n_n, so the absolute energies E_fdm and F_fdm of the
// chain_file route exceed those of the mixchain route by onsite, the sum of E_n over n = 1..nmax; it is subtracted
// before they are compared, to 1e-8. FDM forms S_fdm = beta (E_fdm - F_fdm) and C_fdm from the absolute energies,
// which are about 3 against E_fdm - F_fdm of about 5e-3 at T = 1e-3, so the rounding of the absolute energies, which
// the two routes accumulate with different constants (1e-10 relative), reaches 1e-7 in S_fdm and 1e-6 in C_fdm.
// Both are held to 1e-5; td, from energies relative to each shell, checks S and C to 1e-8.
bool tdfdm_agrees(const std::string &chain_file, const std::string &mixchain, const double onsite, const std::string &where) {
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
  const auto [names_m, rows_m] = table(mixchain);
  check(names == names_m && rows_c.size() == rows_m.size() && !rows_c.empty(), where + ": the columns or rows differ");
  bool passed = true;
  for (std::size_t k = 0; k < names.size(); k++) {
    const bool energy = names[k] == "E_fdm" || names[k] == "F_fdm";
    double worst = 0;
    for (std::size_t r = 0; r < rows_c.size(); r++) {
      check(rows_c[r].size() == names.size() && rows_m[r].size() == names.size(), where + ": a short row");
      const double x = rows_c[r][k] - (energy ? onsite : 0.0), y = rows_m[r][k];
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

// The largest difference of the coefficients, as solver_workflow_vs_nrgchain measures it: theta and xi relatively,
// zeta relative to the scale of its site, max(|zeta|, xi), since zeta vanishes at particle-hole symmetry
double coefficient_difference(const CoefficientChannel &a, const CoefficientChannel &b) {
  check(a.xi.size() == b.xi.size() && a.zeta.size() == b.zeta.size(), "coefficients: the number of sites differs");
  double worst = std::abs(a.theta - b.theta) / a.theta;
  for (std::size_t n = 0; n < a.xi.size(); n++) {
    worst = std::max(worst, std::abs(a.xi[n] - b.xi[n]) / a.xi[n]);
    worst = std::max(worst, std::abs(a.zeta[n] - b.zeta[n]) / std::max(std::abs(a.zeta[n]), a.xi[n]));
  }
  return worst;
}

void run(const fs::path &work) {
  const auto param = read_parameter_sections(read(work / "N1" / "param")).at("param");
  const auto nmax  = resolve_chain_length(param);
  validate_preparation_parameters(param, ChainSource::nrgchain);
  validate_preparation_parameters(param, ChainSource::mixchain);

  HybridizationFunction gamma;
  gamma.channels = 1;
  std::istringstream table(read(work / "Gamma_11-re.dat"));
  for (double w, g; table >> w >> g;) {
    gamma.omega.push_back(w);
    gamma.real.push_back(g);
  }
  const std::vector<double> twists{0.5, 1.0};
  const auto chains = discretize_hybridization(gamma, param, twists, nmax, (work / "discretize_hybridization.log").string());
  fs::create_directories(work / "scratch");
  const auto scratch = (work / "scratch").string();

  bool passed = true;
  for (std::size_t i = 0; i < twists.size(); i++) {
    const auto n = work / ("N" + std::to_string(i + 1)), m = work / ("M" + std::to_string(i + 1)),
               c = work / ("C" + std::to_string(i + 1));

    discretize({n.string(), "param", Branch::positive}, "discretize-P.log");
    discretize({n.string(), "param", Branch::negative}, "discretize-N.log");
    const auto from_nrgchain = nrgchain_coefficients({n.string(), "param", "template", nmax}, "nrgchain.log");
    instantiate({n.string(), "param", "template", nmax}, from_nrgchain, "instantiate.log");
    solve(n.string(), scratch, "solve.log");

    const auto from_mixchain = diagonal_coefficients(chains[i]);
    instantiate({m.string(), "param", "template", nmax}, from_mixchain, "instantiate.log");
    solve(m.string(), scratch, "solve.log");

    write_chain_file(chains[i], (c / "chain.dat").string());
    generate_seed({c.string()}, "seed.log");
    solve(c.string(), scratch, "solve.log");

    const auto where = "z=" + std::to_string(twists[i]);
    double onsite    = 0;
    for (unsigned site = 1; site <= nmax; site++) onsite += chains[i].E.at(site).real.at(0);
    const auto chain = coefficient_difference(from_nrgchain.channels.at(0), from_mixchain.channels.at(0));
    std::cout << where << ": coefficients " << chain << (chain <= 1e-12 ? "" : " FAILED") << '\n';
    passed = passed && chain <= 1e-12;
    for (const auto *file : {"td", "custom", "tdfdm", "customfdm", "spec_FDM_dens_A_d-A_d.dat"}) {
      check(fs::exists(n / "DONE") && fs::exists(m / "DONE") && fs::exists(c / "DONE"), where + ": no DONE");
      const auto d = difference(read(n / file), read(m / file), 1e-10, where + " " + file);
      std::cout << where << ": " << file << ' ' << d << (d <= 1e-8 ? "" : " FAILED") << '\n';
      passed = passed && d <= 1e-8;
      const std::string name = file;
      const auto from_chain_file = read(c / file), from_mixchain = read(m / file);
      if (name == "tdfdm") {
        passed = tdfdm_agrees(from_chain_file, from_mixchain, onsite, where + " chain_file tdfdm") && passed;
        continue;
      }
      const auto e = name == "custom" || name == "customfdm"
                       ? difference(without_first_header_line(from_chain_file),
                                    named_columns(from_chain_file, from_mixchain, where + " chain_file " + name), 1e-10,
                                    where + " chain_file " + name)
                       : difference(from_chain_file, from_mixchain, 1e-10, where + " chain_file " + name);
      std::cout << where << ": chain_file " << file << ' ' << e << (e <= 1e-8 ? "" : " FAILED") << '\n';
      passed = passed && e <= 1e-8;
    }
  }
  check(passed, "the routes differ beyond tolerance");
}

} // namespace

int main(int argc, char **argv) {
  try {
    check(argc == 2, "Usage: workflow_routes <work directory>");
    run(fs::absolute(argv[1]));
    std::cout << "The routes agree.\n";
    return 0;
  } catch (const std::exception &error) {
    std::cerr << "Routes: " << error.what() << '\n';
    return 1;
  }
}
