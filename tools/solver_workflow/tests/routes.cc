// The SIAM through the SIAM/QS template, from the same Gamma by both routes, through the workflow library only:
//   nrgchain: discretize (both branches), nrgchain_coefficients, instantiate, solve, in N1/ and N2/
//   mixchain: discretize_hybridization for both twists, then diagonal_coefficients, instantiate, solve, in M1/ and M2/
//   chain_file: the same chains, write_chain_file, generate_seed with chain_file=chain.dat, solve, in C1/ and C2/
// For z = 1/2 and 1, which lie on the FSOL grid, the chains agree to rounding (solver_workflow_vs_nrgchain), so the
// coefficients must agree to 1e-12, measured as there, and the solver's outputs to 1e-8 relative. The chain_file route
// solves the same Hamiltonian from the same chain as the mixchain route, and is held to the same 1e-8, except for tdfdm
// (see tdfdm_agrees in compare.hpp: here the absolute energies are about 3 against E_fdm - F_fdm of about 5e-3 at
// T = 1e-3, and the rounding reaches 1e-7 in S_fdm and 1e-6 in C_fdm). Its custom and customfdm are compared by column
// name, since the template's data has more operators, which custom lists as well. The floor of 1e-10 is the magnitude
// below which two values count as equal: quantities that vanish by symmetry are rounding on one side and exact zeros
// on the other. No numbers are stored.
//
// Usage: workflow_routes <work directory>, prepared by routes_test: N1, N2, M1, M2 with template/ and param (with its
// z), N1 and N2 with Delta.dat, C1 and C2 with param and model.m, and Gamma_11-re.dat (the same Gamma) in the work
// directory.

#include <nrgljubljana/solver_chain.hpp>
#include <nrgljubljana/solver_preparation.hpp>
#include <nrgljubljana/solver_workflow.hpp>

#include "compare.hpp"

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
using namespace workflow_test;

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
      const auto from_chain_file = read(c / file), mixchain_output = read(m / file);
      if (name == "tdfdm") {
        passed = tdfdm_agrees(from_chain_file, mixchain_output, onsite, where + " chain_file tdfdm") && passed;
        continue;
      }
      const auto e = name == "custom" || name == "customfdm"
                       ? custom_difference(from_chain_file, mixchain_output, where + " chain_file " + name)
                       : difference(from_chain_file, mixchain_output, 1e-10, where + " chain_file " + name);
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
