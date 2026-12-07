// The two-orbital model of the two-orbital-qs template from one two-channel Wilson chain by two routes, through the
// workflow library only:
//   template:   instantiate with the chain (rungs), solve, in template/
//   chain_file: write_chain_file, generate_seed with chain_file=chain.dat and a model.m of the same Hamiltonian for
//               nrginit++, whose seed takes V, E 0 as matrices, solve, in chain-file/
// The chain has off-diagonal elements in V, in every E n and in every T n, and the interaction (U1, U2, U12, J12) and
// the hopping V12 between the orbitals are on. Both routes solve the same Hamiltonian from the same chain, so td,
// custom (by column name, the template's data has more operators), tdfdm (see tdfdm_agrees) and the FDM Green's
// functions A_di-A_dj, from the bins at a few complex frequencies, must agree to 1e-8 relative. No numbers are stored.
//
// Usage: workflow_matrix_seed <two-orbital-qs template directory> <work directory>
#include <nrgljubljana/numerics.hpp>
#include <nrgljubljana/solver_chain.hpp>
#include <nrgljubljana/solver_output.hpp>
#include <nrgljubljana/solver_workflow.hpp>

#include "compare.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace {

namespace fs = std::filesystem;
using namespace NRG::Workflow;
using namespace workflow_test;
using Complex = std::complex<double>;

constexpr unsigned nmax = 4;

const std::string extra = "[extra]\nU1=0.4\nU2=0.3\nU12=0.2\nJ12=0.05\neps1=-0.2\neps2=-0.1\nV12=0.03\n";

const std::string common = "symtype=QS\nLambda=2\nz=1\nNmax=4\nbandrescale=1\nkeep=1500\nkeepenergy=8\nT=0.05\n"
                           "fdm=true\nfdmexpv=true\nsavebins=true\nbroaden=false\nbins=1000\n"
                           "ops=n_d1 n_d2 D_d1 D_d2 n_d1n_d2 S_d1S_d2 A_d1 A_d2\n"
                           "specd=A_d1-A_d1 A_d1-A_d2 A_d2-A_d1 A_d2-A_d2\n";

// The Hamiltonian of the template's model.m, with Hc, the hybridization of the seed, for its Hhyb
const std::string model = R"(def2ch[2];
impuritybasis = {d[1], d[2]};
pairTransfer[i_, j_] := nc[d[CR, i, UP], d[CR, i, DO], d[AN, j, DO], d[AN, j, UP]];
Hint = U1 hubbard[d[1]] + U2 hubbard[d[2]] +
       (U12 - J12/2) nc[number[d[1]], number[d[2]]] -
       2 J12 spinspin[d[1], d[2]] + J12 (pairTransfer[1, 2] + pairTransfer[2, 1]);
Heps = eps1 number[d[1]] + eps2 number[d[2]] + V12 hop[d[1], d[2]];
H = H0 + Heps + Hint + Hc;
)";

const std::string operators = R"(Join[
  mtSingletOp["n_d1", number[d[1]]],
  mtSingletOp["n_d2", number[d[2]]],
  mtSingletOp["D_d1", hubbard[d[1]]],
  mtSingletOp["D_d2", hubbard[d[2]]],
  mtSingletOp["n_d1n_d2", nc[number[d[1]], number[d[2]]]],
  mtSingletOp["S_d1S_d2", spinspin[d[1], d[2]]],
  mtDoubletOp["A_d1", d[1]],
  mtDoubletOp["A_d2", d[2]]
]
)";

void write(const fs::path &file, const std::string &text) {
  std::ofstream out(file);
  check(bool(out << text), "Cannot write " + file.string());
}

ChainMatrix block(double a, double b, double off) { return ChainMatrix{2, 2, {a, off, off, b}, {}}; }

// A symmetric chain on the scale Lambda^(-n/2) of site n, with no symmetry between the channels
WilsonChain chain() {
  WilsonChain c;
  c.channels = 2;
  c.nmax = nmax;
  c.z = 1;
  c.Lambda = 2;
  c.bandrescale = 1;
  c.gauge = "polar";
  c.V = block(0.35, 0.21, 0.075);
  for (unsigned n = 0; n <= nmax; n++) {
    const double scale = std::pow(2.0, -0.5 * n);
    c.E.push_back(block(scale * 0.1 * std::cos(n + 1.0), scale * 0.08 * std::sin(n + 2.0), scale * (0.04 + 0.01 * n)));
    c.T.push_back(block(scale * 0.5, scale * 0.42, scale * (0.06 + 0.01 * n)));
  }
  return c;
}

Complex green(const fs::path &directory, const std::string &correlator, Complex z) {
  const auto file = directory / (spectrum_file_name("specd", correlator, "FDM") + ".bin");
  Complex g{};
  for (const auto &bin : NRG::Numerics::load_spectrum_bins(file.string())) g += bin.weight / (z - bin.frequency);
  return g;
}

void run(const fs::path &templ, const fs::path &work) {
  fs::remove_all(work);
  const auto t = work / "template", c = work / "chain-file", scratch = work / "scratch";
  for (const auto &d : {t, c, scratch}) fs::create_directories(d);
  write(t / "param", extra + "[param]\n" + common + "rungs=true\ndata_has_rescaled_energies=false\n");
  write(c / "param", extra + "[param]\n" + common + "model=model.m\ntri=none\nchain_file=chain.dat\ndiscretization=Z\n");
  write(c / "model.m", model);
  write(c / "modeloperators.m", operators);

  const auto wilson = chain();
  instantiate({t.string(), "param", templ.string(), nmax}, wilson, "instantiate.log");
  solve(t.string(), scratch.string(), "solve.log");
  write_chain_file(wilson, (c / "chain.dat").string());
  generate_seed({c.string()}, "seed.log");
  solve(c.string(), scratch.string(), "solve.log");
  check(fs::exists(t / "DONE") && fs::exists(c / "DONE"), "no DONE");

  bool passed = true;
  const auto report = [&](const std::string &what, double worst) {
    std::cout << what << ' ' << worst << (worst <= 1e-8 ? "" : " FAILED") << '\n';
    passed = passed && worst <= 1e-8;
  };
  report("td", difference(read(c / "td"), read(t / "td"), 1e-10, "td"));
  for (const auto *file : {"custom", "customfdm"}) report(file, custom_difference(read(c / file), read(t / file), file));
  double onsite = 0;
  for (unsigned n = 1; n <= nmax; n++) onsite += wilson.E[n].real[0] + wilson.E[n].real[3];
  passed = tdfdm_agrees(read(c / "tdfdm"), read(t / "tdfdm"), onsite, "tdfdm") && passed;
  for (const auto *correlator : {"A_d1-A_d1", "A_d1-A_d2", "A_d2-A_d1", "A_d2-A_d2"}) {
    double worst = 0;
    for (const Complex z : {Complex{0.02, 0.05}, Complex{0.15, 0.2}, Complex{-0.3, 0.1}}) {
      const auto a = green(c, correlator, z), b = green(t, correlator, z);
      worst = std::max(worst, std::abs(a - b) / std::max(std::abs(a), std::abs(b)));
    }
    report(correlator, worst);
  }
  check(passed, "the routes differ beyond tolerance");
}

} // namespace

int main(int argc, char **argv) {
  try {
    check(argc == 3, "Usage: workflow_matrix_seed <two-orbital-qs template directory> <work directory>");
    run(fs::absolute(argv[1]), fs::absolute(argv[2]));
    std::cout << "The routes agree.\n";
    return 0;
  } catch (const std::exception &error) {
    std::cerr << "Matrix seed: " << error.what() << '\n';
    return 1;
  }
}
