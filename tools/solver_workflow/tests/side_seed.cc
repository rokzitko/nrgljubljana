// Side-coupled impurity orbitals in the seed of chain_file: a side dot written as a model with
// impuritybasis = {d[], a[]}, whose second entry has no V, against the built-in model SIDE (d[] coupled, a[] side,
// no impuritybasis), from the same one-channel chain, through the workflow library only. A second model lists
// {a[], d[]}, so that a[] couples and d[] is the side dot: the same Hamiltonian with the names exchanged. The
// interaction is on. td, custom, customfdm, tdfdm and the FDM Green's functions of the coupled and of the side
// orbital, from the bins at a few complex frequencies, must agree to 1e-8 relative.
//
// Usage: workflow_side_seed <work directory>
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

const std::string extra = "[extra]\nt=0.07\n";

const std::string common = "symtype=QS\nU=0.3\ndelta=-0.12\nLambda=2\nz=1\nNmax=4\nbandrescale=1\nkeep=1500\nkeepenergy=8\n"
                           "T=0.05\ntri=none\nchain_file=chain.dat\ndiscretization=Z\n"
                           "fdm=true\nfdmexpv=true\nsavebins=true\nbroaden=false\nbins=1000\n"
                           "ops=n_1 n_2 A_1 A_2\nspecd=A_1-A_1 A_2-A_2\n";

// The Hamiltonian of SIAM's side dot (nrginit++/models/side.m) written out, with orbital `coupled` on the bath
std::string model(const std::string &coupled, const std::string &side) {
  return "def1ch[2];\nimpuritybasis = {" + coupled + ", " + side + "};\n"
         "H = H0 + Hc + delta (number[d[]] + number[a[]]) + U/2 (isozsq[d[]] + isozsq[a[]]) + t hop[d[], a[]];\n";
}

// Orbital 1 is the one on the bath, orbital 2 the side dot
std::string operators(const std::string &coupled, const std::string &side) {
  return "Join[\n  mtSingletOp[\"n_1\", number[" + coupled + "]],\n  mtSingletOp[\"n_2\", number[" + side + "]],\n"
         "  mtDoubletOp[\"A_1\", " + coupled + "],\n  mtDoubletOp[\"A_2\", " + side + "]\n]\n";
}

void write(const fs::path &file, const std::string &text) {
  std::ofstream out(file);
  check(bool(out << text), "Cannot write " + file.string());
}

ChainMatrix scalar(double value) { return ChainMatrix{1, 1, {value}, {}}; }

WilsonChain chain() {
  WilsonChain c;
  c.channels = 1;
  c.nmax = nmax;
  c.z = 1;
  c.Lambda = 2;
  c.bandrescale = 1;
  c.gauge = "polar";
  c.V = scalar(0.31);
  for (unsigned n = 0; n <= nmax; n++) {
    const double scale = std::pow(2.0, -0.5 * n);
    c.E.push_back(scalar(scale * 0.1 * std::cos(n + 1.0)));
    c.T.push_back(scalar(scale * 0.5));
  }
  return c;
}

Complex green(const fs::path &directory, const std::string &correlator, Complex z) {
  const auto file = directory / (spectrum_file_name("specd", correlator, "FDM") + ".bin");
  Complex g{};
  for (const auto &bin : NRG::Numerics::load_spectrum_bins(file.string())) g += bin.weight / (z - bin.frequency);
  return g;
}

fs::path prepare(const fs::path &work, const std::string &name, const std::string &param, const std::string &operator_file) {
  const auto dir = work / name;
  fs::create_directories(dir);
  write(dir / "param", extra + "[param]\n" + common + param);
  write(dir / "modeloperators.m", operator_file);
  write_chain_file(chain(), (dir / "chain.dat").string());
  return dir;
}

void run(const fs::path &work) {
  fs::remove_all(work);
  const auto scratch = work / "scratch";
  fs::create_directories(scratch);
  const auto builtin = prepare(work, "side", "model=SIDE\n", operators("d[]", "a[]"));
  const auto listed = prepare(work, "listed", "model=model.m\n", operators("d[]", "a[]"));
  write(listed / "model.m", model("d[]", "a[]"));
  const auto swapped = prepare(work, "swapped", "model=model.m\n", operators("a[]", "d[]"));
  write(swapped / "model.m", model("a[]", "d[]"));

  for (const auto &dir : {builtin, listed, swapped}) {
    generate_seed({dir.string()}, "seed.log");
    solve(dir.string(), scratch.string(), "solve.log");
    check(fs::exists(dir / "DONE"), "no DONE in " + dir.string());
  }

  bool passed = true;
  for (const auto &dir : {listed, swapped}) {
    const auto name = dir.filename().string();
    const auto report = [&](const std::string &what, double worst) {
      std::cout << name << ' ' << what << ' ' << worst << (worst <= 1e-8 ? "" : " FAILED") << '\n';
      passed = passed && worst <= 1e-8;
    };
    for (const auto *file : {"td", "tdfdm"}) report(file, difference(read(dir / file), read(builtin / file), 1e-10, file));
    for (const auto *file : {"custom", "customfdm"}) report(file, custom_difference(read(dir / file), read(builtin / file), file));
    for (const auto *correlator : {"A_1-A_1", "A_2-A_2"}) {
      double worst = 0;
      for (const Complex z : {Complex{0.02, 0.05}, Complex{0.15, 0.2}, Complex{-0.3, 0.1}}) {
        const auto a = green(dir, correlator, z), b = green(builtin, correlator, z);
        worst = std::max(worst, std::abs(a - b) / std::max(std::abs(a), std::abs(b)));
      }
      report(correlator, worst);
    }
  }
  check(passed, "the side-coupled models differ from SIDE beyond tolerance");
}

} // namespace

int main(int argc, char **argv) {
  try {
    check(argc == 2, "Usage: workflow_side_seed <work directory>");
    run(fs::absolute(argv[1]));
    std::cout << "The side-coupled models agree with SIDE.\n";
    return 0;
  } catch (const std::exception &error) {
    std::cerr << "Side seed: " << error.what() << '\n';
    return 1;
  }
}
