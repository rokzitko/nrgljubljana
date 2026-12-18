// The seed of a three-orbital Kanamori model from a three-channel chain_file, against exact diagonalization: the
// impurity orbitals d[1], d[2], d[3] (listed in impuritybasis) with the levels, the interorbital hopping, U, U' = U - 2J,
// the Hund's exchange J with spin flip and pair hopping, coupled by the full 3x3 V of the chain to site zero, whose E 0
// is full as well. The seed of nrginit++ holds the spectrum of these six orbitals (4096 states) by charge and spin;
// expanded by the spin multiplicity and rescaled, it must equal the exact spectrum of the six orbitals. The same
// model written with the declared orbitals d[], a[], b[] gives the same spectrum.
//
// Usage: workflow_three_orbital_seed <work directory>
#include <nrgljubljana/solver_chain.hpp>
#include <nrgljubljana/solver_workflow.hpp>

#include "compare.hpp"

#include <Eigen/Dense>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <numbers>
#include <sstream>
#include <string>
#include <vector>

namespace {

namespace fs = std::filesystem;
using namespace NRG::Workflow;
using namespace workflow_test;

constexpr double U = 1.0, J = 0.2, t12 = 0.05, t23 = 0.03;
constexpr std::array<double, 3> eps{-0.9, -0.8, -0.7};

const std::string extra = "[extra]\nUk=1.0\nJk=0.2\neps1=-0.9\neps2=-0.8\neps3=-0.7\nt12=0.05\nt23=0.03\n";

const std::string common = "symtype=QS\nLambda=2\nz=1\nNmax=1\nbandrescale=1\nkeep=100\nkeepenergy=8\nT=0.1\n"
                           "tri=none\nchain_file=chain.dat\ndiscretization=Z\nmodel=model.m\n";

// The Kanamori model in the orbitals o1, o2, o3 (names without the brackets' contents, e.g. "d[1]" or "a[]")
std::string model(const std::string &basis, const std::array<std::string, 3> &o) {
  const auto op = [](const std::string &orbital, const std::string &args) {
    // d[1] -> d[CR, 1, UP]; a[] -> a[CR, UP]
    const auto open = orbital.find('[');
    const auto label = orbital.substr(open + 1, orbital.size() - open - 2);
    return orbital.substr(0, open) + "[" + args.substr(0, 2) + (label.empty() ? "" : ", " + label) + args.substr(2) + "]";
  };
  const auto pair = [&](const std::string &x, const std::string &y) {
    const auto transfer = [&](const std::string &a, const std::string &b) {
      return "nc[" + op(a, "CR, UP") + ", " + op(a, "CR, DO") + ", " + op(b, "AN, DO") + ", " + op(b, "AN, UP") + "]";
    };
    return "(Uk - 5 Jk/2) nc[number[" + x + "], number[" + y + "]] - 2 Jk spinspin[" + x + ", " + y + "] + Jk (" +
           transfer(x, y) + " + " + transfer(y, x) + ")";
  };
  return "def3ch[3];\nimpuritybasis = " + basis + ";\nH = H0 + Hc + eps1 number[" + o[0] + "] + eps2 number[" + o[1] +
         "] + eps3 number[" + o[2] + "]\n  + Uk (hubbard[" + o[0] + "] + hubbard[" + o[1] + "] + hubbard[" + o[2] +
         "])\n  + " + pair(o[0], o[1]) + "\n  + " + pair(o[0], o[2]) + "\n  + " + pair(o[1], o[2]) + "\n  + t12 hop[" +
         o[0] + ", " + o[1] + "] + t23 hop[" + o[1] + ", " + o[2] + "];\n";
}

void write(const fs::path &file, const std::string &text) {
  std::ofstream out(file);
  check(bool(out << text), "Cannot write " + file.string());
}

ChainMatrix block(const Eigen::Matrix3d &m) {
  ChainMatrix c{3, 3, {}, {}};
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) c.real.push_back(m(i, j));
  return c;
}

// Symmetric V, E 0 with every element nonzero; V positive definite, as in the polar gauge
WilsonChain chain() {
  WilsonChain c;
  c.channels = 3;
  c.nmax = 1;
  c.z = 1;
  c.Lambda = 2;
  c.bandrescale = 1;
  c.gauge = "polar";
  Eigen::Matrix3d V, E0, E1, T0, T1;
  V << 0.42, 0.06, 0.03, 0.06, 0.35, 0.05, 0.03, 0.05, 0.3;
  E0 << 0.04, -0.07, 0.02, -0.07, -0.05, 0.06, 0.02, 0.06, 0.01;
  E1 << 0.02, 0.01, 0.0, 0.01, -0.03, 0.02, 0.0, 0.02, 0.01;
  T0 << 0.5, 0.04, 0.02, 0.04, 0.45, 0.03, 0.02, 0.03, 0.4;
  T1 = 0.7 * T0;
  c.V = block(V);
  c.E = {block(E0), block(E1)};
  c.T = {block(T0), block(T1)};
  return c;
}

// The spectrum of d1, d2, d3 and the site-zero orbitals f1, f2, f3 (4096 states); bit 2 k + s of a Fock state is
// orbital k (d1, d2, d3, f1, f2, f3) with spin s (0 up, 1 down). H conserves the charge and S_z, so it is
// diagonalized in each of their blocks.
Eigen::VectorXd exact_spectrum(const WilsonChain &c) {
  constexpr int modes = 12;
  constexpr unsigned dim = 1u << modes;
  // A product of creation (dagger) and annihilation operators, applied right to left: the state and the sign, or
  // no state
  struct Factor {
    int mode;
    bool dagger;
  };
  const auto apply = [](const std::vector<Factor> &factors, unsigned state, double &sign) {
    sign = 1;
    for (auto it = factors.rbegin(); it != factors.rend(); ++it) {
      const unsigned bit = 1u << it->mode;
      if (bool(state & bit) == it->dagger) return false;
      if (std::popcount(state & (bit - 1)) % 2) sign = -sign;
      state ^= bit;
    }
    return true;
  };
  const auto mode = [](int k, int s) { return 2 * k + s; };
  // The terms of H as (coefficient, operator product)
  std::vector<std::pair<double, std::vector<Factor>>> terms;
  const auto hop = [&](double t, int i, int j) {
    for (int s = 0; s < 2; ++s) terms.push_back({t, {{mode(i, s), true}, {mode(j, s), false}}});
  };
  const auto density = [&](double v, int i, int si, int j, int sj) {
    terms.push_back({v, {{mode(i, si), true}, {mode(i, si), false}, {mode(j, sj), true}, {mode(j, sj), false}}});
  };
  Eigen::Matrix<double, 6, 6> h = Eigen::Matrix<double, 6, 6>::Zero();
  for (int i = 0; i < 3; ++i) h(i, i) = eps[i];
  h(0, 1) = h(1, 0) = t12;
  h(1, 2) = h(2, 1) = t23;
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) {
      h(i, 3 + j) = h(3 + j, i) = c.V.real[3 * i + j] / std::sqrt(std::numbers::pi);
      h(3 + i, 3 + j) = c.E[0].real[3 * i + j];
    }
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < 6; ++j)
      if (h(i, j) != 0) hop(h(i, j), i, j);
  for (int i = 0; i < 3; ++i) density(U, i, 0, i, 1);
  for (int i = 0; i < 3; ++i)
    for (int j = i + 1; j < 3; ++j) {
      // (U - 5J/2) N_i N_j - 2J S_i.S_j + J (P_ij + P_ji), S_i.S_j = S^z_i S^z_j + (S^+_i S^-_j + S^-_i S^+_j)/2,
      // P_ij = d+_i,up d+_i,dn d_j,dn d_j,up
      for (int si = 0; si < 2; ++si)
        for (int sj = 0; sj < 2; ++sj) density((U - 2.5 * J) - 2 * J * 0.25 * (si == sj ? 1 : -1), i, si, j, sj);
      for (int s = 0; s < 2; ++s)
        terms.push_back({-J, {{mode(i, s), true}, {mode(i, 1 - s), false}, {mode(j, 1 - s), true}, {mode(j, s), false}}});
      for (const auto &[x, y] : {std::pair{i, j}, std::pair{j, i}})
        terms.push_back({J, {{mode(x, 0), true}, {mode(x, 1), true}, {mode(y, 1), false}, {mode(y, 0), false}}});
    }

  const auto key = [](unsigned state) {
    int up = 0, down = 0;
    for (int m = 0; m < modes; ++m)
      if (state & (1u << m)) (m % 2 ? down : up)++;
    return std::pair{up + down, up - down};
  };
  std::map<std::pair<int, int>, std::vector<unsigned>> sectors;
  for (unsigned state = 0; state < dim; ++state) sectors[key(state)].push_back(state);
  std::vector<double> spectrum;
  for (const auto &sector : sectors) {
    const auto &states = sector.second;
    std::map<unsigned, Eigen::Index> position;
    for (std::size_t i = 0; i < states.size(); ++i) position[states[i]] = Eigen::Index(i);
    Eigen::MatrixXd H = Eigen::MatrixXd::Zero(Eigen::Index(states.size()), Eigen::Index(states.size()));
    for (std::size_t col = 0; col < states.size(); ++col)
      for (const auto &[coefficient, factors] : terms) {
        unsigned state = states[col];
        double sign = 1;
        const auto bits = std::accumulate(factors.rbegin(), factors.rend(), state, [](unsigned s, const Factor &f) {
          return s ^ (1u << f.mode);
        });
        if (!apply(factors, state, sign)) continue;
        H(position.at(bits), Eigen::Index(col)) += coefficient * sign;
      }
    check((H - H.transpose()).cwiseAbs().maxCoeff() < 1e-14, "the exact Hamiltonian is not symmetric");
    const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> eigen(H, Eigen::EigenvaluesOnly);
    check(eigen.info() == Eigen::Success, "Could not diagonalize the exact Hamiltonian.");
    for (const auto e : eigen.eigenvalues()) spectrum.push_back(e);
  }
  std::sort(spectrum.begin(), spectrum.end());
  return Eigen::Map<const Eigen::VectorXd>(spectrum.data(), Eigen::Index(spectrum.size()));
}

// The seed's spectrum: each energy times its spin multiplicity, times SCALE, sorted, the lowest zero
std::vector<double> seed_spectrum(const fs::path &data_file) {
  std::ifstream file(data_file);
  check(bool(file), "Cannot read " + data_file.string());
  double scale = 0;
  std::ostringstream numeric;
  for (std::string line; std::getline(file, line);) {
    if (line.starts_with("f")) break;
    if (line.starts_with("# SCALE")) scale = std::stod(line.substr(7));
    if (!line.starts_with('#')) numeric << line << '\n';
  }
  check(scale > 0, "no SCALE in the seed");
  std::istringstream data(numeric.str());
  unsigned channels = 0, sites = 0, blocks = 0;
  check(bool(data >> channels >> sites >> blocks) && channels == 3, "Malformed data header.");
  std::vector<double> energies;
  for (unsigned b = 0; b < blocks; ++b) {
    int charge = 0;
    unsigned multiplicity = 0, levels = 0;
    check(bool(data >> charge >> multiplicity >> levels), "Malformed subspace header.");
    for (unsigned i = 0; i < levels; ++i) {
      double energy = 0;
      check(bool(data >> energy), "Missing energy.");
      energies.insert(energies.end(), multiplicity, scale * energy);
    }
  }
  std::sort(energies.begin(), energies.end());
  return energies;
}

double run(const fs::path &dir, const std::string &model_text, const Eigen::VectorXd &exact) {
  fs::create_directories(dir);
  write(dir / "param", extra + "[param]\n" + common);
  write(dir / "model.m", model_text);
  write_chain_file(chain(), (dir / "chain.dat").string());
  const auto seed = generate_seed({dir.string()}, "seed.log");
  const auto energies = seed_spectrum(seed.data_file);
  check(energies.size() == std::size_t(exact.size()),
        "the seed has " + std::to_string(energies.size()) + " states, expected " + std::to_string(exact.size()));
  double worst = 0;
  for (std::size_t i = 0; i < energies.size(); ++i) worst = std::max(worst, std::abs(energies[i] - (exact[Eigen::Index(i)] - exact[0])));
  return worst;
}

} // namespace

int main(int argc, char **argv) {
  try {
    check(argc == 2, "Usage: workflow_three_orbital_seed <work directory>");
    const auto work = fs::absolute(argv[1]);
    fs::remove_all(work);
    const auto exact = exact_spectrum(chain());
    bool passed = true;
    for (const auto &[name, text] :
         {std::pair{"indexed", model("{d[1], d[2], d[3]}", {"d[1]", "d[2]", "d[3]"})},
          std::pair{"declared", model("{d[], a[], b[]}", {"d[]", "a[]", "b[]"})}}) {
      const auto worst = run(work / name, text, exact);
      std::cout << name << ' ' << std::setprecision(3) << worst << (worst <= 1e-10 ? "" : " FAILED") << '\n';
      passed = passed && worst <= 1e-10;
    }
    check(passed, "the seed differs from exact diagonalization");
    std::cout << "The three-orbital seed agrees with exact diagonalization.\n";
    return 0;
  } catch (const std::exception &error) {
    std::cerr << "Three-orbital seed: " << error.what() << '\n';
    return 1;
  }
}
