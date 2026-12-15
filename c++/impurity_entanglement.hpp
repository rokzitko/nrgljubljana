// Bare-impurity von Neumann entropy in the equally weighted final ground space.
#ifndef NRG_IMPURITY_ENTANGLEMENT_HPP
#define NRG_IMPURITY_ENTANGLEMENT_HPP

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <functional>
#include <iomanip>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

#include <fmt/format.h>

#include "eigen.hpp"
#include "impurity_subsystem.hpp"
#include "operators.hpp"

namespace NRG {

struct ImpurityEntropy {
  size_t degeneracy;
  std::vector<double> eigenvalues;
  double trace = 0.0;
  double entropy = 0.0;
};

// Expectation values of impurity matrix units tensored with the bath identity give the partial trace,
// including the trace over the Wilson orbitals already diagonalized with the impurity in the seed.
template<typename Expectation>
ImpurityEntropy impurity_entropy(const ImpuritySubsystem &impurity, const SymmetryTraits &sym, size_t degeneracy, Expectation expect) {
  constexpr double tol = 1e-10;
  const auto probability = [&](const std::string &name) {
    const auto value = expect(name);
    if (!std::isfinite(std::real(value)) || !(std::abs(std::imag(value)) <= tol))
      throw std::runtime_error("Invalid impurity probability for " + name);
    return std::real(value);
  };
  ImpurityEntropy result{degeneracy, {}};
  auto &p = result.eigenvalues;
  if (impurity.two_spin) {
    if (sym.field) {
      for (const auto &name : impurity.singlets(sym)) p.push_back(probability(name));
    } else {
      // The ground-space projector is rotationally invariant, and the impurity is a single irrep.
      const auto dim = *impurity.two_spin + 1;
      p.assign(dim, 1.0 / dim);
    }
  } else {
    const double p0 = probability("P0"), p2 = probability("P2");
    // Diagonalize the even block [[p0, F], [conj(F), p2]], F = <d_up^dagger d_down^dagger>.
    // Evaluate the shift from the diagonal to avoid cancellation for small admixtures.
    const double f = sym.pairing ? std::abs(expect("pair_d")) : 0.0;
    const double half_gap = 0.5 * std::abs(p0 - p2);
    const double shift = f == 0.0 ? 0.0 : f * (f / (std::hypot(half_gap, f) + half_gap));
    p = {std::max(p0, p2) + shift, std::min(p0, p2) - shift};
    if (sym.field) {
      p.push_back(probability("Pu"));
      p.push_back(probability("Pd"));
    } else {
      p.insert(p.end(), 2, 0.5 * probability("P1"));
    }
  }
  result.trace = std::accumulate(p.begin(), p.end(), 0.0);
  if (!(std::abs(result.trace - 1.0) <= tol))
    throw std::runtime_error(fmt::format("Invalid impurity density matrix trace: {}", result.trace));
  for (auto &x : p) {
    if (x < -tol) throw std::runtime_error(fmt::format("Negative impurity density matrix eigenvalue: {}", x));
    x = std::max(0.0, x);
  }
  std::ranges::sort(p, std::greater<>{});
  const double norm = std::accumulate(p.begin(), p.end(), 0.0);
  for (auto &x : p) {
    x /= norm;
    if (x > 0) result.entropy -= x * std::log(x);
  }
  return result;
}

template<scalar S, typename MF>
void measure_impurity_entanglement(const ImpuritySubsystem &impurity, const DiagInfo<S> &diag, const Operators<S> &ops, MF mult, const Params &P) {
  const auto ground = ground_space(diag, mult, P.grouptol);
  // Average the density matrices before taking the entropy. Each reduced scalar occurs mult(I) times.
  const auto expect = [&](const std::string &name) {
    const auto &op = ops.impurity.contains(name) ? ops.impurity.at(name) : ops.ops.at(name);
    S value{};
    for (const auto &[I, count] : ground.levels) {
      const auto &block = op.at({I, I});
      value += double(mult(I)) * block.diagonal().head(count).sum();
    }
    return value / double(ground.degeneracy);
  };
  const auto result = impurity_entropy(impurity, *find_symmetry_traits(P.symtype.value()), ground.degeneracy, expect);
  const bool mixed = result.degeneracy > 1;
  const auto description = mixed ? "Impurity entropy of the ground-space mixture" : "Impurity entanglement entropy";
  auto out = safe_open("impurity_entanglement.dat");
  out << std::setprecision(std::numeric_limits<double>::max_digits10);
  out << "# " << description << " (nats); " << impurity.description() << "; grouptol=" << P.grouptol.value() << '\n';
  out << "# N g mixed trace S_vN";
  for (const auto i : range0(result.eigenvalues.size())) out << " lambda_" << i;
  out << '\n' << P.Nmax << ' ' << result.degeneracy << ' ' << int(mixed) << ' ' << result.trace << ' ' << result.entropy;
  for (const auto x : result.eigenvalues) out << ' ' << x;
  out << '\n';
  out.close();
  if (!out) throw std::runtime_error("Error writing impurity_entanglement.dat");
  fmt::print("{}: S_vN={:.12g} nats (g={})\n", description, result.entropy, result.degeneracy);
}

} // namespace NRG

#endif
