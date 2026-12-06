#include <cmath>
#include <complex>
#include <map>
#include <sstream>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "test_common.hpp"
#include <discarded_weight.hpp>

using namespace NRG;
using namespace std::complex_literals;

namespace {

using Energies = std::map<Invar, std::vector<double>>;
const auto unit_mult = [](const Invar &) { return 1; };

template<scalar S> auto diagonal(const std::vector<double> &d) {
  auto m = zero_matrix<S>(d.size());
  for (size_t i = 0; i < d.size(); i++) m(i, i) = S(d[i]);
  return m;
}

} // namespace

TEST(DiscardedWeight, DiagonalBlock) { // NOLINT
  DensMatElements<double> rho;
  rho[Invar(0)] = diagonal<double>({0.7, 0.2, 0.09, 0.01});
  const Energies E{{Invar(0), {0.0, 1.0, 2.0, 3.0}}};
  const auto w = evaluate_discarded_weight<double>(rho, E, unit_mult, 0.05);
  EXPECT_EQ(w.states, 4U);
  EXPECT_NEAR(w.trace, 1.0, 1e-15);
  EXPECT_NEAR(w.Emax, 3.0, 1e-15);
  EXPECT_EQ(w.window, 1U); // E_r >= 2.85
  EXPECT_NEAR(w.eps_chi, 0.01, 1e-15);
  EXPECT_NEAR(w.eps_min, 0.01, 1e-15);
  const auto wide = evaluate_discarded_weight<double>(rho, E, unit_mult, 0.5);
  EXPECT_EQ(wide.window, 2U); // E_r >= 1.5
  EXPECT_NEAR(wide.eps_chi, 0.05, 1e-15);
}

// The eigenvectors of rho are rotated with respect to the energy eigenbasis: E_r = sum_s |u_rs|^2 E_s, Eq. (15).
TEST(DiscardedWeight, RotatedBlockUsesExpectationEnergies) { // NOLINT
  const double th = 0.3, c = std::cos(th), s = std::sin(th);
  DensMatElements<double> rho;
  auto m = zero_matrix<double>(2);
  m(0, 0) = 0.9 * c * c + 0.1 * s * s;
  m(1, 1) = 0.9 * s * s + 0.1 * c * c;
  m(0, 1) = m(1, 0) = (0.9 - 0.1) * c * s;
  rho[Invar(0)] = m;
  const Energies E{{Invar(0), {0.0, 2.0}}};
  const auto w = evaluate_discarded_weight<double>(rho, E, unit_mult, 0.05);
  EXPECT_NEAR(w.Emax, 2.0 * c * c, 1e-14); // the weight-0.1 eigenvector (-s, c)
  EXPECT_EQ(w.window, 1U);
  EXPECT_NEAR(w.eps_chi, 0.1, 1e-14);
  EXPECT_NEAR(w.eps_min, 0.1, 1e-14);
  EXPECT_NEAR(w.trace, 1.0, 1e-14);
}

// A block of multiplicity 3 must give the same result as three copies of it with multiplicity 1.
TEST(DiscardedWeight, MultiplicityWeighting) { // NOLINT
  const auto A = diagonal<double>({0.1, 0.02});
  const auto B = diagonal<double>({0.6, 0.04});
  DensMatElements<double> rho_su2;
  rho_su2[Invar(0)] = A;
  rho_su2[Invar(1)] = B;
  const Energies E_su2{{Invar(0), {0.0, 4.0}}, {Invar(1), {0.0, 3.9}}};
  const auto w = evaluate_discarded_weight<double>(rho_su2, E_su2, [](const Invar &I) { return I == Invar(0) ? 3 : 1; }, 0.05);

  DensMatElements<double> rho_split;
  Energies E_split;
  for (const int k : {0, 2, 3}) {
    rho_split[Invar(k)] = A;
    E_split[Invar(k)] = {0.0, 4.0};
  }
  rho_split[Invar(1)] = B;
  E_split[Invar(1)] = {0.0, 3.9};
  const auto v = evaluate_discarded_weight<double>(rho_split, E_split, unit_mult, 0.05);

  EXPECT_EQ(w.states, 8U);
  EXPECT_NEAR(w.trace, 1.0, 1e-15);
  EXPECT_EQ(w.window, 4U); // E_r >= 3.8: three states of weight 0.02 and one of weight 0.04
  EXPECT_NEAR(w.eps_chi, (3 * 0.02 + 0.04) / 4, 1e-15);
  EXPECT_NEAR(w.eps_min, 0.02, 1e-15);
  EXPECT_EQ(v.states, w.states);
  EXPECT_EQ(v.window, w.window);
  EXPECT_NEAR(v.eps_chi, w.eps_chi, 1e-15);
  EXPECT_NEAR(v.eps_min, w.eps_min, 1e-15);
  EXPECT_NEAR(v.trace, w.trace, 1e-15);
}

// [[0.6, 0.2i], [-0.2i, 0.4]] is unitarily equivalent to [[0.6, 0.2], [0.2, 0.4]] by a phase on the second state,
// which leaves E_r unchanged. Eigenvalues 0.5 +- sqrt(0.05).
TEST(DiscardedWeight, ComplexBlockMatchesRealEquivalent) { // NOLINT
  DensMatElements<std::complex<double>> rc;
  auto mc = zero_matrix<std::complex<double>>(2);
  mc(0, 0) = 0.6;
  mc(1, 1) = 0.4;
  mc(0, 1) = 0.2i;
  mc(1, 0) = -0.2i;
  rc[Invar(0)] = mc;
  DensMatElements<double> rr;
  auto mr = zero_matrix<double>(2);
  mr(0, 0) = 0.6;
  mr(1, 1) = 0.4;
  mr(0, 1) = mr(1, 0) = 0.2;
  rr[Invar(0)] = mr;
  const Energies E{{Invar(0), {0.0, 1.0}}};
  const auto wc = evaluate_discarded_weight<std::complex<double>>(rc, E, unit_mult, 0.05);
  const auto wr = evaluate_discarded_weight<double>(rr, E, unit_mult, 0.05);
  const double lmin = 0.5 - std::sqrt(0.05);
  EXPECT_NEAR(wc.eps_min, lmin, 1e-14);
  EXPECT_NEAR(wc.eps_chi, lmin, 1e-14); // the smaller eigenvalue has the larger energy, |v_1|^2 = 1 - lmin
  EXPECT_NEAR(wc.Emax, 1.0 - lmin, 1e-14);
  EXPECT_NEAR(wc.trace, 1.0, 1e-14);
  EXPECT_NEAR(wr.eps_chi, wc.eps_chi, 1e-14);
  EXPECT_NEAR(wr.Emax, wc.Emax, 1e-14);
}

TEST(DiscardedWeight, EmptyAndZeroDimensionBlocks) { // NOLINT
  DensMatElements<double> rho;
  const Energies none;
  const auto w0 = evaluate_discarded_weight<double>(rho, none, unit_mult, 0.05);
  EXPECT_EQ(w0.states, 0U);
  EXPECT_EQ(w0.window, 0U);
  EXPECT_EQ(w0.eps_chi, 0.0);
  rho[Invar(0)] = zero_matrix<double>(0); // completely truncated subspace: skipped, no energies needed
  rho[Invar(1)] = diagonal<double>({1.0});
  const Energies E{{Invar(1), {0.0}}};
  const auto w = evaluate_discarded_weight<double>(rho, E, unit_mult, 0.05);
  EXPECT_EQ(w.states, 1U);
  EXPECT_EQ(w.window, 1U); // Emax = 0: the single state forms the window
  EXPECT_NEAR(w.eps_chi, 1.0, 1e-15);
}

TEST(DiscardedWeight, RejectsInvalidInput) { // NOLINT
  DensMatElements<double> rho;
  rho[Invar(0)] = diagonal<double>({0.5, 0.5});
  const Energies E{{Invar(0), {0.0, 1.0}}};
  EXPECT_THROW(evaluate_discarded_weight<double>(rho, E, unit_mult, 0.0), std::invalid_argument);
  EXPECT_THROW(evaluate_discarded_weight<double>(rho, E, unit_mult, 1.0), std::invalid_argument);
  const Energies short_E{{Invar(0), {0.0}}};
  EXPECT_THROW(evaluate_discarded_weight<double>(rho, short_E, unit_mult, 0.05), std::logic_error);
}

// Degenerate ground states in subspaces (Q,2S+1) = (0,1) and (1,2): g = 2*1 + 1*2 = 4 states.
TEST(DiscardedWeight, GroundStateProjector) { // NOLINT
  Params P;
  auto Sym = setup_Sym<double>(P);
  std::istringstream ss("0 1\n3 0 0 5\n1 2\n2 1e-9 3\n");
  P.absolute = true;
  DiagInfo<double> diag(ss, 2, P);
  size_t g = 0;
  const auto rho = ground_state_projector<double>(diag, Sym->multfnc(), 1e-6, &g);
  EXPECT_EQ(g, 4U);
  ASSERT_EQ(rho.size(), 2U);
  EXPECT_EQ(size1(rho.at(Invar(0, 1))), 2U);
  EXPECT_EQ(size1(rho.at(Invar(1, 2))), 1U);
  EXPECT_DOUBLE_EQ(rho.at(Invar(0, 1))(0, 0), 0.25);
  EXPECT_DOUBLE_EQ(rho.at(Invar(1, 2))(0, 0), 0.25);
  EXPECT_NEAR(rho.trace(Sym->multfnc()), 1.0, 1e-15);
  const auto strict = ground_state_projector<double>(diag, Sym->multfnc(), 1e-12);
  EXPECT_EQ(strict.size(), 1U);
  EXPECT_NEAR(strict.trace(Sym->multfnc()), 1.0, 1e-15);
}

TEST(DiscardedWeight, SummaryIgnoresUntruncatedShells) { // NOLINT
  std::vector<DiscardedWeightRow> rows(3);
  rows[0].n = 2; rows[0].truncated = true;  rows[0].w.eps_chi = 1e-10; rows[0].w.eps_min = 1e-14;
  rows[1].n = 0; rows[1].truncated = false; rows[1].w.eps_chi = 1e-3;  rows[1].w.eps_min = 1e-3;
  rows[2].n = 1; rows[2].truncated = true;  rows[2].w.eps_chi = 1e-12; rows[2].w.eps_min = 1e-13;
  for (auto &r : rows) r.kept = 100; // rank_bound defaults to 0: every truncated shell counts as rank deficient
  const auto s = summarize_discarded_weight(rows);
  EXPECT_EQ(s.rows.front().n, 0U);
  EXPECT_EQ(s.eps_chi, 1e-10);
  EXPECT_EQ(*s.n_chi, 2U);
  EXPECT_EQ(s.eps_min, 1e-13);
  EXPECT_EQ(*s.n_min, 1U);
  EXPECT_EQ(s.rank_deficient, 2U); // the untruncated shell 0 is not counted
  rows[0].rank_bound = rows[2].rank_bound = 1e6;
  EXPECT_EQ(summarize_discarded_weight(rows).rank_deficient, 0U);
  rows[0].truncated = rows[2].truncated = false;
  const auto none = summarize_discarded_weight(rows);
  EXPECT_FALSE(none.n_chi.has_value());
  EXPECT_EQ(none.eps_chi, 0.0);
}

// Entanglement spectrum: the eigenvalues of rho are returned with their block labels, converted to xi = -ln rho_r,
// sorted, and eigenvalues below the relative floor are dropped.
TEST(DiscardedWeight, EntanglementSpectrum) { // NOLINT
  DensMatElements<double> rho;
  rho[Invar(0)] = diagonal<double>({0.5, 1e-20});
  rho[Invar(1)] = diagonal<double>({0.2, 0.1});
  const Energies E{{Invar(0), {0.0, 3.0}}, {Invar(1), {1.0, 2.0}}};
  std::vector<std::pair<double, Invar>> spectrum;
  const auto w = evaluate_discarded_weight<double>(rho, E, [](const Invar &I) { return I == Invar(1) ? 2 : 1; }, 0.05,
                                                   &spectrum);
  EXPECT_EQ(spectrum.size(), 4U);
  EXPECT_NEAR(w.trace, 0.5 + 2 * 0.3, 1e-15);
  const auto levels = entanglement_levels(spectrum);
  ASSERT_EQ(levels.size(), 3U); // 1e-20 is below 1e-15 * 0.5
  EXPECT_NEAR(levels[0].xi, -std::log(0.5), 1e-14);
  EXPECT_EQ(levels[0].I, Invar(0));
  EXPECT_NEAR(levels[1].xi, -std::log(0.2), 1e-14);
  EXPECT_NEAR(levels[2].xi, -std::log(0.1), 1e-14);
  EXPECT_EQ(levels[2].I, Invar(1));
  EXPECT_TRUE(entanglement_levels({}).empty());
  EXPECT_TRUE(entanglement_levels({{0.0, Invar(0)}}).empty());
}
