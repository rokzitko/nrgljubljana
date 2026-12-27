#include <limits>
#include <cstdio>
#include <string>
#include <sstream>
#include <vector>
#include <gtest/gtest.h>

#include "test_common.hpp"
#include <core.hpp>
#include <floquet.hpp>
#include <spectrum.hpp>
#include <truncation.hpp>

using namespace NRG;

TEST(Core, ThermodynamicTracesUseTheSameUnroundedLevels) {
  for (const std::string name : {"QS", "SL"}) {
    if (!find_symmetry_traits(name)->compiled) continue;
    SCOPED_TRACE(name);
    Params P;
    P.absolute = true;
    const auto sym = set_symmetry<double>(P, name, 1);
    const Step step(P);
    const double gap = 5e-16;
    P.betabar = step.energyscale() / gap;
    P.fixeps = 2 * gap;
    DiagInfo<double> diag;
    const auto I = name == "SL" ? Invar(1) : Invar(1, 2);
    diag[I] = NRG::Eigen<double>(std::vector<double>{0., gap}, 1.);
    fix_diag_splittings(diag, P);
    ASSERT_EQ(diag.at(I).values.corr(1), 0.);
    Stats<double> stats(P, sym->get_td_fields(), 0., "td_two_levels");
    calculate_TD(step, diag, stats, *sym, P);
    EXPECT_NEAR(stats.Z, sym->mult(I) * (1. + std::exp(-1.)), 1e-15);
    std::ostringstream out;
    stats.td.allfields.save_values(out);
    std::istringstream row(out.str());
    double T, spin, q, q2, variance, E;
    ASSERT_TRUE(row >> T);
    if (name == "QS") {
      ASSERT_TRUE(row >> spin);
      EXPECT_DOUBLE_EQ(spin, 0.25);
    }
    ASSERT_TRUE(row >> q >> q2);
    EXPECT_DOUBLE_EQ(q, 1.);
    EXPECT_DOUBLE_EQ(q2, 1.);
    if (name == "SL") {
      ASSERT_TRUE(row >> variance);
      EXPECT_DOUBLE_EQ(variance, 0.);
    }
    ASSERT_TRUE(row >> E);
    EXPECT_NEAR(E, 1. / (1. + std::exp(1.)), 1e-10);
  }
  std::remove("td_two_levels");
}

TEST(Core, HighestRetainedUsesSafeguardWithoutFullSort) { // NOLINT
  Params P;
  P.keep = 2;
  P.keepmin = 1;
  P.safeguard = 0.1;
  P.safeguardmax = 2;

  DiagInfo<double> diag;
  diag[Invar()] = NRG::Eigen<double>(std::vector<double>{2.0, 0.0, 1.0, 1.05}, 1.0);

  Step step(P);
  EXPECT_DOUBLE_EQ(highest_retained(step, diag, P), 1.05);
}

TEST(Core, TruncationReportsStatesLimitedByKeep) { // NOLINT
  const auto limited = [](const size_t keep, const double keepenergy, const std::vector<double> &energies, const size_t nrkept) {
    Params P;
    P.keep = keep;
    P.keepenergy = keepenergy;
    P.safeguard = 0.0;
    Step step(P);
    DiagInfo<double> diag;
    auto scaled = energies;
    for (auto &e : scaled) e *= step.unscale();
    diag[Invar()] = NRG::Eigen<double>(scaled, 1.0);
    const auto result = truncate_prepare(step, diag, [](const Invar &) { return 1; }, P);
    EXPECT_EQ(diag[Invar()].getnrkept(), nrkept);
    return result;
  };
  const std::vector<double> energies{0.0, 1.0, 2.0, 3.0, 4.0};
  EXPECT_FALSE(limited(4, 2.5, energies, 4)); // one state above the cutoff is retained
  EXPECT_TRUE(limited(3, 2.5, energies, 3));  // all states below the cutoff, but not the additional one
  EXPECT_TRUE(limited(2, 2.5, energies, 2));
  EXPECT_FALSE(limited(5, 10.0, energies, 5)); // nothing is discarded
  EXPECT_FALSE(limited(2, -1.0, energies, 2)); // fixed number of states
}

TEST(Core, KeepallTrimsEachIterationNumber) { // NOLINT
  Params P;
  P.keepall = "0 ,\t2, 12 ";
  Step step(P);

  EXPECT_TRUE(keepall(step, P));
  step.set(1);
  EXPECT_FALSE(keepall(step, P));
  step.set(2);
  EXPECT_TRUE(keepall(step, P));
  step.set(12);
  EXPECT_TRUE(keepall(step, P));
}

TEST(Core, TanhPatchingUsesLinearLimitAtTinySteepness) { // NOLINT
  Params P;
  P.Nmax = 3;
  P.NN1 = true; // shell 1 must have neighbours on both sides
  Step step(P);
  step.set(1);

  for (const auto steepness : {0.0, std::numeric_limits<double>::denorm_min(), std::numeric_limits<double>::min()}) {
    P.NNtanh = steepness;
    EXPECT_DOUBLE_EQ(windowfunction(1.25, 1.0, 2.0, 3.0, step, P), 0.25);
    EXPECT_DOUBLE_EQ(windowfunction(2.25, 1.0, 2.0, 3.0, step, P), 0.75);
  }

  P.NNtanh = 4.0;
  const auto rising = windowfunction(1.25, 1.0, 2.0, 3.0, step, P);
  const auto falling = windowfunction(2.25, 1.0, 2.0, 3.0, step, P);
  EXPECT_GT(rising, 0.0);
  EXPECT_LT(rising, 0.25);
  EXPECT_DOUBLE_EQ(rising + falling, 1.0);
}

TEST(Core, ComplementaryShellWindows) {
  Params P;
  P.Nmax = 10;
  P.Ninit = 1;
  P.Lambda = 3.;
  for (size_t channels : {1, 2, 3}) for (bool interleaved : {false, true}) for (bool adjacent : {false, true})
    for (bool average : {false, true}) for (bool even : {false, true}) for (bool absolute : {false, true})
      for (double steepness : {0., 4.}) for (auto run : {RUNTYPE::NRG, RUNTYPE::DMNRG}) {
        P.channels = channels;
        P.substeps = interleaved;
        P.NN1 = adjacent;
        P.NN2avg = average;
        P.NN2even = even;
        P.absolute = absolute;
        P.NNtanh = steepness;
        Step step(P, run);
        const int first = step.nrg() ? 0 : 1; // forward run includes the seed
        for (double e : {0., .03, .17, .42, .71, 1., 1.99, 2.45, 3.7, 5., 100.}) {
          double sum = 0;
          for (int n = first; n < int(P.Nmax); ++n) {
            step.set(n);
            sum += ShellWindow(step, P)(e);
          }
          ASSERT_NEAR(sum, 1., 1e-14) << e;
        }
      }
}

TEST(Core, SeedParityAndSingleShell) {
  Params P;
  P.Nmax = 1;
  P.NN2even = false;
  Step ft(P), dm(P, RUNTYPE::DMNRG);
  for (bool average : {false, true}) {
    P.NN2avg = average;
    ft.set(-1);
    EXPECT_DOUBLE_EQ(ShellWindow(ft, P)(100.), average ? .5 : 1.);
    ft.set(0);
    EXPECT_DOUBLE_EQ(ShellWindow(ft, P)(100.), average ? .5 : 0.);
    EXPECT_DOUBLE_EQ(ShellWindow(dm, P)(100.), 1.);
    EXPECT_DOUBLE_EQ(ShellWindow(dm, P)(0.), 1.);
  }
}

TEST(Core, InterleavedGlobalOperators) {
  for (const std::string name : {"QSZ", "QS", "SPU1", "SPSU2", "NONE", "P", "SPZ4", "QSZ4"}) {
    if (!find_symmetry_traits(name)->compiled) continue;
    SCOPED_TRACE(name);
    Params P;
    P.substeps = true;
    const auto sym = set_symmetry<double>(P, name, 2);
    Step step(P);
    InvType qns(Invar::invdim, 0);
    for (const auto i : range0(qns.size()))
      if (Invar::qntype[i] == multiplicative) qns[i] = 1;
    if (Invar::names.contains("SS")) qns[Invar::names.at("SS")] = 1;
    DiagInfo<double> seed, diag;
    seed[Invar(qns)] = NRG::Eigen<double>(std::vector<double>{0.}, 1.);
    const SubspaceStructure subs(seed, *sym);
    for (const auto &[I, sub] : subs) {
      if (!sub.total()) continue;
      diag[I] = NRG::Eigen<double>(std::vector<double>(sub.total()), 1.);
      split_in_blocks_Eigen(diag.at(I), sub, true);
    }
    const auto site = [&](int n, const std::string &op) {
      step.set(n);
      MatrixElements<double> m;
      for (const auto &[I, eig] : diag) m[{I, I}] = zero_matrix<double>(eig.getnrall());
      sym->recalc_global(step, diag, op, m);
      return m;
    };
    const auto norm2 = [&](const auto &m) {
      double sum = 0;
      for (const auto &[II, block] : m) sum += sym->mult(II.first) * block.squaredNorm();
      return sum;
    };
    if (name == "QSZ" || name == "QSZ4") {
      EXPECT_DOUBLE_EQ(norm2(site(0, "Q1u")), 1.);
      EXPECT_DOUBLE_EQ(norm2(site(1, "Q1u")), 0.);
      continue;
    }
    if (name != "NONE" && name != "P") {
      EXPECT_DOUBLE_EQ(norm2(site(0, "Q1")), 6.);
      EXPECT_DOUBLE_EQ(norm2(site(1, "Q1")), 0.);
      EXPECT_DOUBLE_EQ(norm2(site(0, "Q2")), 0.);
      EXPECT_DOUBLE_EQ(norm2(site(1, "Q2")), 6.);
      EXPECT_DOUBLE_EQ(singlet_mean(site(0, "Qdiff"), sym->multfnc()), -1.);
      EXPECT_DOUBLE_EQ(singlet_mean(site(1, "Qdiff"), sym->multfnc()), 1.);
    }
    if (name != "QS") {
      const auto a = site(0, "Iptot"), b = site(1, "Iptot"), c = site(2, "Iptot");
      EXPECT_NEAR(norm2(a), 1., 1e-14);
      for (const auto &[II, block] : a) {
        EXPECT_EQ(block, b.at(II));
        EXPECT_EQ(block, -c.at(II));
      }
    }
  }
}

TEST(Core, FloquetCriterionPreservesExtendedZoneOrdering) { // NOLINT
  const Invar sector;
  DiagInfo<double> diag;
  diag[sector] = NRG::Eigen<double>(std::vector<double>{10.0, 4.0, 7.0}, 1.0);
  MatrixElements<double> mode;
  mode[Twoinvar(sector, sector)] = zero_matrix<double>(3);
  mode.at(Twoinvar(sector, sector))(0, 0) = 2.0;
  mode.at(Twoinvar(sector, sector))(1, 1) = -1.0;
  mode.at(Twoinvar(sector, sector))(2, 2) = 0.5;

  const auto prepared = calculate_floquet_criteria(diag, mode, 2.0, {-1.0, 2.0});
  EXPECT_DOUBLE_EQ(prepared.minimum_energy, 4.0);
  EXPECT_EQ(prepared.values.at(sector), (std::vector<double>{10.0, 8.0, 7.0}));

  for (size_t i = 0; i < prepared.values.at(sector).size(); i++)
    diag.at(sector).values.set_crit(i, prepared.values.at(sector)[i]);
  diag.sort_by_c();
  const auto lowest_criterion = diag.find_Clw();
  diag.shift(prepared.minimum_energy, lowest_criterion);
  EXPECT_EQ(diag.at(sector).values.all_rel(), (std::vector<double>{3.0, 0.0, 6.0}));
  EXPECT_EQ(diag.at(sector).values.all_crit(), (std::vector<double>{0.0, 1.0, 3.0}));
}

TEST(Core, FloquetCriterionRejectsMissingBlockWithoutInsertion) { // NOLINT
  DiagInfo<double> diag;
  diag[Invar()] = NRG::Eigen<double>(std::vector<double>{1.0}, 1.0);
  MatrixElements<double> mode;
  const auto original_size = mode.size();

  EXPECT_THROW(calculate_floquet_criteria(diag, mode, 1.0, {0.0, 0.0}), std::invalid_argument);
  EXPECT_EQ(mode.size(), original_size);
}

TEST(Core, FloquetCriterionValidatesNumbersAndShapeBeforeMutation) { // NOLINT
  const Invar sector;
  DiagInfo<std::complex<double>> diag;
  diag[sector] = NRG::Eigen<std::complex<double>>(std::vector<double>{1.0, 2.0}, 1.0);
  MatrixElements<std::complex<double>> mode;
  mode[Twoinvar(sector, sector)] = zero_matrix<std::complex<double>>(2);
  mode.at(Twoinvar(sector, sector))(0, 0) = -1.0;
  mode.at(Twoinvar(sector, sector))(1, 1) = 1.0;
  const auto original_criteria = diag.at(sector).values.all_crit();

  auto wrong_shape = mode;
  wrong_shape.at(Twoinvar(sector, sector)).resize(1, 1);
  EXPECT_THROW(calculate_floquet_criteria(diag, wrong_shape, 1.0, {-1.0, 1.0}), std::invalid_argument);

  auto complex_diagonal = mode;
  complex_diagonal.at(Twoinvar(sector, sector))(0, 0) = std::complex<double>(-1.0, 1e-3);
  EXPECT_THROW(calculate_floquet_criteria(diag, complex_diagonal, 1.0, {-1.0, 1.0}), std::invalid_argument);

  auto out_of_range = mode;
  out_of_range.at(Twoinvar(sector, sector))(1, 1) = 2.0;
  EXPECT_THROW(calculate_floquet_criteria(diag, out_of_range, 1.0, {-1.0, 1.0}), std::invalid_argument);

  auto nonfinite = mode;
  nonfinite.at(Twoinvar(sector, sector))(0, 0) = std::numeric_limits<double>::infinity();
  EXPECT_THROW(calculate_floquet_criteria(diag, nonfinite, 1.0, {-1.0, 1.0}), std::invalid_argument);

  EXPECT_EQ(diag.at(sector).values.all_crit(), original_criteria);
}

TEST(Core, FloquetCriterionAcceptsRoundoffScaleImaginaryPart) { // NOLINT
  const Invar sector;
  DiagInfo<std::complex<double>> diag;
  diag[sector] = NRG::Eigen<std::complex<double>>(std::vector<double>{1.0}, 1.0);
  MatrixElements<std::complex<double>> mode;
  mode[Twoinvar(sector, sector)] = zero_matrix<std::complex<double>>(1);
  mode.at(Twoinvar(sector, sector))(0, 0) = std::complex<double>(0.5, 1e-15);

  EXPECT_NO_THROW(calculate_floquet_criteria(diag, mode, 1.0, {-1.0, 1.0}));
}

// Two states with the period-averaged energies 0 and 1 and the mean mode numbers 0.25 and -0.4, Omega=3
TEST(Core, FloquetPeriodWeightsCountEachStateOnce) { // NOLINT
  const auto weights = [](const int first, const int last, const double shift) {
    std::vector<double> energies, modes;
    for (int l = first; l <= last; l++)
      for (const auto &[mean_energy, mu] : {std::pair{0.0, 0.25}, std::pair{1.0, -0.4}}) {
        energies.push_back(mean_energy + (mu + l) * 3.0 + shift);
        modes.push_back(mu + l);
      }
    const Invar sector;
    DiagInfo<double> diag;
    diag[sector] = NRG::Eigen<double>(energies, 1.0);
    MatrixElements<double> mode;
    mode[Twoinvar(sector, sector)] = zero_matrix<double>(modes.size());
    for (size_t i = 0; i < modes.size(); i++) mode.at(Twoinvar(sector, sector))(i, i) = modes[i];
    std::vector<double> sums(2);
    const auto result = floquet_period_weights(diag, mode, 3.0, 2.0);
    for (size_t i = 0; i < modes.size(); i++) sums[i % 2] += result.at(sector)[i];
    return sums;
  };
  // The result depends neither on the number of replicas nor on the zero of energy.
  for (const auto &sums : {weights(-1, 1, 0.0), weights(-6, 6, 0.0), weights(-1, 9, 0.0), weights(-1, 1, 1e4)}) {
    EXPECT_NEAR(sums[0], 1.0, 1e-9);
    EXPECT_NEAR(sums[1], std::exp(-2.0), 1e-9);
  }
  // Only replicas at the edge of the mode window
  EXPECT_EQ(weights(-5, -3, 0.0), (std::vector<double>{0.0, 0.0}));
}

// The truncation can discard the lowest replicas. The weights of the retained states must not underflow.
TEST(Core, FloquetEnsembleStartsAtLowestRetainedState) { // NOLINT
  const auto results = [](const double lowest) {
    auto P = Params();
    P.floquet = true;
    P.T = 0.5;
    auto Sym = set_symmetry<double>(P, "QS", 1);
    const Step step(P);
    const Invar I(0, 2); // doublet: the multiplicity is 2
    DiagInfo<double> diag;
    diag[I] = NRG::Eigen<double>(std::vector<double>{lowest, lowest + 1.0}, step.scale());
    Operators<double> a;
    a.ops["op"][{I, I}] = id_matrix<double>(2);
    a.ops.at("op").at({I, I})(1, 1) = 3.0;
    Stats<double> stats(P, {}, 0.0);
    EXPECT_TRUE(measure_singlet(2.0, stats, a, Sym->multfnc(), diag, P));
    calc_Z(step, stats, diag, Sym->multfnc(), P);
    const auto rho = init_rho(step, diag, *Sym, P).at(I);
    return std::vector<double>{std::real(stats.expv.at("op")), stats.Zft, rho(0, 0), rho(1, 1)};
  };
  const auto reference = results(0.0);
  const auto w = std::exp(-2.0);
  EXPECT_NEAR(reference[0], (1.0 + 3.0 * w) / (1.0 + w), 1e-14);
  EXPECT_NEAR(2.0 * (reference[2] + reference[3]), 1.0, 1e-14);
  const auto shifted = results(1e4);
  for (size_t i = 0; i < reference.size(); i++) EXPECT_NEAR(shifted[i], reference[i], 1e-11);
}

TEST(Core, FloquetModeOperatorIsRetainedForDmSweep) { // NOLINT
  Params P;
  P.floquet = true;
  Step dm_step(P, RUNTYPE::DMNRG);
  Oprecalc<double>::Ops selected;

  EXPECT_TRUE(selected.do_s("m", P, dm_step));
  EXPECT_FALSE(selected.do_s("other", P, dm_step));
}

TEST(Core, WilsonChainRecalcBeforeNextForwardStep) { // NOLINT
  Params P;
  P.Nmax = 2;
  P.dump_f = true;
  P.checksumrules = true;
  P.logall = true;
  Step forward(P), replay(P, RUNTYPE::DMNRG);
  EXPECT_TRUE(need_recalc_irreducible(forward));
  EXPECT_FALSE(need_recalc_irreducible(replay));

  forward.set_last();
  replay.set_last();
  EXPECT_FALSE(need_recalc_irreducible(forward));
  EXPECT_FALSE(need_recalc_irreducible(replay));
}

int main(int argc, char **argv) {
   ::testing::InitGoogleTest(&argc, argv);
   return RUN_ALL_TESTS(); // NOLINT
}
