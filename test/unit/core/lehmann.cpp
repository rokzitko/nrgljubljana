#include <array>
#include <cmath>
#include <complex>
#include <filesystem>
#include <fstream>
#include <gtest/gtest.h>
#include "test_common.hpp"
#include <core.hpp>

namespace {

using C = std::complex<double>;
using namespace std::complex_literals;

class Lehmann : public ::testing::Test {
  const std::filesystem::path previous = std::filesystem::current_path();
  Workdir directory{std::filesystem::temp_directory_path().string()};
 protected:
  Params P;
  Lehmann() {
    std::filesystem::current_path(directory.get());
    P.Nmax = 1;
    P.T = 0.1;
    P.mats = 2;
    P.prec_xy = 17;
    P.broaden = false;
    P.savebins = true;
    P.discard_trim = 0;
    P.emin = 1e-12;
    P.emax = 10;
    P.bins = 10;
  }
  ~Lehmann() override { std::filesystem::current_path(previous); }

  static C first(const std::string &algo) {
    std::ifstream input("corr_" + algo + "_dens_X-X.dat");
    double w{}, x{}, y{};
    EXPECT_TRUE(input >> w >> x >> y);
    return {x, y};
  }
  static std::pair<double, double> weights(const std::string &algo) {
    std::ifstream input("corr_" + algo + "_dens_X-X.bin", std::ios::binary);
    EXPECT_TRUE(input);
    double pair[2], positive = 0, negative = 0;
    while (input.read(reinterpret_cast<char *>(pair), sizeof(pair)))
      (pair[0] > 0 ? positive : negative) += pair[1];
    return {positive, negative};
  }
};

TEST_F(Lehmann, GreaterAndSignedLesser) {
  P.Nmax = 2;
  Step step(P, RUNTYPE::DMNRG);
  Stats<double> stats(P, {}, 0.0);
  const Invar I;
  NRG::Eigen<double> eig({0., 1.}, 1.);
  eig.truncate_prepare(1);
  DensMatElements<double> rho;
  rho[I] = id_matrix<double>(1);
  auto x = zero_matrix<double>(2);
  x(1, 0) = 2;
  x(0, 1) = 3;
  for (const auto gt : {gf_type::bosonic, gf_type::fermionic}) {
    Algo_CFSgt<double> greater("X-X", "corr", gt, P);
    Algo_CFSls<double> lesser("X-X", "corr", gt, P);
    Algo_CFS<double> total("X-X", "corr", gt, P);
    for (Algo<double> *a : std::array<Algo<double> *, 3>{&greater, &lesser, &total}) {
      a->begin(step);
      a->calc(step, eig, eig, x, x, 1., I, I, rho, stats);
      a->end(step);
      a->save();
    }
    const double minus = gt == gf_type::bosonic ? -9. : 9.;
    EXPECT_EQ(weights("CFSgt"), std::make_pair(4., 0.));
    EXPECT_EQ(weights("CFSls"), std::make_pair(0., minus));
    EXPECT_EQ(weights("CFS"), std::make_pair(4., minus));
  }
}

TEST_F(Lehmann, StaticTwoLevelResponse) {
  P.T = 1e-10;
  Step step(P);
  Stats<double> stats(P, {}, 0.);
  const Invar I;
  auto x = zero_matrix<double>(2);
  x(1, 0) = x(0, 1) = 1;
  for (const auto d : {0., 1e-20, 5e-9}) {
    RawEigen<double> raw(2, 2);
    raw.val = {0., d};
    raw.vec = id_matrix<double>(2);
    NRG::Eigen<double> eig(std::move(raw), step);
    eig.values.set_scale(1.);
    eig.values.set_shift(0.);
    eig.values.set_T_shift(0.);
    eig.values.set_corr({0., d});
    eig.subtract_GS_energy(0.);
    stats.Zft = 1. + std::exp(-d / P.T);
    stats.wnfactor[0] = 1. / stats.Zft;
    DensMatElements<double> rho;
    rho[I] = eig.diagonal_exp(1. / P.T) / stats.Zft;
    Algo_FTmats<double> ft("X-X", "corr", gf_type::bosonic, P);
    Algo_DMNRGmats<double> dm("X-X", "corr", gf_type::bosonic, P);
    Algo_FDMmats<double> fdm("X-X", "corr", gf_type::bosonic, P);
    for (Algo<double> *a : std::array<Algo<double> *, 3>{&ft, &dm, &fdm}) {
      a->begin(step);
      a->calc(step, eig, eig, x, x, 1., I, I, rho, stats);
      a->end(step);
      a->save();
    }
    const auto expected = d == 0 ? 1. : 2 * P.T * std::tanh(d / (2 * P.T)) / d;
    for (const auto name : {"FTmats", "DMNRGmats", "FDMmats"})
      EXPECT_NEAR(-P.T * first(name).real(), expected, 1e-14) << name << " delta=" << d;
  }
}

TEST_F(Lehmann, ReducedWeightsAreNotBoltzmannPartners) {
  P.Nmax = 2;
  Step step(P, RUNTYPE::DMNRG);
  Stats<double> stats(P, {}, 0.);
  const Invar I;
  DensMatElements<double> rho;
  auto x = zero_matrix<double>(2);
  x(1, 0) = 1;
  x(0, 1) = 2; // at degeneracy this distinguishes initial from final weights
  for (const double d : {0., 5e-11}) {
    NRG::Eigen<double> eig({0., d}, 1.);
    eig.values.set_T_shift(0.);
    eig.subtract_GS_energy(0.);
    stats.wnfactor[0] = 0.2 * std::exp(d / P.T);
    rho[I] = zero_matrix<double>(2);
    rho[I](0, 0) = 0.8;
    rho[I](1, 1) = 0.2;
    Algo_DMNRGmats<double> dm("X-X", "corr", gf_type::bosonic, P);
    Algo_FDMmats<double> fdm("X-X", "corr", gf_type::bosonic, P);
    for (Algo<double> *a : std::array<Algo<double> *, 2>{&dm, &fdm}) {
      if (a == &fdm) {
        eig.truncate_prepare(1);
        rho[I] = 0.8 * id_matrix<double>(1);
      }
      a->begin(step);
      a->calc(step, eig, eig, x, x, 1., I, I, rho, stats);
      a->end(step);
      a->save();
    }
    for (const auto name : {"DMNRGmats", "FDMmats"}) {
      if (d == 0.) EXPECT_NEAR(-P.T * first(name).real(), 0.8 + 4 * 0.2, 1e-14);
      else EXPECT_NEAR(-d * first(name).real(), 5 * (0.8 - 0.2), 1e-14);
    }
  }
}

TEST_F(Lehmann, ComplexReducedDensity) {
  P.Nmax = 2;
  Step step(P, RUNTYPE::DMNRG);
  const auto sym = setup_Sym<C>(P);
  Stats<C> stats(P, {}, 0.);
  const Invar i(0, 1), j(1, 2);
  NRG::Eigen<C> a({0., 0.}, 1.), b(std::vector<double>{1.}, 1.);
  for (auto phase : {C(1.), 1i, std::polar(1., 0.73)}) {
    // rho = |v><v|, X = |b><v|, so either contraction gives unit weight.
    Matrix_traits<C> x(1, 2);
    x << 1., std::conj(phase);
    x /= std::sqrt(2.);
    DensMatElements<C> rho;
    rho[i] = x.adjoint() * x;
    rho[j] = zero_matrix<C>(1);
    Algo_DMNRG<C> real("X-X", "corr", gf_type::fermionic, P);
    Algo_DMNRGmats<C> mats("X-X", "corr", gf_type::fermionic, P);
    for (Algo<C> *algo : std::array<Algo<C> *, 2>{&real, &mats}) {
      algo->begin(step);
      algo->calc(step, a, b, x, x, 1., i, j, rho, stats);
      algo->calc(step, b, a, x.adjoint(), x.adjoint(), 1., j, i, rho, stats);
      algo->end(step);
      algo->save();
    }
    const auto [pos, neg] = weights("DMNRG");
    EXPECT_NEAR(pos, 1., 1e-14);
    EXPECT_NEAR(neg, 1., 1e-14);
    const C z = 1i * M_PI * P.T.value();
    EXPECT_LT(std::abs(first("DMNRGmats") - (1. / (z - 1.) + 1. / (z + 1.))), 1e-14);
  }
}

TEST_F(Lehmann, ThermalNormalizationAfterClustering) {
  P.T = 1e-10;
  const Invar I;
  Step step(P);
  Stats<double> stats(P, {}, 0.);
  DiagInfo<double> diag;
  diag[I] = NRG::Eigen<double>({0., 5e-9}, 1.);
  Clusters<double> clusters(diag, 1e-8, P);
  stats.Zft = grand_canonical_Z(1. / P.T, diag, [](const Invar &) { return 1; });
  const auto x = id_matrix<double>(2);
  Algo_FTmats<double> ft("X-X", "corr", gf_type::bosonic, P);
  Algo_CFSgt<double> cfs("X-X", "corr", gf_type::bosonic, P);
  for (Algo<double> *a : std::array<Algo<double> *, 2>{&ft, &cfs}) {
    a->begin(step);
    a->calc(step, diag.at(I), diag.at(I), x, x, 1., I, I, {}, stats);
    a->end(step);
    a->save();
  }
  EXPECT_NEAR(-P.T * first("FTmats").real(), 1., 1e-14);
  EXPECT_NEAR(weights("CFSgt").first, 1., 1e-14);
}

TEST_F(Lehmann, FdmEnergyOrigin) {
  const auto sym = setup_Sym<double>(P);
  const Invar I(0, 2);
  P.T = 1e-99;
  for (const double origin : {0., -1e6}) {
    Stats<double> stats(P, {}, origin);
    stats.GS_energy = origin;
    ThermoStore<double> store(0, 1);
    DiagInfo<double> diag;
    diag[I] = NRG::Eigen<double>({0., 2 * P.T}, 1.);
    diag[I].values.set_T_shift(origin);
    store[0] = ThermoSubs<double>(diag, true);
    store.shift_abs_energies(origin);
    calc_ZnD(store, stats, *sym, P);
    fdm_thermodynamics(store, stats, *sym, P.T, 0.);
    const double q = std::exp(-2.);
    EXPECT_NEAR(stats.S_fdm, std::log(2 * (1 + q)) + 2 * q / (1 + q), 1e-14);
    EXPECT_NEAR(stats.C_fdm, 4 * q / std::pow(1 + q, 2), 1e-14);
    EXPECT_THROW(fdm_thermodynamics(store, stats, *sym, P.T, 1.), std::invalid_argument);
  }
}

TEST_F(Lehmann, ProjectedGroundStateAboveUnrestrictedMinimum) {
  P.T = 1e-5;
  P.project = "evenQ";
  const auto sym = setup_Sym<double>(P);
  const Invar even(0, 1), odd(1, 2);
  DiagInfo<double> diag;
  diag[odd] = NRG::Eigen<double>(std::vector<double>{0.}, 1.);
  diag[even] = NRG::Eigen<double>({0.012, 0.012 + 2 * P.T}, 1.);
  ThermoStore<double> store(0, 1);
  store[0] = ThermoSubs<double>(diag, true);
  store.set_shell_offsets({0.});
  Stats<double> stats(P, {}, 0.);
  calc_ZnD(store, stats, *sym, P);
  fdm_thermodynamics(store, stats, *sym, P.T, 0.);
  const double q = std::exp(-2.);
  EXPECT_NEAR(stats.S_fdm, std::log1p(q) + 2 * q / (1 + q), 1e-12);
  EXPECT_NEAR(stats.F_fdm, 0.012 - P.T * std::log1p(q), 1e-15);
  EXPECT_NEAR(stats.C_fdm, 4 * q / std::pow(1 + q, 2), 1e-12);
  const auto w = init_rho_FDM_diagonal(0, store, stats, sym->multfnc(), P.T, true);
  EXPECT_NEAR(w.at(even)[0], 1. / (1 + q), 1e-13);
  EXPECT_EQ(w.at(odd)[0], 0.);
}

TEST_F(Lehmann, FdmLogarithmicEnvironmentWeight) {
  P.Nmax = 257;
  P.T = 1.;
  const auto sym = setup_Sym<double>(P);
  P.combs = 16;
  const Invar I(0, 1);
  Stats<double> stats(P, {}, 0.);
  ThermoStore<double> store(0, P.Nmax);
  DiagInfo<double> diag;
  diag[I] = NRG::Eigen<double>(std::vector<double>{0.}, 1.);
  store[0] = ThermoSubs<double>(diag, true);
  store[256] = ThermoSubs<double>(diag, true);
  std::vector<double> offsets(P.Nmax);
  // 16^256 overflows double, even when the normalized weights are 1/2.
  offsets[0] = 256 * std::log(16.);
  store.set_shell_offsets(offsets);
  calc_ZnD(store, stats, *sym, P);
  EXPECT_NEAR(stats.wn[0], 0.5, 1e-13);
  EXPECT_NEAR(stats.wn[256], 0.5, 1e-13);
  fdm_thermodynamics(store, stats, *sym, P.T, 0.);
  EXPECT_NEAR(stats.C_fdm, std::pow(offsets[0] / 2, 2), 1e-8);
  offsets[0] = 0.;
  store.set_shell_offsets(offsets);
  calc_ZnD(store, stats, *sym, P);
  fdm_thermodynamics(store, stats, *sym, P.T, 0.);
  EXPECT_NEAR(stats.S_fdm, 256 * std::log(16.), 1e-12);
  EXPECT_NEAR(stats.wn[0], 1., 1e-14);
  // A negative offset can overflow even the no-environment diagnostic.
  // The excitation of the second level is far below one ulp of the offset.
  offsets[0] = -1e20;
  diag[I] = NRG::Eigen<double>({0., 2.}, 1.);
  store[0] = ThermoSubs<double>(diag, true);
  store.set_shell_offsets(offsets);
  calc_ZnD(store, stats, *sym, P);
  fdm_thermodynamics(store, stats, *sym, P.T, 0.);
  const double q = std::exp(-2.);
  EXPECT_NEAR(stats.S_fdm, 256 * std::log(16.) + std::log1p(q) + 2 * q / (1 + q), 1e-12);
  EXPECT_NEAR(stats.C_fdm, 4 * q / std::pow(1 + q, 2), 1e-14);
  EXPECT_EQ(stats.wn[256], 0.);
}

TEST_F(Lehmann, ShellOffsetsBelowThePrecisionOfTheGroundEnergy) {
  P.Nmax = 3;
  Stats<double> stats(P, {}, -1e6);
  stats.abs_Egs[0] = -1.;
  stats.abs_Egs[1] = -2e-30;
  stats.abs_Egs[2] = -3e-31;
  stats.finish_energy_offsets();
  EXPECT_DOUBLE_EQ(stats.shell_offsets[0], 2.3e-30);
  EXPECT_DOUBLE_EQ(stats.shell_offsets[1], 3e-31);
  EXPECT_DOUBLE_EQ(stats.shell_offsets[2], 0.);
}

TEST_F(Lehmann, PatchingBeforeTheMatsubaraTransform) {
  P.Nmax = 2;
  P.calc0 = false;
  P.Lambda = 4;
  P.NN1 = true;
  P.NN2avg = true; // has no effect for adjacent shells
  P.goodE = 1.;
  P.absolute = true;
  const Invar I;
  Stats<double> stats(P, {}, 0.);
  const double lo = P.SCALE(1);
  // The peak of shell 1 is lo. At 1.25 lo the shell weights are 1/4 and 3/4.
  const double d = 1.25 * lo;
  NRG::Eigen<double> eig({0., d}, 1.);
  stats.Zft = 1. + std::exp(-d / P.T);
  DensMatElements<double> rho;
  rho[I] = eig.diagonal_exp(1. / P.T) / stats.Zft;
  for (const bool truncated : {true, false}) {
    Step step(P);
    if (truncated) step.mark_truncated();
    Algo_FTmats<double> ft("X-X", "corr", gf_type::fermionic, P);
    Algo_DMNRGmats<double> dm("X-X", "corr", gf_type::fermionic, P);
    for (Algo<double> *a : std::array<Algo<double> *, 2>{&ft, &dm}) {
      for (int n : {0, 1}) {
        step.set(n);
        auto x = zero_matrix<double>(2);
        x(1, 0) = n + 1;
        a->begin(step);
        a->calc(step, eig, eig, x, x, 1., I, I, rho, stats);
        a->end(step);
      }
      a->save();
    }
    const auto expected = (truncated ? 3.25 : 4.) / (1i * M_PI * P.T.value() - d);
    for (const auto name : {"FTmats", "DMNRGmats"}) EXPECT_LT(std::abs(first(name) - expected), 1e-14);
  }
}

TEST_F(Lehmann, NonHermitianEnvironmentTrace) {
  const Invar I;
  const auto mult = [](const Invar &) { return 1; };
  MatrixElements<C> a, b;
  auto &A = a[{I,I}], &B = b[{I,I}];
  A = (1. + 2i) * id_matrix<C>(2);
  B = (3. - 1i) * id_matrix<C>(2);
  FDMEnvironment<C> env(a, b, true, true);
  env.after_recalc(mult, DensMatDiagonal{{I, {0., 0.4}}});
  const C original = std::conj(A(1,1)) * B(1,1);
  A.conservativeResize(1, 1);
  B.conservativeResize(1, 1);
  env.before_recalc(mult);
  // The kept and discarded states have identical matrix elements before extension.
  A = (1. + 2i) * id_matrix<C>(2);
  B = (3. - 1i) * id_matrix<C>(2);
  A(0, 0) += 2i;
  A(0, 1) = 0.5 - 1i;
  B(1, 1) -= 3.;
  B(0, 1) = 2i;
  env.after_recalc(mult, DensMatDiagonal{});
  EXPECT_LT(std::abs(env.elastic - 0.4 * ((A.adjoint() * B).trace() / 2. - original)), 1e-14);
}

TEST_F(Lehmann, AdaptiveEnvironmentWeight) {
  P.adaptive_broadening = true;
  P.reim = true;
  Step step(P, RUNTYPE::DMNRG);
  ShellEnergySlopes slopes;
  step.set_energy_slopes(&slopes);
  const C weight = 1.5 - 2i;
  Algo_FDMgt<C> gt("X-X", "corr", gf_type::bosonic, P);
  Algo_FDMls<C> ls("X-X", "corr", gf_type::bosonic, P);
  for (Algo<C> *a : std::array<Algo<C> *, 2>{&gt, &ls}) {
    a->environment_weight = &weight;
    a->begin(step);
    a->end(step);
    a->save();
    const auto spectrum = SpectrumFile::read(a == &gt ? "corr_FDMgt_dens_X-X.h5" : "corr_FDMls_dens_X-X.h5", true);
    const auto expected = a == &gt ? weight : -weight;
    ASSERT_TRUE(spectrum.adaptive);
    EXPECT_TRUE(spectrum.sensitivities.bins.empty());
    const auto &elastic = spectrum.sensitivities.elastic;
    EXPECT_EQ(C(elastic[0], elastic[1]), expected);
    ASSERT_GE(spectrum.bins.size(), 3);
    EXPECT_EQ(C(spectrum.bins[1], spectrum.bins[2]), expected);
  }
}

} // namespace
