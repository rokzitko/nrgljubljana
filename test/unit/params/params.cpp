#include <string>
#include <sstream>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <functional>
#include <list>
#include <limits>
#include <memory>
#include <ostream>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "test_common.hpp"
#include <h5.hpp>
#include <params.hpp>

using namespace std::string_literals;
using namespace NRG;

TEST(params, parser) {
  {
    std::list<parambase *> all;
    param<double> p{"p", "Testing parameter", "1.0", all};
    EXPECT_EQ(p.getkeyword(), "p"s);
    EXPECT_EQ(p.getdesc(), "Testing parameter"s);
    std::ostringstream ss;
    p.dump(ss);
    EXPECT_EQ(ss.str(), "p=1\n"s);
    EXPECT_EQ(p, 1.0);
    EXPECT_EQ(p.value(), 1.0);

    p.set_str("2.0");
    std::ostringstream ss2;
    p.dump(ss2);
    EXPECT_EQ(ss2.str(), "p=2 *\n"s);
    EXPECT_EQ(p, 2.0);
    EXPECT_EQ(p.value(), 2.0);

    p = 3.0;
    EXPECT_EQ(p, 3.0);
    EXPECT_EQ(p.value(), 3.0);

    EXPECT_EQ(p == 3.0, true);
    EXPECT_EQ(p == 4.0, false);

    EXPECT_THROW(param<double>("p", "another one", "1.0", all), std::runtime_error);
  }
}

TEST(params, DiagParams) { // NOLINT
  Params P;
  auto DP = DiagParams(P, 0.5);
}

TEST(params, Defaults) {
  // check important default values
  Params P;
  EXPECT_EQ(P.symtype, ""s);
  EXPECT_EQ(P.Lambda, 2.0);
  EXPECT_EQ(P.z, 1.0);
  EXPECT_EQ(P.bandrescale, 1.0);
  EXPECT_EQ(P.diag, "default"s);
  EXPECT_EQ(P.keep, 10000ul);
  EXPECT_EQ(P.keepenergy, 10.0);
  EXPECT_EQ(P.keepmin, 0ul);
  EXPECT_EQ(P.fixeps, 1e-15);
  EXPECT_EQ(P.dm, false);
  EXPECT_EQ(P.resume, false);
  EXPECT_EQ(P.fdm_cutoff, 1e-16);
  EXPECT_EQ(P.strategy, "kept");
  EXPECT_EQ(P.clip_tol_imag, 1e-10);
  EXPECT_EQ(P.bins, 1000ul);
  EXPECT_EQ(P.discard_trim, 1e-16);
  EXPECT_EQ(P.discard_immediately, 1e-16);
  EXPECT_EQ(P.prec_td, 10);
  EXPECT_EQ(P.prec_custom, 10);
  EXPECT_EQ(P.prec_xy, 10);
  EXPECT_EQ(P.done, true);
  EXPECT_EQ(P.calc0, true);
  EXPECT_EQ(P.lastall, false);
  EXPECT_EQ(P.lastalloverride, false);

  EXPECT_EQ(P.Ninit.value(), 0);
  EXPECT_EQ(P.Nmax, 0ul);
}

TEST(params, set_channels_and_combs) {
  Params P;
  EXPECT_EQ(P.symtype, ""s);
  P.set_channels_and_combs(1);
  EXPECT_EQ(P.channels, 1);
  EXPECT_EQ(P.coeffactor, 1);
  EXPECT_EQ(P.coefchannels, 1);
  EXPECT_EQ(P.perchannel, 1);
  EXPECT_EQ(P.spin, 2);
  EXPECT_EQ(P.combs, 4);
}

template< class InputIt, class UnaryPredicate>
bool one_of(InputIt first, InputIt last, UnaryPredicate p)
{
  return std::count(first, last, p) == 1;
}

template< class InputIt>
bool one_of(InputIt first, InputIt last)
{
  return std::count(first, last, true) == 1;
}

void check_recalc(const Params &P, const RUNTYPE runtype)
{
  std::vector v = { P.do_recalc_kept(runtype), P.do_recalc_all(runtype) };
  EXPECT_EQ(one_of(v.begin(), v.end()), true);
}

void check_recalc(const Params &P)
{
  check_recalc(P, RUNTYPE::NRG);
  check_recalc(P, RUNTYPE::DMNRG);
}

TEST(params, flags_none) {
  Params P;
  P.Nmax = 1;
  EXPECT_EQ(P.cfs_flags(), false);
  EXPECT_EQ(P.fdm_flags(), false);
  EXPECT_EQ(P.dmnrg_flags(), false);
  EXPECT_EQ(P.cfs_or_fdm_flags(), false);
  EXPECT_EQ(P.dm_flags(), false);
  EXPECT_EQ(P.keep_all_states_in_last_step(), false);
  EXPECT_EQ(P.need_rho(), false);
  EXPECT_EQ(P.need_rhoFDM(), false);
  EXPECT_EQ(P.do_recalc_kept(RUNTYPE::NRG), true);
  EXPECT_EQ(P.do_recalc_kept(RUNTYPE::DMNRG), true);
  check_recalc(P);
}

TEST(params, flags_cfs) {
  Params P;
  P.Nmax = 1;
  P.cfs = true;
  EXPECT_EQ(P.cfs_flags(), true);
  EXPECT_EQ(P.fdm_flags(), false);
  EXPECT_EQ(P.dmnrg_flags(), false);
  EXPECT_EQ(P.cfs_or_fdm_flags(), true);
  EXPECT_EQ(P.dm_flags(), true);
  EXPECT_EQ(P.keep_all_states_in_last_step(), true);
  EXPECT_EQ(P.need_rho(), true);
  EXPECT_EQ(P.need_rhoFDM(), false);
  EXPECT_EQ(P.do_recalc_kept(RUNTYPE::NRG), true);
  EXPECT_EQ(P.do_recalc_all(RUNTYPE::DMNRG), true);
  check_recalc(P);
}

TEST(params, flags_fdm) {
  Params P;
  P.Nmax = 1;
  P.fdm = true;
  EXPECT_EQ(P.cfs_flags(), false);
  EXPECT_EQ(P.fdm_flags(), true);
  EXPECT_EQ(P.dmnrg_flags(), false);
  EXPECT_EQ(P.cfs_or_fdm_flags(), true);
  EXPECT_EQ(P.dm_flags(), true);
  EXPECT_EQ(P.keep_all_states_in_last_step(), true);
  EXPECT_EQ(P.need_rho(), false);
  EXPECT_EQ(P.need_rhoFDM(), true);
  EXPECT_EQ(P.do_recalc_kept(RUNTYPE::NRG), true);
  EXPECT_EQ(P.do_recalc_all(RUNTYPE::DMNRG), true);
  check_recalc(P);
}

TEST(params, fdm_sqrt) {
  Params P;
  EXPECT_FALSE(P.fdm_sqrt);
  P.fdm_sqrt = true;
  EXPECT_THROW(P.validate(), std::invalid_argument);
  P.T = 1e-3;
  P.fdm = true;
  P.validate();
  EXPECT_EQ(P.discard_trim, 0.);
  EXPECT_EQ(P.discard_immediately, 0.);
  P.discard_trim.set_str("1e-16");
  P.discard_immediately.set_str("2e-15");
  P.validate();
  EXPECT_EQ(P.discard_trim, 1.e-16);
  EXPECT_EQ(P.discard_immediately, 2.e-15);
}

TEST(params, keep_alone_disables_the_energy_cutoff) {
  Params defaults;
  defaults.validate();
  EXPECT_EQ(defaults.keep, 10000ul);
  EXPECT_EQ(defaults.keepenergy, 10.0);
  Params number;
  number.keep.set_str("100");
  number.validate();
  EXPECT_EQ(number.keep, 100ul);
  EXPECT_EQ(number.keepenergy, -1.0);
  EXPECT_FALSE(number.keepenergy.supplied());
  Params energy;
  energy.keepenergy.set_str("8");
  energy.validate();
  EXPECT_EQ(energy.keep, 10000ul);
  EXPECT_EQ(energy.keepenergy, 8.0);
  Params both;
  both.keep.set_str("100");
  both.keepenergy.set_str("8");
  both.validate();
  EXPECT_EQ(both.keep, 100ul);
  EXPECT_EQ(both.keepenergy, 8.0);
}

TEST(params, methods_at_finite_temperature_require_T) {
  for (const auto method : {&Params::finite, &Params::finitemats, &Params::dmnrg, &Params::dmnrgmats, &Params::cfs, &Params::cfsgt,
                            &Params::cfsls, &Params::fdm, &Params::fdmgt, &Params::fdmls, &Params::fdmmats, &Params::fdmexpv}) {
    Params P;
    EXPECT_NO_THROW(P.validate()); // td and custom do not depend on T
    P.*method = true;
    EXPECT_THROW(P.validate(), std::invalid_argument);
    P.T.set_str("1e-5");
    EXPECT_NO_THROW(P.validate());
    EXPECT_EQ(P.T, 1e-5);
  }
  for (const auto value : {"0", "-1", "nan", "inf"}) { // refused also if T is not used
    Params P;
    P.T.set_str(value);
    EXPECT_THROW(P.validate(), std::invalid_argument);
  }
  Params initial;
  initial.tdnrg = "initial";
  EXPECT_THROW(initial.validate(), std::invalid_argument);
  initial.T = 1e-3;
  EXPECT_NO_THROW(initial.validate());
  Params local;
  local.tdnrg = "local";
  local.tdnrg_apply.set_str("A");
  local.tdnrg_state.set_str("ground");
  EXPECT_NO_THROW(local.validate());
  local.tdnrg_state.set_str("thermal");
  EXPECT_THROW(local.validate(), std::invalid_argument);
  local.T = 1e-3;
  EXPECT_NO_THROW(local.validate());
}

TEST(params, spectra_require_algorithm) {
  for (const auto spectra : {&Params::specs, &Params::specd, &Params::spect, &Params::specq, &Params::specot}) {
    Params P;
    P.validate();
    P.*spectra = "A-B";
    EXPECT_THROW(P.validate(), std::invalid_argument);
    P.T = 1e-3;
    P.fdmexpv = true; // calculates no spectra
    EXPECT_THROW(P.validate(), std::invalid_argument);
  }
  for (const auto algorithm : {&Params::finite, &Params::finitemats, &Params::dmnrg, &Params::dmnrgmats, &Params::cfs, &Params::cfsgt,
                               &Params::cfsls, &Params::fdm, &Params::fdmgt, &Params::fdmls, &Params::fdmmats}) {
    Params P;
    P.T = 1e-3;
    P.specd = "A-B";
    P.*algorithm = true;
    EXPECT_NO_THROW(P.validate());
  }
  Params P; // transport and susceptibility curves have their own algorithms
  P.specgt = P.speci1t = P.speci2t = P.specchit = "A-B";
  EXPECT_NO_THROW(P.validate());
}

TEST(params, broadening_is_checked_before_the_calculation) {
  const auto invalid = std::numeric_limits<double>::quiet_NaN();
  const auto request_spectra = [](Params &P) {
    P.Nmax = 10;
    P.T = 1e-3;
    P.specd = "A-A";
    P.fdm = true;
  };
  const std::list<std::pair<param<double> Params::*, std::vector<double>>> cases{
     {&Params::alpha, {0.0, -1.0, invalid}},
     {&Params::omega0, {0.0, invalid}}, // a negative value selects omega0_ratio*T
     {&Params::omega0_ratio, {0.0, -1.0, invalid}},
     {&Params::broaden_ratio, {1.0, 0.5, invalid}},
     {&Params::broaden_max, {0.0, -1.0, invalid}}};
  for (const auto &[parameter, values] : cases)
    for (const double value : values) {
      Params P;
      request_spectra(P);
      EXPECT_NO_THROW(P.validate());
      P.*parameter = value;
      EXPECT_THROW(P.validate(), std::invalid_argument);
      P.broaden = false;
      EXPECT_NO_THROW(P.validate());
      P.broaden = true;
      P.fdm = false;
      P.fdmmats = true; // no real-frequency spectra
      EXPECT_NO_THROW(P.validate());
      P.specd = "";
      P.fdm = true;
      EXPECT_NO_THROW(P.validate());
    }
  Params P;
  request_spectra(P);
  P.omega0 = 1e-3;
  P.omega0_ratio = 0.0; // has no effect if omega0 is given
  EXPECT_NO_THROW(P.validate());

  // The default upper limit follows from the half-bandwidth.
  Params wide;
  request_spectra(wide);
  wide.bandrescale = 50.0;
  wide.validate();
  wide.validate(); // idempotent
  EXPECT_DOUBLE_EQ(wide.broaden_max, 500.0);
  EXPECT_FALSE(wide.broaden_max.supplied());
  wide.broaden_max.set_str("20");
  wide.validate();
  EXPECT_EQ(wide.broaden_max, 20.0);

  // The default lower limit of the mesh follows from the last scale of the chain.
  EXPECT_NO_THROW(P.validate_after_data_file());
  P.broaden_min = 0.1;
  P.broaden_max = 0.1;
  EXPECT_THROW(P.validate_after_data_file(), std::invalid_argument);
  P.broaden = false;
  EXPECT_NO_THROW(P.validate_after_data_file());
}

TEST(params, broaden_min_covers_thermal_region) {
  Params P;
  P.Lambda = 2.0;
  P.Nmax = 10;
  const auto lowest = 3.0 * P.last_step_scale();
  P.T = 100.0 * lowest;
  EXPECT_DOUBLE_EQ(P.get_broaden_min(), lowest); // the chain extends far below T
  P.T = lowest / 3.0;
  EXPECT_DOUBLE_EQ(P.get_broaden_min(), P.T / 10.0);
  P.broaden_min_ratio.set_str("3");
  EXPECT_DOUBLE_EQ(P.get_broaden_min(), lowest);
  P.broaden_min = 0.25 * lowest;
  EXPECT_DOUBLE_EQ(P.get_broaden_min(), 0.25 * lowest);
}

TEST(params, accumulation_requires_linear_bins) {
  Params P;
  P.accumulation = 0.001;
  EXPECT_THROW(P.validate(), std::invalid_argument);
  P.linstep = -1e-5;
  EXPECT_THROW(P.validate(), std::invalid_argument);
  P.linstep = 1e-5;
  EXPECT_NO_THROW(P.validate());
  P.accumulation = 0.0; // linstep alone has no effect
  EXPECT_NO_THROW(P.validate());
}

TEST(params, warns_if_the_chain_does_not_end_at_the_temperature) {
  const auto output = [](const size_t Nmax, param<bool> Params::*algorithm, const bool spectra = true) {
    Params P;
    P.T = 1e-3;
    P.Nmax = Nmax;
    P.*algorithm = true;
    if (spectra) P.specd = "A-B";
    testing::internal::CaptureStdout();
    P.validate_after_data_file();
    return testing::internal::GetCapturedStdout();
  };
  // The scale of the last shell is 2.0 T for Nmax=18, 23 T for Nmax=11, and 0.12 T for Nmax=26.
  for (const auto algorithm : {&Params::finite, &Params::dmnrg, &Params::cfs, &Params::fdm}) {
    EXPECT_EQ(output(18, algorithm), "");
    EXPECT_NE(output(11, algorithm).find("too short"), std::string::npos);
    EXPECT_EQ(output(11, algorithm, false), "");
    EXPECT_EQ(output(26, algorithm).find("too long") != std::string::npos, algorithm != &Params::fdm);
  }
  EXPECT_NE(output(11, &Params::fdmexpv, false).find("too short"), std::string::npos);
}

TEST(params, rkpw_is_the_default_tridiagonalization) {
  const Params P;
  EXPECT_EQ(P.tri.value(), "rkpw");
  EXPECT_EQ(P.tridiag_method.value(), "rkpw");
}

TEST(params, fdmexpvn_defaults_to_the_first_shell) {
  Params P;
  P.T = 1e-3;
  P.fdmexpv = true;
  P.Nmax = 10;
  P.validate_after_data_file();
  EXPECT_EQ(P.fdmexpvn, 0ul);
  P.Ninit = 2;
  P.validate(); // before the parameters are reported
  EXPECT_EQ(P.fdmexpvn, 2ul);
  P.validate_after_data_file();
  EXPECT_EQ(P.fdmexpvn, 2ul);
  P.fdmexpvn.set_str("5");
  P.validate();
  P.validate_after_data_file();
  EXPECT_EQ(P.fdmexpvn, 5ul);
}

TEST(params, absolute_requires_unscaled_seed) {
  Params P;
  P.symtype = "QS";
  P.absolute = true;
  EXPECT_THROW(P.validate(), std::invalid_argument);
  P.data_has_rescaled_energies = false;
  EXPECT_NO_THROW(P.validate());
  P.data_has_rescaled_energies = true;
  P.symtype = "SP2KSU2"; // instantiate writes unscaled energies
  EXPECT_NO_THROW(P.validate());
}

TEST(params, flags_fdmexpv) {
  Params P;
  P.Nmax = 1;
  P.fdmexpv = true;
  EXPECT_EQ(P.cfs_flags(), false);
  EXPECT_EQ(P.fdm_flags(), true);
  EXPECT_EQ(P.dmnrg_flags(), false);
  EXPECT_EQ(P.cfs_or_fdm_flags(), true);
  EXPECT_EQ(P.dm_flags(), true);
  EXPECT_EQ(P.keep_all_states_in_last_step(), true);
  EXPECT_EQ(P.need_rho(), false);
  EXPECT_EQ(P.need_rhoFDM(), true);
  EXPECT_EQ(P.do_recalc_kept(RUNTYPE::NRG), true);
  EXPECT_EQ(P.do_recalc_all(RUNTYPE::DMNRG), true);
  check_recalc(P);
}

TEST(params, flags_dmnrg) {
  Params P;
  P.Nmax = 1;
  P.dmnrg = true;
  EXPECT_EQ(P.cfs_flags(), false);
  EXPECT_EQ(P.fdm_flags(), false);
  EXPECT_EQ(P.dmnrg_flags(), true);
  EXPECT_EQ(P.cfs_or_fdm_flags(), false);
  EXPECT_EQ(P.dm_flags(), true);
  EXPECT_EQ(P.keep_all_states_in_last_step(), false);
  EXPECT_EQ(P.need_rho(), true);
  EXPECT_EQ(P.need_rhoFDM(), false);
  EXPECT_EQ(P.do_recalc_kept(RUNTYPE::NRG), true);
  EXPECT_EQ(P.do_recalc_kept(RUNTYPE::DMNRG), true);
  check_recalc(P);
}

TEST(params, local_quench) {
  Params P;
  P.tdnrg_apply.set_str("P1");
  EXPECT_THROW(P.validate(), std::invalid_argument);
  P.tdnrg = "local";
  P.validate();
  EXPECT_TRUE(P.dm);
  EXPECT_TRUE(P.keep_all_states_in_last_step());
  EXPECT_TRUE(P.do_recalc_all(RUNTYPE::DMNRG));
  EXPECT_FALSE(P.need_rhoFDM());
  P.tdnrg_state = "thermal";
  P.T = 1e-3;
  P.validate();
  EXPECT_TRUE(P.need_rhoFDM());
  P.tdnrg_initial = "ckpt";
  EXPECT_THROW(P.validate(), std::invalid_argument);
  P.tdnrg_initial = "";
  P.tdnrg_work = true;
  EXPECT_THROW(P.validate(), std::invalid_argument);
  P.tdnrg_work = false;
  P.tdnrg_state = "unknown";
  EXPECT_THROW(P.validate(), std::invalid_argument);
  P.tdnrg_state = "ground";
  P.tdnrg_apply = "";
  EXPECT_THROW(P.validate(), std::invalid_argument);
}

TEST(params, scale) {
  Params P;
  EXPECT_EQ(P.Lambda, 2.0);
  EXPECT_EQ(P.discretization, "Z"s);
  const double s1 = (1.0-1.0/2.0)/std::log(2.0);
  EXPECT_LT(std::abs(P.SCALE(1) - s1), 1e-10);
  const double s2 = s1/std::sqrt(2.0);
  EXPECT_LT(std::abs(P.SCALE(2) - s2), 1e-10);

  EXPECT_LT(std::abs(P.nrg_step_scale_factor() - std::sqrt(2.0)), 1e-10);

  P.Nmax = 1;
  EXPECT_LT(std::abs(P.last_step_scale() - s1), 1e-10);

  P.absolute = true;
  EXPECT_EQ(P.nrg_step_scale_factor(), 1.0);
}

TEST(params, invalid_discretization) {
  Params P;
  P.discretization = "bad"s;
  EXPECT_THROW(P.validate(), std::invalid_argument);
}

TEST(params, E) {
  Params P;
  P.Nmax = 1;
  P.channels = 2;
  EXPECT_EQ(P.getEfactor(), 2.);
  P.NN1 = true;
  EXPECT_EQ(P.getEfactor(), std::sqrt(2.0));
  EXPECT_EQ(P.getE0(), 2.0);
  EXPECT_EQ(P.getEmin(), 2.0);
  EXPECT_EQ(P.getEx(), 2.0*std::sqrt(2.0));
  EXPECT_LT(std::abs(P.getEmax()-4.0), 1e-10);
  P.substeps = true;
  EXPECT_DOUBLE_EQ(P.getEfactor(), std::pow(2., .25));
}

TEST(params, validate_rejects_invalid_nmax) {
  Params P;

  EXPECT_THROW(P.validate_after_data_file(), std::invalid_argument);

  P.Ninit = 1;
  P.Nmax = 1;
  EXPECT_THROW(P.validate_after_data_file(), std::invalid_argument);

  P.Ninit = 0;
  P.Nmax = 2;
  EXPECT_NO_THROW(P.validate_after_data_file());
}

TEST(params, validate_requires_finite_positive_temperature) {
  Params P;
  P.fdm = true;
  for (const double invalid : {0.0, -1.0, std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN()}) {
    P.T = invalid;
    EXPECT_THROW(P.validate(), std::invalid_argument);
  }

  P.T = 1e-3;
  EXPECT_NO_THROW(P.validate());
  for (const double invalid : {0.0, -1.0, std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN()}) {
    P.betabar = invalid;
    EXPECT_THROW(P.validate(), std::invalid_argument);
  }
}

TEST(params, validate_checks_only_requested_response_temperatures) {
  const auto invalid = std::numeric_limits<double>::quiet_NaN();
  for (auto request : {&Params::specgt, &Params::speci1t, &Params::speci2t}) {
    Params P;
    P.*request = "A-A";
    for (const double value : {0.0, -1.0, std::numeric_limits<double>::infinity(), invalid}) {
      P.gtp = value;
      EXPECT_THROW(P.validate(), std::invalid_argument);
    }
  }
  Params P;
  P.gtp = invalid;
  P.chitp = 0.0;
  EXPECT_NO_THROW(P.validate());
  P.specchit = "S-S";
  for (const double value : {0.0, -1.0, std::numeric_limits<double>::infinity(), invalid}) {
    P.chitp = value;
    EXPECT_THROW(P.validate(), std::invalid_argument);
  }
  P.betabar = 2.0;
  P.chitp_ratio = 1.0;
  EXPECT_NO_THROW(P.validate());
  EXPECT_DOUBLE_EQ(P.chitp, 0.5);
}

TEST(params, validate_rejects_invalid_thresholds) {
  Params P;

  P.fdm_cutoff = -1.0;
  EXPECT_THROW(P.validate(), std::invalid_argument);

  P.fdm_cutoff = 0.0;
  P.clip_tol_imag = -1.0;
  EXPECT_THROW(P.validate(), std::invalid_argument);

  P.clip_tol_imag = 0.0;
  P.fdm_cutoff = std::numeric_limits<double>::infinity();
  EXPECT_THROW(P.validate(), std::invalid_argument);

  P.fdm_cutoff = 0.0;
  P.clip_tol_imag = std::numeric_limits<double>::infinity();
  EXPECT_THROW(P.validate(), std::invalid_argument);

  P.clip_tol_imag = 0.0;
  EXPECT_NO_THROW(P.validate());
}

TEST(params, validate_rejects_partial_diagonalisation_for_floquet) {
  for (const auto &diag : {"dsyevr"s, "zheevr"s}) {
    SCOPED_TRACE(diag);
    Params P;
    P.diag = diag;
    P.diagratio = 0.5;
    P.floquet = true;
    P.extra_params["Omega"] = "1";
    EXPECT_THROW(P.validate(), std::invalid_argument);

    P.diagratio = 1.0;
    EXPECT_NO_THROW(P.validate());

    P.diagratio = 0.5;
    P.floquet = false;
    EXPECT_NO_THROW(P.validate());
  }
}

TEST(params, validate_floquet_omega) {
  Params P;
  P.floquet = true;

  for (const auto &value : {"1", "0.25", "+1e-3", "2E+2", "1e-300"}) {
    SCOPED_TRACE(value);
    P.extra_params["Omega"] = value;
    EXPECT_NO_THROW(P.validate());
    EXPECT_GT(P.floquet_omega(), 0.0);
    EXPECT_TRUE(std::isfinite(P.floquet_omega()));
  }

  P.extra_params["Omega"] = "1e-32";
  P.validate();
  EXPECT_EQ(P.floquet_omega(), 1e-32);

  for (const auto &value : {"", "0", "-0", "-1", "1junk", "1 2", "nan", "inf", "1e9999", "1e-9999",
                            "1.7976931348623159e308", "2e-324", "2.4703282292062327e-324"}) {
    SCOPED_TRACE(value);
    P.extra_params["Omega"] = value;
    EXPECT_THROW(P.validate(), std::invalid_argument);
  }

  P.extra_params.clear();
  EXPECT_THROW(P.validate(), std::invalid_argument);
}

TEST(params, ignores_floquet_omega_when_disabled) {
  Params P;
  P.extra_params["Omega"] = "not-a-number";
  EXPECT_NO_THROW(P.validate());
  EXPECT_THROW(static_cast<void>(P.floquet_omega()), std::logic_error);
}

TEST(params, floquet_keeps_existing_algorithm_paths_enabled) {
  Params P;
  P.floquet = true;
  P.extra_params["Omega"] = "0.5";
  P.T = 1e-3;
  P.dm = true;
  P.finite = true;
  P.finitemats = true;
  P.dmnrg = true;
  P.dmnrgmats = true;
  P.cfs = true;
  P.cfsgt = true;
  P.cfsls = true;
  P.specs = "m-m";
  P.specd = "d-d";
  P.spect = "s-s";
  P.specq = "q-q";
  P.specot = "o-o";

  EXPECT_NO_THROW(P.validate());
}

// The full density matrix weights eigenstates by exp(-E/T). In a Floquet calculation E contains the energy of the photons.
TEST(params, validate_rejects_fdm_for_floquet) {
  Params P;
  P.T = 1e-3;
  P.extra_params["Omega"] = "0.5";
  for (const auto &flag : {std::ref(P.fdm), std::ref(P.fdmgt), std::ref(P.fdmls), std::ref(P.fdmmats), std::ref(P.fdmexpv)}) {
    SCOPED_TRACE(flag.get().getkeyword());
    P.floquet = true;
    flag.get() = true;
    EXPECT_THROW(P.validate(), std::invalid_argument);
    P.floquet = false;
    EXPECT_NO_THROW(P.validate());
    flag.get() = false;
  }
  P.floquet = true;
  EXPECT_NO_THROW(P.validate());
}

template <typename F> void expect_message(F &&f, const std::string &expected) {
  try {
    f();
    ADD_FAILURE() << "expected: " << expected;
  } catch (const std::exception &e) { EXPECT_NE(std::string(e.what()).find(expected), std::string::npos) << e.what(); }
}

TEST(params, validate_strategy_and_keepall) {
  Params P;
  for (const auto *strategy : {"kept", "all"}) {
    P.strategy = strategy;
    EXPECT_NO_THROW(P.validate());
  }
  P.strategy = "kept # comment";
  expect_message([&P] { P.validate(); }, "Unknown strategy=kept # comment; expected kept or all");
  P.strategy = "kept";

  for (const auto *keepall : {"", "even", "odd", "0,2", "5"}) {
    SCOPED_TRACE(keepall);
    P.keepall = keepall;
    EXPECT_NO_THROW(P.validate());
  }
  for (const auto *keepall : {"none", "0;2", "1,,2", "-1"}) {
    SCOPED_TRACE(keepall);
    P.keepall = keepall;
    expect_message([&P] { P.validate(); }, "Invalid keepall="s + keepall);
  }
}

TEST(params, validate_keep_reports_value) {
  Params P;
  P.keep = 1;
  expect_message([&P] { P.validate(); }, "keep=1 is too small");
}

TEST(params, validate_rejects_substeps_with_ninit) {
  Params P;
  P.channels = 2;
  P.Nmax = 6;
  P.Ninit = 1;
  EXPECT_NO_THROW(P.validate_after_data_file());
  P.substeps = true;
  expect_message([&P] { P.validate_after_data_file(); }, "requires Ninit=0");
  P.Ninit = 0;
  EXPECT_NO_THROW(P.validate_after_data_file());
  // With one channel a substep is a step.
  P.channels = 1;
  P.Ninit = 1;
  EXPECT_NO_THROW(P.validate_after_data_file());
}

TEST(params, floquet_runtime_metadata_is_unregistered) {
  Params P;
  P.floquet = true;
  P.extra_params["Omega"] = "0.5";
  P.validate();
  P.set_floquet_mode_bounds({-2.0, 2.0});
  EXPECT_EQ(P.floquet_mode_bounds(), std::make_pair(-2.0, 2.0));

  std::ostringstream output;
  P.dump(output);
  EXPECT_EQ(output.str().find("Omega"), std::string::npos);
  EXPECT_EQ(output.str().find("mode_bounds"), std::string::npos);
}

TEST(params, h5save_stores_nlen) {
  Params P;
  P.Nmax = 7;
  P.Nlen = 3;

  H5Easy::File file("params.h5", H5Easy::File::Overwrite);
  P.h5save(file);

  EXPECT_EQ(H5Easy::load<std::vector<size_t>>(file, "params/Nmax").front(), 7UL);
  EXPECT_EQ(H5Easy::load<std::vector<size_t>>(file, "params/Nlen").front(), 3UL);

  std::remove("params.h5");
}

TEST(params, parser_accepts_extended_bool_values) {
  const auto filename = "params_bool.param";
  {
    std::ofstream file(filename);
    file << "  [param]\n"
         << "  done = no\n"
         << "calc0 = YES\n"
         << " lastall = 1\n"
         << "fdm = 0\n";
  }

  Params P(filename, "param", std::make_unique<Workdir>(".", true), true, true);
  EXPECT_FALSE(P.done);
  EXPECT_TRUE(P.calc0);
  EXPECT_TRUE(P.lastall);
  EXPECT_FALSE(P.fdm);

  std::remove(filename);
}

TEST(params, parser_names_the_parameter_of_an_invalid_value) {
  const auto filename = "params_invalid.param";
  const std::vector<std::pair<std::string, std::string>> cases{
    {"keep = 1e3", "Invalid parameter keep: Lexical cast [1e3] failed."},
    {"keepmin = -1", "Invalid parameter keepmin: Lexical cast [-1] failed."},
    {"T = 1/100", "Invalid parameter T: Lexical cast [1/100] failed."},
    {"Lambda =", "Invalid parameter Lambda: Lexical cast [] failed."},
    {"fdm = maybe", "Invalid parameter fdm: Invalid boolean value [maybe]; expected yes/no, true/false, or 1/0."}};
  for (const auto &[line, message] : cases) {
    SCOPED_TRACE(line);
    std::ofstream(filename) << "[param]\n" << line << "\n";
    expect_message([filename] { Params P(filename, "param", std::make_unique<Workdir>(".", true), true, true); }, message);
  }
  std::remove(filename);
}

TEST(params, parser_accepts_threshold_values) {
  const auto filename = "params_thresholds.param";
  {
    std::ofstream file(filename);
    file << "[param]\n"
         << "fdm_cutoff = 1e-12\n"
         << "clip_tol_imag = 1e-8\n";
  }

  Params P(filename, "param", std::make_unique<Workdir>(".", true), true, true);
  EXPECT_EQ(P.fdm_cutoff, 1e-12);
  EXPECT_EQ(P.clip_tol_imag, 1e-8);

  std::remove(filename);
}

TEST(params, parser_rejects_invalid_bool_values) {
  const auto filename = "params_invalid_bool.param";
  {
    std::ofstream file(filename);
    file << "[param]\n"
         << "done = maybe\n";
  }

  EXPECT_THROW(Params(filename, "param", std::make_unique<Workdir>(".", true), true, true), std::runtime_error);
  std::remove(filename);
}

TEST(params, deferred_chain_rejects_unrepresented_onsite_corrections) {
  Workdir directory(".", true);
  const auto filename = directory.get() + "/onsite.param";
  auto read = [&](const std::string &settings) {
    {
      std::ofstream file(filename);
      file << "[param]\n" << settings;
    }
    Params P(filename, "param", std::make_unique<Workdir>(".", true), true, true);
  };
  for (const auto &method : {"lanczos"s, "rkpw"s}) {
    const auto cpp = "tri=cpp\ntridiag_method=" + method + "\n";
    EXPECT_NO_THROW(read(cpp));
    for (const auto value : {"0", "-0", "+0.0", ".0", "0.", "0e-999", "00.00E+999"}) {
      SCOPED_TRACE(value);
      EXPECT_NO_THROW(read(cpp + "gap=" + value + "\n"));
      EXPECT_NO_THROW(read(cpp + "symtype=P\npolarized=true\nglobalh=" + value + "\n"));
    }
    for (const auto value : {"0.125", "-0.125", "1e-300", "1e-999", "NaN", "inf", "!0", "!1-1", "0 trailing", ""}) {
      SCOPED_TRACE(value);
      try {
        read(cpp + "gap=" + value + "\n");
        FAIL() << "Deferred correction was accepted";
      } catch (const std::invalid_argument &error) {
        EXPECT_NE(std::string(error.what()).find("all-site onsite corrections: gap"), std::string::npos);
      }
      for (const auto &symmetry : {"SPU1"s, "P"s, "PP"s, "NONE"s})
        EXPECT_THROW(read(cpp + "symtype=" + symmetry + "\npolarized=true\nglobalh=" + value + "\n"), std::invalid_argument);
    }
    for (const auto symmetry : {"QS", "QSZ", "U1", "SPU1LR"})
      EXPECT_NO_THROW(read(cpp + "symtype=" + symmetry + "\npolarized=true\nglobalh=0.125\n"));
    EXPECT_NO_THROW(read(cpp + "symtype=SPU1\npolarized=false\nglobalh=0.125\n"));
    EXPECT_NO_THROW(read(cpp + "symtype=QSZ\npolarized=true\nglobalB=0.5\nbulkh=0.2\n"));
    for (const auto tri : {"old", "rkpw", "none", "manual"})
      EXPECT_NO_THROW(read("tri="s + tri + "\ntridiag_method=" + method + "\ngap=0.125\nsymtype=P\npolarized=true\nglobalh=0.25\n"));
  }
  // These remain initializer-owned settings, not registered runtime parameters.
  Params P;
  std::ostringstream report;
  P.dump(report);
  EXPECT_EQ(report.str().find("\ngap="), std::string::npos);
  EXPECT_EQ(report.str().find("\nglobalh="), std::string::npos);
}

TEST(params, resume_requires_persistent_workdir) {
  Params P;
  P.resume = true;
  P.Nmax = 2;
  EXPECT_THROW(P.init_laststored(), std::invalid_argument);
}

TEST(params, default_checkpointing_does_not_hash_inputs_or_discover_units) {
  Params P;
  P.Nmax = 1;
  P.fdm = true;
  std::ofstream(P.workdir->unitaryfn(0)) << "not a checkpoint";
  const auto absent = P.workdir->get() + "/not-created";
  EXPECT_NO_THROW(P.initialize_checkpointing(absent, absent));
  EXPECT_FALSE(P.laststored.has_value());
  EXPECT_TRUE(P.checkpoint_generations.empty());
  EXPECT_EQ(P.checkpoint_param_fingerprint, 0u);
  EXPECT_EQ(P.checkpoint_data_fingerprint, 0u);
  EXPECT_TRUE(P.checkpoint_tip().is_nil());
}

TEST(params, persistent_workdir_requires_resume) {
  Workdir parent(".", true);
  Params P;
  P.workdir = std::make_unique<Workdir>(parent.get() + "/checkpoint", WorkdirMode::persistent_exact, true);

  EXPECT_THROW(P.init_laststored(), std::invalid_argument);
}

TEST(params, resume_includes_automatic_lanczos_precision) {
  Workdir parent(".", true);
  Params P;
  P.workdir = std::make_unique<Workdir>(parent.get() + "/checkpoint", WorkdirMode::persistent_exact, true);
  P.resume = true;
  P.Nmax = 1;
  P.tri = "cpp";
  P.tridiag_method = "lanczos";
  const auto param = parent.get() + "/param", data = parent.get() + "/data";
  std::ofstream(param) << "[param]\ntri=cpp\n";
  std::ofstream(data) << "star";
  P.initialize_checkpointing(param, data);
  const auto original = P.checkpoint_param_fingerprint;
  P.preccpp = 8192; // effective precision changed for the same input
  P.initialize_checkpointing(param, data);
  EXPECT_NE(P.checkpoint_param_fingerprint, original);
  P.tridiag_method = "rkpw";
  P.initialize_checkpointing(param, data);
  EXPECT_EQ(P.checkpoint_param_fingerprint, checkpoint_file_fingerprint(param));
}

TEST(params, resume_finds_contiguous_checkpoint_prefix) {
  Workdir parent(".", true);
  Params P;
  P.workdir = std::make_unique<Workdir>(parent.get() + "/checkpoint", WorkdirMode::persistent_exact, true);
  P.resume = true;
  P.Ninit = 1;
  P.Nmax = 4;
  std::ofstream(P.workdir->unitaryfn(1), std::ios::binary) << "checkpoint";
  std::ofstream(P.workdir->unitaryfn(2), std::ios::binary) << "checkpoint";

  P.init_laststored();

  ASSERT_TRUE(P.laststored.has_value());
  EXPECT_EQ(P.laststored.value(), 2U);
  EXPECT_TRUE(P.resume_iteration(1));
  EXPECT_TRUE(P.resume_iteration(2));
  EXPECT_FALSE(P.resume_iteration(3));
}

TEST(params, resume_rejects_checkpoint_gaps) {
  Workdir parent(".", true);
  Params P;
  P.workdir = std::make_unique<Workdir>(parent.get() + "/checkpoint", WorkdirMode::persistent_exact, true);
  P.resume = true;
  P.Nmax = 3;
  std::ofstream(P.workdir->unitaryfn(0), std::ios::binary) << "checkpoint";
  std::ofstream(P.workdir->unitaryfn(2), std::ios::binary) << "checkpoint";

  EXPECT_THROW(P.init_laststored(), std::runtime_error);
}

int main(int argc, char **argv) {
   ::testing::InitGoogleTest(&argc, argv);
   return RUN_ALL_TESTS();
}
