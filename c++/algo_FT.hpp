#ifndef _algo_FT_hpp_
#define _algo_FT_hpp_

#include <cmath>
#include <complex>
#include <cstddef>
#include <memory>
#include <string>
#include <tuple>
#include <utility>

#include "traits.hpp"
#include "algo.hpp"
#include "spectrum.hpp"

// The first matrix element is conjugated! This is <rp|OP1^dag|r1> <r1|OP2|rp> (wp - s*w1)/(z+Ep-E1)

namespace NRG {

using namespace std::complex_literals;

namespace detail {

// Transport and static response use the same kept-state matrix elements, with different thermal weights.
template<scalar S, typename Matrix, typename StatFactor>
weight_traits<S> sum_kept_response(const Eigen<S> &ket, const Eigen<S> &bra, const Matrix &op1, const Matrix &op2,
                                 const StatFactor &stat_factor) {
  weight_traits<S> value{};
  for (const auto j : bra.kept())
    for (const auto i : ket.kept())
      value += conj_me(op1(j, i)) * op2(j, i) * stat_factor(bra.values.abs_corr(j), ket.values.abs_corr(i));
  return value;
}

} // namespace detail

template<scalar S, typename Matrix = Matrix_traits<S>, typename t_coef = coef_traits<S>, typename t_eigen = eigen_traits<S>>
class Algo_FT : public Algo<S> {
 private:
   inline static const std::string algoname = "FT";
   SpectrumRealFreq<S> spec;
   const int sign; // 1 for bosons, -1 for fermions
   using CB = ChainBinning<S>;
   std::unique_ptr<CB> cb;
 public:
   using Algo<S>::P;
   Algo_FT(const std::string &name, const std::string &prefix, const gf_type &gt, const Params &P) :
     Algo<S>(P), spec(name, algoname, spec_fn(name, prefix, algoname), P), sign(gf_sign(gt)) {}
   void begin(const Step &) override { cb = std::make_unique<CB>(P); }
   void calc([[maybe_unused]] const Step &step, const Eigen<S> &diagIp, const Eigen<S> &diagI1, const Matrix &op1, const Matrix &op2, 
             const t_coef factor, const Invar &Ip, const Invar &I1, const DensMatElements<S> &, const Stats<S> &stats) override
   {
     const auto stat_factor = [T = P.T.value(), &stats, &Ip, &I1, this](const auto E1, const auto Ep) {
       return ((-sign) * stats.boltzmann(I1, E1, T) + stats.boltzmann(Ip, Ep, T))/stats.Zft;
     };
     const auto term = [&diagI1, &diagIp, &op1, &op2, &stat_factor](const auto r1, const auto rp) {
       const auto E1 = diagI1.values.abs_corr(r1);
       const auto Ep = diagIp.values.abs_corr(rp);
       return std::make_pair(E1 - Ep, conj_me(op1(r1, rp)) * op2(r1, rp) * stat_factor(E1,Ep));
     };
     for (const auto r1: diagI1.kept())
       for (const auto rp: diagIp.kept())
         cb->add(term(r1, rp), factor);
   }
    void end(const Step &step) override {
      spec.mergeNN2(*cb.get(), step);
      cb.reset();
    }
    void save() override { spec.save(); }
};

template<scalar S, typename Matrix = Matrix_traits<S>, typename t_coef = coef_traits<S>, typename t_eigen = eigen_traits<S>, typename t_weight = weight_traits<S>>
class Algo_FTmats : public Algo<S> {
 private:
   inline static const std::string algoname = "FTmats";
   GFMatsubara<S> gf;
   const int sign;
   const gf_type gt;
   using CM = ChainMatsubara<S>;
   std::unique_ptr<CM> cm;
 public:
   using Algo<S>::P;
   Algo_FTmats(const std::string &name, const std::string &prefix, const gf_type gt_, const Params &P_) :
     Algo<S>(P_), gf(name, algoname, spec_fn(name, prefix, algoname), gt_, P_), sign(gf_sign(gt_)), gt(gt_) {}
   void begin(const Step &) override { cm = std::make_unique<CM>(P, gt); }
    void calc(const Step &step, const Eigen<S> &diagIp, const Eigen<S> &diagI1, const Matrix &op1, const Matrix &op2,
              t_coef factor, const Invar &Ip, const Invar &I1, const DensMatElements<S> &, const Stats<S> &stats) override
    {
      const auto T = P.T.value();
      if (!step.exact_final_shell() && !step.N_for_merging()) return;
      const ShellWindow window(step, P);
      const auto Z = stats.Zft;
      const auto pair_factors = [&](const auto r1, const auto rp) {
        const auto E1 = diagI1.values.abs_corr(r1);
        const auto Ep = diagIp.values.abs_corr(rp);
        const auto energy = E1 - Ep;
        const auto patch = step.exact_final_shell() ? 1. : window(energy);
        const auto matrix_element = conj_me(op1(r1, rp)) * op2(r1, rp) * (patch / Z);
        const auto a = matrix_element * stats.boltzmann(Ip, Ep, T);
        const auto b = matrix_element * stats.boltzmann(I1, E1, T);
        const auto zero = gt == gf_type::bosonic ? detail::static_boson(energy, T, a, b, true) : S{};
        return std::make_tuple(energy, a - sign * b, zero);
      };
      const auto kept_p = diagIp.kept().size();
      detail::accumulate_matsubara_transitions(P.mats, diagI1.kept().size() * kept_p,
        [&](const size_t pair) { return pair_factors(pair / kept_p, pair % kept_p); },
        [&](const size_t n, const auto &transition) {
          const auto &[energy, weight, zero_freq_bosonic_weight] = transition;
          const t_weight term = gt == gf_type::fermionic || n > 0
                              ? weight / (cm->frequency(n) * 1i - energy) : t_weight(zero_freq_bosonic_weight);
          cm->add(n, factor * term);
        });
    }
    void end(const Step &step) override {
      // Only now is it known whether the full finite chain was diagonalised.
      gf.merge(*cm, step.exact_final_shell());
      cm.reset();
    }
    void save() override { gf.save(); }
};

// Calculation of the temperature-dependent linear conductrance G(T) using the linear response theory &
// impurity-level spectral density.  See Yoshida, Seridonio, Oliveira, arxiv:0906.4289, Eq. (8).
template<scalar S, int n, typename Matrix = Matrix_traits<S>, typename t_coef = coef_traits<S>, typename t_eigen = eigen_traits<S>>
class Algo_GT : public Algo<S> {
 private:
   inline static const std::string algoname = n == 0 ? "GT" : (n == 1 ? "I1T" : "I2T");
   TempDependence<S> td;
   using CT = ChainTempDependence<S>;
   std::unique_ptr<CT> ct;
 public:
   using Algo<S>::P;
   Algo_GT(const std::string &name, const std::string &prefix, const gf_type gt, const Params &P) : 
     Algo<S>(P), td(name, algoname, spec_fn(name, prefix, algoname), P) {
     my_assert(gt == gf_type::fermionic);
     static_assert(n ==0 || n == 1 || n == 2);
   }
   void begin(const Step &) override { ct = std::make_unique<CT>(); }
   void calc(const Step &step, const Eigen<S> &diagIp, const Eigen<S> &diagI1, const Matrix &op1, const Matrix &op2, 
             t_coef factor, const Invar &Ip, const Invar &I1, const DensMatElements<S> &, const Stats<S> &stats) override
   {
     const double temperature = P.gtp * step.scale(); // in absolute units! stats.Zgt is evaluated for this temperature.
     const auto stat_factor = [&, beta = 1.0/temperature, Z = stats.Zgt, E0 = stats.thermal_min](const auto E1, const auto Ep) {
       if (P.parity_projection()) {
         // Integrate the projected spectral weight against -df/domega.
         const auto q = std::exp(-beta * std::abs(E1 - Ep));
         const auto w = stats.boltzmann(Ip, Ep, temperature) + stats.boltzmann(I1, E1, temperature);
         return beta * q / ((1 + q) * (1 + q)) * w * std::pow(E1 - Ep, n) / Z;
       }
       return beta / (std::exp(+beta*(E1 - E0)) + std::exp(+beta*(Ep - E0))) * std::pow(E1 - Ep, n)/Z; // n is template parameter
     };
     ct->add(temperature, factor * detail::sum_kept_response(diagIp, diagI1, op1, op2, stat_factor));
   }
    void end([[maybe_unused]] const Step &) override {
      td.merge(*ct.get());
    }
    void save() override { td.save(); }
};

// Calculation of the temperature-dependent susceptibility chi_AB(T) using the linear response theory and the matrix
// elements of global operators. Binning needs to be turned off. Note that Zchit needs to be calculated with the same
// 'temperature' parameter that we use for the exponential functions in the following equation. The output is
// chi/beta = k_B T chi, as we prefer.
template<scalar S, typename Matrix = Matrix_traits<S>, typename t_coef = coef_traits<S>, typename t_eigen = eigen_traits<S>>
class Algo_CHIT : public Algo<S> {
 private:
   inline static const std::string algoname = "CHIT";
   TempDependence<S> td;
   using CT = ChainTempDependence<S>;
   std::unique_ptr<CT> ct;
 public:
   using Algo<S>::P;
   Algo_CHIT(const std::string &name, const std::string &prefix, const gf_type gt, const Params &P) : 
     Algo<S>(P), td(name, algoname, spec_fn(name, prefix, algoname), P) {
     my_assert(gt == gf_type::bosonic);
   }
   void begin(const Step &) override { ct = std::make_unique<CT>(); }
   void calc(const Step &step, const Eigen<S> &diagIp, const Eigen<S> &diagI1, const Matrix &op1, const Matrix &op2,
             t_coef factor, const Invar &Ip, const Invar &, const DensMatElements<S> &, const Stats<S> &stats) override
   {
     const double temperature = P.chitp * step.scale(); // in absolute units! stats.Zchit is evaluated for this temperature.
     if (stats.excluded.contains(Ip)) return; // the susceptibility operators preserve parity
     const auto stat_factor = [temperature, Z = stats.Zchit, E0 = stats.thermal_min](const auto E1, const auto Ep) {
       return chit_weight(E1 - E0, Ep - E0, 1.0/temperature)/Z;
     };
     ct->add(temperature, factor * detail::sum_kept_response(diagIp, diagI1, op1, op2, stat_factor));
   }
    void end([[maybe_unused]] const Step &) override {
      td.merge(*ct.get());
    }
    void save() override { td.save(); }
};

} // namespace

#endif
