#ifndef _algo_DMNRG_hpp_
#define _algo_DMNRG_hpp_

#include <cmath>
#include <complex>
#include <cstddef>
#include <memory>
#include <string>
#include <tuple>
#include <utility>

#include "traits.hpp"
#include "blas_gemm.hpp"
#include "algo.hpp"
#include "spectrum.hpp"

namespace NRG {

using namespace std::complex_literals;

// OPTIMIZATION NOTE: the inner loop should involve the last index.

template<scalar S, typename Matrix = Matrix_traits<S>, typename t_coef = coef_traits<S>, typename t_eigen = eigen_traits<S>, typename t_weight = weight_traits<S>>
class Algo_DMNRG : public Algo<S> {
 private:
   inline static const std::string algoname = "DMNRG";
   SpectrumRealFreq<S> spec;
   const int sign; // 1 for bosons, -1 for fermions
   using CB = ChainBinning<S>;
   std::unique_ptr<CB> cb;
 public:
   using Algo<S>::P;
   Algo_DMNRG(const std::string &name, const std::string &prefix, const gf_type gt, const Params &P) :
     Algo<S>(P), spec(name, algoname, spec_fn(name, prefix, algoname), P, true), sign(gf_sign(gt)) {}
   void begin(const Step &step) override { cb = std::make_unique<CB>(P, step.energy_slopes() != nullptr); }
    void calc(const Step &step, const Eigen<S> &diagIp, const Eigen<S> &diagI1, const Matrix &op1, const Matrix &op2,
              t_coef factor, const Invar &Ip, const Invar &I1, const DensMatElements<S> &rho, [[maybe_unused]] const Stats<S> &stats) override
    {
      with_transition_slots<S>(step, Ip, I1, [&](auto locate) {
        const auto Emin = step.scale() * P.getEmin();
        const auto Emax = step.scale() * P.getEmax();
        const auto &rhoNIp = rho.at(Ip);
        const auto &rhoNI1 = rho.at(I1);
        const auto nrIpKept = diagIp.getnrkept();
        const auto nrI1Kept = diagI1.getnrkept();
        if (nrIpKept == 0 || nrI1Kept == 0) return;

        const auto op2_kept = submatrix_const(op2, {0, nrI1Kept}, {0, nrIpKept});
        const auto op1_kept = submatrix_const(op1, {0, nrI1Kept}, {0, nrIpKept});
        const auto rhoNIp_kept = submatrix_const(rhoNIp, {0, nrIpKept}, {0, nrIpKept});
        const auto rhoNI1_kept = submatrix_const(rhoNI1, {0, nrI1Kept}, {0, nrI1Kept});
        Matrix sumA(nrI1Kept, nrIpKept);
        gemm_rowmajor<S>(S(1), op2_kept, GemmTranspose::none, rhoNIp_kept, GemmTranspose::transpose, S(0), sumA);
        Matrix op1_conj(nrI1Kept, nrIpKept);
        for (const auto i : range0(nrI1Kept))
          for (const auto j : range0(nrIpKept))
            op1_conj(i, j) = conj_me(op1_kept(i, j));
        Matrix sumB(nrI1Kept, nrIpKept);
        gemm_nn<S>(S(1), rhoNI1_kept, op1_conj, S(0), sumB);

        for (const auto rj: diagI1.kept())
          for (const auto rm: diagIp.kept()) {
            const auto energy = diagI1.values.abs_zero(rj) - diagIp.values.abs_zero(rm);
            if (std::abs(energy) < Emin || std::abs(energy) > Emax) continue;
            const auto weightA = sumA(rj, rm) * conj_me(op1_kept(rj, rm));
            const auto weightB = sumB(rj, rm) * op2_kept(rj, rm);
            cb->add(locate(*cb, energy, rm, rj), weightA + (-sign) * weightB, factor);
          }
      });
    }
    void end([[maybe_unused]] const Step &step) override {
      spec.mergeNN2(*cb.get(), step);
      cb.reset();
    }
    void save() override { spec.save(); }
    std::string rho_type() override { return "rho"; }
};

template<scalar S, typename Matrix = Matrix_traits<S>, typename t_coef = coef_traits<S>, typename t_eigen = eigen_traits<S>, typename t_weight = weight_traits<S>>
class Algo_DMNRGmats : public Algo<S> {
 private:
   inline static const std::string algoname = "DMNRGmats";
   GFMatsubara<S> gf;
   const int sign;
   const gf_type gt;
   using CM = ChainMatsubara<S>;
   std::unique_ptr<CM> cm;
 public:
   using Algo<S>::P;
   Algo_DMNRGmats(const std::string &name, const std::string &prefix, const gf_type gt_, const Params &P_) :
     Algo<S>(P_), gf(name, algoname, spec_fn(name, prefix, algoname), gt_, P_), sign(gf_sign(gt_)), gt(gt_) {}
   void begin(const Step &) override { cm = std::make_unique<CM>(P, gt); }
    void calc([[maybe_unused]] const Step &step, const Eigen<S> &diagIp, const Eigen<S> &diagI1, const Matrix &op1, const Matrix &op2,
              t_coef factor, [[maybe_unused]] const Invar &Ip, [[maybe_unused]] const Invar &I1, const DensMatElements<S> &rho, [[maybe_unused]] const Stats<S> &stats) override
     {
       const auto &rhoNIp = rho.at(Ip);
       const auto &rhoNI1 = rho.at(I1);
       const auto nrIpKept = diagIp.getnrkept();
       const auto nrI1Kept = diagI1.getnrkept();
       if (nrIpKept == 0 || nrI1Kept == 0) return;

       const auto op2_kept = submatrix_const(op2, {0, nrI1Kept}, {0, nrIpKept});
       const auto op1_kept = submatrix_const(op1, {0, nrI1Kept}, {0, nrIpKept});
       const auto rhoNIp_kept = submatrix_const(rhoNIp, {0, nrIpKept}, {0, nrIpKept});
       const auto rhoNI1_kept = submatrix_const(rhoNI1, {0, nrI1Kept}, {0, nrI1Kept});
        Matrix sumA(nrI1Kept, nrIpKept);
        gemm_rowmajor<S>(S(1), op2_kept, GemmTranspose::none, rhoNIp_kept, GemmTranspose::transpose, S(0), sumA);
        Matrix op1_conj(nrI1Kept, nrIpKept);
        for (const auto i : range0(nrI1Kept))
          for (const auto j : range0(nrIpKept))
            op1_conj(i, j) = conj_me(op1_kept(i, j));
        Matrix sumB(nrI1Kept, nrIpKept);
        gemm_nn<S>(S(1), rhoNI1_kept, op1_conj, S(0), sumB);

       const auto term = [this](const auto energy, const auto weightA, const auto weightB, const auto n) {
         if (gt == gf_type::fermionic || n>0 || std::abs(energy) > WEIGHT_TOL) // [[likely]]
           return (weightA + (-sign) * weightB) / (ww(n, gt, P.T)*1i - energy);
         else // bosonic w=0 && Em=Ej case
           return -weightA / t_weight(P.T);
       };
       for (const auto rm: diagIp.kept())
         for (const auto rj: diagI1.kept()) {
           const auto energy = diagI1.values.abs_zero(rj) - diagIp.values.abs_zero(rm);
           const auto weightA = sumA(rj, rm) * conj_me(op1_kept(rj, rm));
           const auto weightB = sumB(rj, rm) * op2_kept(rj, rm);
           for (size_t n = 0; n < P.mats; n++)
             cm->add(n, factor * term(energy, weightA, weightB, n));
         }
     }
    void end([[maybe_unused]] const Step &step) override {
           gf.merge(*cm.get());
           cm.reset();
    }
    void save() override { gf.save(); }
    std::string rho_type() override { return "rho"; }
};

} // namespace

#endif
