#ifndef _algo_hpp_
#define _algo_hpp_

#include "spectrum_names.hpp"
#include <string>
#include <memory>
#include <list>
#include <functional> // std::function
#include <fmt/format.h>
#include "traits.hpp"
#include "params.hpp"
#include "eigen.hpp"
#include "operators.hpp"
#include "invar.hpp"
#include "step.hpp"
#include "stats.hpp"

namespace NRG {

// Wrapper class for NRG spectral-function algorithms
template<scalar S, typename t_coef = coef_traits<S>, typename Matrix = Matrix_traits<S>>
class Algo {
 private:
 public:
   const Params &P;
   bool use_fdm_sqrt = false; // set for fermionic FDM spectra when building the spectrum list
   const S *environment_weight = nullptr; // elastic term for additive global FDM correlators
   Algo() = delete;
   Algo(const Algo&) = delete;
   explicit Algo(const Params &P_) : P(P_) {}
   virtual ~Algo() {}
    virtual void begin(const Step &) = 0;
    virtual void calc(const Step &, const Eigen<S> &, const Eigen<S> &, const Matrix &, const Matrix &,
                      const t_coef, const Invar &, const Invar &, const DensMatElements<S> &, const Stats<S> &stats) = 0;
    virtual void end(const Step &) = 0;
    virtual void save() = 0;
    virtual std::string rho_type() { return ""; } // what rho type is required
};

using FactorFnc = std::function<double(const Invar &, const Invar &)>;
using CheckFnc = std::function<bool(const Invar &, const Invar &, int)>;

// All information about calculating a spectral function: pointers to the operator data, raw spectral data
// acccumulators, algorithm, etc.
template <scalar S>
class BaseSpectrum {
 public:
   // Keep the tensor itself by reference: its number of outer copies can
   // change at every iteration. Orthogonal copies contribute incoherently.
   struct Operand {
     const MatrixElements<S> *single = nullptr;
     const SpTensor<S> *tensor = nullptr;
     Operand(const MatrixElements<S> &m) : single(&m) {}
     Operand(const SpTensor<S> &t) : tensor(&t) {}
     [[nodiscard]] size_t size() const { return single ? 1 : tensor->copies.size(); }
     const MatrixElements<S> &operator[](size_t i) const { return single ? *single : tensor->copies[i]; }
   };
   Operand op1, op2;
   int spin{};                      // -1 or +1, or 0 where irrelevant
   using spAlgo = std::shared_ptr<Algo<S>>;
   spAlgo algo;      // Algo_FDM, Algo_DMNRG,...
   FactorFnc ff;
   CheckFnc cf;
   BaseSpectrum(Operand op1_, Operand op2_, const int spin_, spAlgo algo_, FactorFnc ff_, CheckFnc cf_) :
     op1(op1_), op2(op2_), spin(spin_), algo(algo_), ff(ff_), cf(cf_) {}
   // The first operator in the correlator is adjointed. For a real spectral density, A = -Im G^R / pi.
   // spin selects the resolved component, with 0 used for spin-independent or spin-reduced operators.
    void calc(const Step &step, const DiagInfo<S> &diag,
              const DensMatElements<S> &rho, const DensMatElements<S> &rhoFDM, const Stats<S> &stats, const Symmetry<S> &, const Params &) {
      algo->begin(step);
      const auto & rho_here = algo->rho_type() == "rhoFDM" ? rhoFDM : rho;
      for (const auto copy : range0(std::min(op1.size(),op2.size()))) for (const auto &[II, op1_mat] : op1[copy]) {
        const auto &[Ij, Ii] = II;
        const auto op2_it = op2[copy].find(II);
        if (op2_it == op2[copy].end()) continue;
        if (!cf(Ij, Ii, spin)) continue;
        // Project the populations only. Even a sector with zero population
        // can occur between the two operators in the Lehmann sum.
        const auto diagi = diag.find(Ii);
        const auto diagj = diag.find(Ij);
        if (diagi == diag.end() || diagj == diag.end()) continue;
        algo->calc(step, diagi->second, diagj->second, op1_mat, op2_it->second, ff(Ii, Ij), Ii, Ij, rho_here, stats); // stats.Zft needed
      }
      algo->end(step);
    }
};
template <scalar S> using speclist = std::list<BaseSpectrum<S>>;

inline auto spec_fn(const std::string &name, const std::string &prefix, const std::string &algoname, const bool save = true) {
  if (save) fmt::print("Spectrum: {} {} {}\n", name, prefix, algoname); // Don't show if it's not going to be saved
  return spectrum_file_stem(prefix, algoname, name);
}

} // namespace

#include "algo_FT.hpp"
#include "algo_DMNRG.hpp"
#include "algo_FDM.hpp"
#include "algo_CFS.hpp"

#endif
