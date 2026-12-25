#ifndef _oprecalc_hpp_
#define _oprecalc_hpp_

#include <cstddef>
#include <iostream>
#include <string>
#include <set>
#include <memory>
#include <optional>
#include <ostream>
#include <utility>
#include <stdexcept>
#include <functional>
#include <vector>
#include <range/v3/view/map.hpp>
#include "spectrum_names.hpp"
#include "tdnrg_local.hpp"
#include "tasks.hpp"
#include "time_mem.hpp"
#include "operators.hpp"
#include "doublet_transfer.hpp"
#include "symmetry.hpp"
#include "step.hpp"
#include "params.hpp"
#include "algo.hpp"
#include "fdm_environment.hpp"
#include "stats.hpp"

#include <fmt/format.h>

namespace NRG {

template<scalar S>
class Oprecalc {
 private:
   RUNTYPE runtype;
   std::shared_ptr<Symmetry<S>> Sym;
   MemTime &mt; // ref!
   const Params &P;
 public:
   // Operators required to calculate expectation values and spectral densities
   struct Ops : public std::set<std::pair<std::string,std::string>> {
     void report(std::ostream &F = std::cout) {
       F << std::endl << "Computing the following operators:" << std::endl;
       for (const auto &[type, name]: *this) fmt::print("{} {}\n", name, type);
     }
      // Singlet operators are always recomputed in the first NRG run, so that we can calculate the expectation values.
      [[nodiscard]] bool do_s(const std::string &name, const Params &P_, const Step &step) {
        if (P_.floquet && name == "m") return true;                            // needed for Floquet truncation in both sweeps
        if (step.nrg()) return true;                                          // for computing <O>
       if (step.dmnrg() && P_.fdmexpv && step.N() <= P_.fdmexpvn) return true; // for computing <O> using FDM algorithm
       if (step.dmnrg() && P_.tdnrg_measure()) return true;                   // for O(t) after a quench (TDNRG)
       return this->count({"s", name});
     }
     [[nodiscard]] bool do_g(const std::string &name, const Params &P_, const Step &step) {
       if (step.nrg()) return true;                                          // for computing <O>
       if (step.dmnrg() && P_.fdmexpv && step.N() <= P_.fdmexpvn) return true; // for computing <O> using FDM algorithm
       return this->count({"g", name});
     }
   };
   Ops ops;
   std::optional<TDNRGLocalOp> local;

   // Spectral densities
    struct SL : public speclist<S> {
      void calc(const Step &step, const DiagInfo<S> &diag, DensMatElements<S> &rho, DensMatElements<S> &rhoFDM,
                const Stats<S> &stats, MemTime &mt_, const Symmetry<S> &Sym_, const Params &P_) {
        const auto section_timing = mt_.time_it("spec");
        // The spectra are independent (each has its own algorithm object): one task per spectrum.
        std::vector<BaseSpectrum<S> *> spectra;
        for (auto &i : *this) spectra.push_back(&i);
        // Share one immutable set of roots per shell. Expectation values and
        // bosonic spectra still use the original reduced density matrix.
        DensMatElements<S> roots;
        if (P_.fdm_sqrt && std::any_of(spectra.begin(), spectra.end(), [](const auto *s) { return s->algo->use_fdm_sqrt; }))
          for (const auto &[I, block] : rhoFDM) roots.emplace(I, detail::fdm_density_root(block));
        parallel_tasks(spectra.size(), P_.task_threads(), [&](const size_t k) {
          spectra[k]->calc(step, diag, rho, spectra[k]->algo->use_fdm_sqrt ? roots : rhoFDM, stats, Sym_, P_);
        });
      }
      void save() {
        for (auto &i : *this) i.algo->save();
      }
    };
   SL sl;
   std::list<FDMEnvironment<S>> environments; // stable addresses shared by gt, ls and Matsubara
 
   // Wrapper routine for recalculations
   template <typename RecalcFnc>
     MatrixElements<S> recalc(const std::string &name, const MatrixElements<S> &mold, RecalcFnc recalc_fnc, const std::string &tip,
                              const Step &step, const DiagInfo<S> &diag, const SubspaceStructure &substruct) {
       nrglog('0', "\n#### Recalculate " << tip << " " << name);
       auto mnew = recalc_fnc(diag, substruct, mold);
       if (tip == "g") Sym->recalc_global(step, diag, name, mnew);
       return mnew;
     }

   template <typename ... Args>
     MatrixElements<S> recalc_or_clear(const bool selected, Args&& ... args) {
       return selected ? recalc(std::forward<Args>(args)...) : MatrixElements<S>();
     }

    // Recalculate operator matrix representations
    void recalculate_operators(Operators<S> &a, const Step &step, const DiagInfo<S> &diag, const SubspaceStructure &substruct, const Params &P_) {
      nrglog('@', "recalculate_operators()");
      const auto section_timing = mt.time_it("recalc");
      std::unique_ptr<CudaRecalcScope<S>> cuda_recalc;
      if (P_.mult_backend() == MultBackend::cuda) {
        cuda_recalc = std::make_unique<CudaRecalcScope<S>>();
        for (const auto &diag_entry : diag) {
          const auto &eig = diag_entry.second;
          for (const auto block : range0(eig.U.size())) cuda_recalc->register_matrix(eig.U.get(block));
        }
      }
      // Each operator is recalculated independently (one task per operator, see parallel_tasks()). Whether an
      // operator is needed is decided before the tasks run.
      std::vector<std::function<void()>> tasks;
      const auto add = [&](const bool selected, auto &m, const std::string &name, auto recalc_fnc, const char *tip) {
        tasks.emplace_back([this, selected, &m, &name, recalc_fnc, tip, &step, &diag, &substruct] {
          m = recalc_or_clear(selected, name, m, recalc_fnc, tip, step, diag, substruct);
        });
      };
       for (auto &[name, m] : a.ops)
         add(ops.do_s(name, P_, step), m, name, [this](const auto &... pr) { return Sym->recalc_singlet(pr..., 1);  }, "s");
       for (auto &[name, m] : a.impurity)
         add(true, m, name, [this](const auto &... pr) { return Sym->recalc_singlet(pr..., 1); }, "s");
       for (auto &[name, m] : a.opsp)
         add(ops.count({"p", name}), m, name, [this](const auto &... pr) { return Sym->recalc_singlet(pr..., -1); }, "p");
       for (auto &[name, m] : a.opsg)
         add(ops.do_g(name, P_, step), m, name, [this](const auto &... pr) { return Sym->recalc_singlet(pr...,  1); }, "g");
       for (auto &[name, m] : a.opd) {
         add(ops.count({"d", name}), m, name, [this, &a, &op_name = name](const auto &... pr) {
           if (const auto it = a.doublet_masks.find(op_name); it != a.doublet_masks.end()) return Sym->recalc_doublet_masked(pr..., it->second);
           return Sym->recalc_doublet(pr...);
         }, "d");
       }
       for (auto &[name, m] : a.opt)
         add(ops.count({"t", name}), m, name, [this](const auto &... pr) { return Sym->recalc_triplet(pr...);     }, "t");
       for (auto &[name, m] : a.opquint)
         add(ops.count({"quint", name}), m, name, [this](const auto &... pr) { return Sym->recalc_quintet(pr...); }, "quint");
       for (auto &tensor : a.tensors | ranges::views::values)
         tasks.emplace_back([this, &tensor, &diag, &substruct] { tensor = Sym->recalc_sp_tensor(diag,substruct,tensor); });
       for (auto &[name, m] : a.opot)
         add(ops.count({"ot", name}), m, name, [this](const auto &... pr) { return Sym->recalc_orb_triplet(pr...); }, "ot");
       for (auto &[name, m] : a.opq)
         add(ops.count({"q", name}), m, name, [this](const auto &... pr) { return Sym->recalc_quadruplet(pr...);  }, "q");
       parallel_tasks(tasks.size(), P_.task_threads(), [&tasks](const size_t i) { tasks[i](); });
     }

   // Special case for Floquet problems
    MatrixElements<S> recalculate_operator_m(const Operators<S> &a, const Step &step, const DiagInfo<S> &diag, const SubspaceStructure &substruct) {
      nrglog('@', "recalculate_operator_m()");
      const auto section_timing = mt.time_it("recalc");
      const auto found = a.ops.find("m");
      if (found == a.ops.end()) throw std::runtime_error("Floquet operator m is unavailable during recalculation");
      return recalc("m", found->second, [this](const auto &... pr) { return Sym->recalc_singlet(pr..., 1); },
                    "s", step, diag, substruct);
    }

   // Establish the data structures for storing spectral information [and prepare output files].
   template<typename A, typename M>
     [[nodiscard]] bool prepare_spec_algo(std::string prefix, const Params &P_, FactorFnc ff, CheckFnc cf, M && op1, M && op2, int spin,
                            std::string name, const gf_type gt, const S *elastic = nullptr) {
       BaseSpectrum<S> spec(std::forward<M>(op1), std::forward<M>(op2), spin, std::make_shared<A>(name, prefix, gt, P_), ff, cf);
       spec.algo->use_fdm_sqrt = P_.fdm_sqrt && gt == gf_type::fermionic && spec.algo->rho_type() == "rhoFDM";
       spec.algo->environment_weight = elastic;
       sl.push_back(spec);
       return true; // recalculation of operators required
     }

   template<typename ... Args>
     [[nodiscard]] bool prepare_spec(std::string prefix, Args && ... args) {
       bool b = false;
       if (prefix == "gt") {
         if (runtype == RUNTYPE::NRG) b |= prepare_spec_algo<Algo_GT<S,0>>(prefix, P, std::forward<Args>(args)...);
         return b;
       }
       if (prefix == "i1t") {
         if (runtype == RUNTYPE::NRG) b |= prepare_spec_algo<Algo_GT<S,1>>(prefix, P, std::forward<Args>(args)...);
         return b;
       }
       if (prefix == "i2t") {
         if (runtype == RUNTYPE::NRG) b |= prepare_spec_algo<Algo_GT<S,2>>(prefix, P, std::forward<Args>(args)...);
         return b;
       }
       if (prefix == "chit") {
         if (runtype == RUNTYPE::NRG) b |= prepare_spec_algo<Algo_CHIT<S>>(prefix, P, std::forward<Args>(args)...);
         return b;
       }
       // If we did not return from this funciton by this point, what we are computing is the spectral function. There are
       // several possibilities in this case, all of which may be enabled at the same time.
       if (runtype == RUNTYPE::NRG) {
         if (P.finite)     b |= prepare_spec_algo<Algo_FT<S>>    (prefix, P, std::forward<Args>(args)...);
         if (P.finitemats) b |= prepare_spec_algo<Algo_FTmats<S>>(prefix, P, std::forward<Args>(args)...);
       }
       if (runtype == RUNTYPE::DMNRG) {
         if (P.dmnrg)     b |= prepare_spec_algo<Algo_DMNRG<S>>(prefix, P, std::forward<Args>(args)...);
         if (P.dmnrgmats) b |= prepare_spec_algo<Algo_DMNRGmats<S>>(prefix, P, std::forward<Args>(args)...);
         if (P.cfs)       b |= prepare_spec_algo<Algo_CFS<S>>(prefix, P, std::forward<Args>(args)...);
         if (P.cfsgt)     b |= prepare_spec_algo<Algo_CFSgt<S>>(prefix, P, std::forward<Args>(args)...);
         if (P.cfsls)     b |= prepare_spec_algo<Algo_CFSls<S>>(prefix, P, std::forward<Args>(args)...);
         if (P.fdm)       b |= prepare_spec_algo<Algo_FDM<S>>(prefix, P, std::forward<Args>(args)...);
         if (P.fdmgt)     b |= prepare_spec_algo<Algo_FDMgt<S>>(prefix, P, std::forward<Args>(args)...);
         if (P.fdmls)     b |= prepare_spec_algo<Algo_FDMls<S>>(prefix, P, std::forward<Args>(args)...);
         if (P.fdmmats)   b |= prepare_spec_algo<Algo_FDMmats<S>>(prefix, P, std::forward<Args>(args)...);
       }
       return b;
     }

   // Operators in the requested correlators whose matrix elements are all zero
   std::set<std::string> zero_operators;

   // Zero matrix elements in the seed remain zero in all iterations.
   static bool is_zero(const MatrixElements<S> &op) {
     return ranges::all_of(op | ranges::views::values, [](const auto &matrix) { return frobenius_norm(matrix) == 0.0; });
   }

    void loopover(const CustomOp<S> &set1, const CustomOp<S> &set2,
                  const string_token &stringtoken, FactorFnc ff, CheckFnc cf,
                  const std::string &prefix,
                  const std::string &type1, const std::string &type2, const gf_type gt, const int spin) {
     for (const auto &[name1, op1] : set1) {
       for (const auto &[name2, op2] : set2) {
         if (const auto name = spectrum_correlator(name1, name2, spin); stringtoken.find(name)) {
           if (runtype == RUNTYPE::NRG) {
             if (is_zero(op1)) zero_operators.insert(name1);
             if (is_zero(op2)) zero_operators.insert(name2);
           }
           const S *elastic = nullptr;
           if (runtype == RUNTYPE::DMNRG && prefix == "corr" && (type1 == "g" || type2 == "g") && (P.fdmmats || P.fdmgt || P.fdmls))
             elastic = &environments.emplace_back(op1, op2, type1 == "g", type2 == "g").elastic;
           if (prepare_spec(prefix, ff, cf, op1, op2, spin, name, gt, elastic)) {
             ops.insert({type1, name1});
             ops.insert({type2, name2});
          }
        }
      }
    }
  }

  // Reset lists of operators which need to be iterated
  Oprecalc(const RUNTYPE &runtype_, const Operators<S> &a, std::shared_ptr<Symmetry<S>> Sym_, MemTime &mt_, const Params &P_) :
    runtype(runtype_), Sym(Sym_), mt(mt_), P(P_)
  {
    std::cout << std::endl << "Computing the following spectra:" << std::endl;
    // Correlators (singlet operators of all kinds)
    string_token sts(P.specs);
    loopover(a.ops,  a.ops,  sts, Sym->CorrelatorFactorFnc(), Sym->TrivialCheckSpinFnc(), "corr", "s", "s", gf_type::bosonic, 0);
    loopover(a.opsp, a.opsp, sts, Sym->CorrelatorFactorFnc(), Sym->TrivialCheckSpinFnc(), "corr", "p", "p", gf_type::bosonic, 0);
    loopover(a.opsg, a.opsg, sts, Sym->CorrelatorFactorFnc(), Sym->TrivialCheckSpinFnc(), "corr", "g", "g", gf_type::bosonic, 0);
    loopover(a.ops,  a.opsg, sts, Sym->CorrelatorFactorFnc(), Sym->TrivialCheckSpinFnc(), "corr", "s", "g", gf_type::bosonic, 0);
    loopover(a.opsg, a.ops,  sts, Sym->CorrelatorFactorFnc(), Sym->TrivialCheckSpinFnc(), "corr", "g", "s", gf_type::bosonic, 0);
    // Static susceptibilities (singlet and spin-triplet operators)
    string_token stchit(P.specchit);
    loopover(a.ops,  a.ops,  stchit, Sym->CorrelatorFactorFnc(), Sym->TrivialCheckSpinFnc(), "chit", "s", "s", gf_type::bosonic, 0);
    loopover(a.ops,  a.opsg, stchit, Sym->CorrelatorFactorFnc(), Sym->TrivialCheckSpinFnc(), "chit", "s", "g", gf_type::bosonic, 0);
    loopover(a.opsg, a.ops,  stchit, Sym->CorrelatorFactorFnc(), Sym->TrivialCheckSpinFnc(), "chit", "g", "s", gf_type::bosonic, 0);
    loopover(a.opsg, a.opsg, stchit, Sym->CorrelatorFactorFnc(), Sym->TrivialCheckSpinFnc(), "chit", "g", "g", gf_type::bosonic, 0);
    loopover(a.opt,  a.opt,  stchit, Sym->SpinSuscFactorFnc(), Sym->TrivialCheckSpinFnc(), "chit", "t", "t", gf_type::bosonic, 0);
    // Dynamic spin susceptibilities (triplet operators)
    string_token stt(P.spect);
    loopover(a.opt, a.opt, stt, Sym->SpinSuscFactorFnc(), Sym->TrivialCheckSpinFnc(),  "spin", "t", "t", gf_type::bosonic, 0);
    loopover(a.opquint, a.opquint, stt, [sym = Sym](const Invar &, const Invar &bra) { return sym->mult(bra)/5.; },
             Sym->TrivialCheckSpinFnc(), "spin", "quint", "quint", gf_type::bosonic, 0);
    if ((P.symtype == "SP2KSU2" || P.symtype == "SP2KGSU2") && runtype == RUNTYPE::NRG) {
      const string_token requested(P.ops);
      for (const auto &name : a.opd | ranges::views::keys)
        if (requested.find(name)) ops.insert({"d",name});
      for (const auto &name : a.opt | ranges::views::keys)
        if (requested.find(name)) ops.insert({"t",name});
      for (const auto &name : a.opquint | ranges::views::keys)
        if (requested.find(name)) ops.insert({"quint",name});
    }
    string_token stot(P.specot);
    loopover(a.opot, a.opot, stot, Sym->OrbSuscFactorFnc(), Sym->TrivialCheckSpinFnc(), "orbspin", "ot", "ot", gf_type::bosonic, 0);
    const auto varmin = Sym->isfield() ? -1 : 0;
    const auto varmax = Sym->isfield() ? +1 : 0;
    // Symmetry types that conserve S_z but not S compute the doublet spectra per spin only: reject unsuffixed names.
    const auto require_spin_suffix = [&](const char *param, const std::string &list) {
      if (!Sym->isfield()) return;
      const string_token tokens(list);
      for (const auto &name1 : a.opd | ranges::views::keys)
        for (const auto &name2 : a.opd | ranges::views::keys)
          if (const auto name = spectrum_correlator(name1, name2); tokens.find(name))
            throw std::invalid_argument(fmt::format("{}: symmetry type {} computes the doublet spectra per spin; request {}-u and/or {}-d instead of {}.",
                                                    param, std::string(P.symtype), name, name, name));
    };
    require_spin_suffix("specd", P.specd);
    require_spin_suffix("specgt", P.specgt);
    require_spin_suffix("speci1t", P.speci1t);
    require_spin_suffix("speci2t", P.speci2t);
    // Spectral functions (doublet operators)
    string_token std(P.specd);
    string_token stgt(P.specgt);
    for (const auto &[name1,op1] : a.tensors) {
      const bool odd = op1.parity == -1;
      const auto &tokens = odd ? std : Sym->isfield() ? sts : stt;
      for (const auto &[name2,op2] : a.tensors) {
        const auto name = spectrum_correlator(name1,name2);
        const bool grouped = is_grouped_symplectic(P.symtype.value());
        const bool transport = grouped && odd && stgt.find(name);
        if (!tokens.find(name) && !transport) continue;
        const double dim = grouped ? (Sym->isfield() ? 2. : 4.)*P.sp_groups.at(Symplectic::fundamental_group(op1.weight,P.sp_groups))
                                   : double(Symplectic::Coefficients(int(P.channels)).dimension(op1.weight)) * (Sym->isfield() ? 1. : op1.spin+1.);
        const auto factor = [sym = Sym, dim](const Invar &, const Invar &bra) { return sym->mult(bra)/dim; };
        bool selected = transport && prepare_spec("gt",factor,Sym->TrivialCheckSpinFnc(),op1,op2,0,name,gf_type::fermionic);
        if (tokens.find(name))
          selected |= prepare_spec(odd ? "spec" : Sym->isfield() ? "corr" : "spin", factor, Sym->TrivialCheckSpinFnc(), op1, op2, 0, name,
                                   odd ? gf_type::fermionic : gf_type::bosonic);
        if (selected) {
          ops.insert({"tensor",name1});
          ops.insert({"tensor",name2});
        }
      }
    }
    for (int SPIN = varmin; SPIN <= varmax; SPIN += 2)
      loopover(a.opd, a.opd, std, Sym->SpecdensFactorFnc(), Sym->SpecdensCheckSpinFnc(), "spec", "d", "d", gf_type::fermionic, SPIN);
    for (int SPIN = varmin; SPIN <= varmax; SPIN += 2)
      loopover(a.opd, a.opd, stgt, Sym->SpecdensFactorFnc(), Sym->SpecdensCheckSpinFnc(), "gt", "d", "d", gf_type::fermionic, SPIN);
    string_token sti1t(P.speci1t);
    for (int SPIN = varmin; SPIN <= varmax; SPIN += 2)
      loopover(a.opd, a.opd, sti1t, Sym->SpecdensFactorFnc(), Sym->SpecdensCheckSpinFnc(),"i1t", "d", "d", gf_type::fermionic, SPIN);
    string_token sti2t(P.speci2t);
    for (int SPIN = varmin; SPIN <= varmax; SPIN += 2)
      loopover(a.opd, a.opd, sti2t, Sym->SpecdensFactorFnc(), Sym->SpecdensCheckSpinFnc(), "i2t", "d", "d", gf_type::fermionic, SPIN);
    // Validate the preparation before the first sweep. Only the DM sweep needs its all-state matrices.
    if (P.tdnrg_local_run()) {
      local.emplace(P, a);
      if (runtype == RUNTYPE::DMNRG && !local->family.empty()) ops.emplace(local->family, local->name);
    }
    // Spectral functions after a quench: the doublet operators are recalculated for TDNRG.
    if (runtype == RUNTYPE::DMNRG && P.tdnrg_measure()) {
      require_spin_suffix("tdnrg_spec", P.tdnrg_spec);
      string_token sttd(P.tdnrg_spec);
      for (int SPIN = varmin; SPIN <= varmax; SPIN += 2)
        for (const auto &name1 : a.opd | ranges::views::keys)
          for (const auto &name2 : a.opd | ranges::views::keys)
            if (sttd.find(spectrum_correlator(name1, name2, SPIN))) {
              ops.insert({"d", name1});
              ops.insert({"d", name2});
            }
    }
    // Spectral functions (quadruplet operators)
    string_token stq(P.specq);
    loopover(a.opq, a.opq, stq, Sym->SpecdensquadFactorFnc(), Sym->TrivialCheckSpinFnc(),  "specq", "q", "q", gf_type::fermionic, 0);
    for (const auto &name : zero_operators)
      std::cout << "WARNING: all matrix elements of the operator " << name << " in data are zero, and so are its spectra and susceptibilities. "
                << "This is correct if it vanishes for these parameters, e.g. self_d for U=0. Otherwise it changes the quantum numbers of symtype="
                << P.symtype.value() << ", or acts on states that are not in the seed." << std::endl;
    if (runtype == RUNTYPE::NRG)
      for (const auto &[param, tokens] : {std::pair{"specs", &sts}, std::pair{"specchit", &stchit}, std::pair{"spect", &stt}, std::pair{"specot", &stot},
                                          std::pair{"specd", &std}, std::pair{"specgt", &stgt}, std::pair{"speci1t", &sti1t}, std::pair{"speci2t", &sti2t},
                                          std::pair{"specq", &stq}})
        for (const auto &name : tokens->not_found())
          std::cout << "WARNING: " << param << ": no operators in data match " << name
                    << "; it is not calculated. Check the names and the type of the operators, and ops in the param file used to generate data." << std::endl;
    ops.report();
  }
};

// Recalculate irreducible matrix elements for Wilson chains.
template<scalar S>
void recalc_irreducible(const Step &step,
                        const DiagInfo<S> &diag,
                        const SubspaceStructure &substruct,
                        Opch<S> &opch,
                        const Symmetry<S> &Sym,
                        MemTime &mt,
                        const Params &P) {
  const auto section_timing = mt.time_it("recalc f");
  if (!P.substeps) {
#if NRG_ENABLE_CUDA
    if (P.mult_backend() == MultBackend::cuda) {
      for (const bool cache_blocks : {true, false}) {
        try {
          CudaRecalcScope<S> scope;
          if (cache_blocks) {
            size_t free_bytes, total_bytes;
            cuda_mult_check(cudaMemGetInfo(&free_bytes, &total_bytes), "cudaMemGetInfo");
            auto remaining = cuda_recalc_f_cache_budget(free_bytes);
            // Post-truncation blocks stay immutable for the lifetime of this scope.
            for (const auto &eig : diag.eigs()) {
              if (!remaining) break;
              for (const auto block : range0(eig.U.size())) remaining -= scope.register_matrix(eig.U.get(block), remaining);
            }
          }
          opch = Sym.recalc_chain_end(step, diag, substruct);
          return;
        } catch (const CudaMultOutOfMemory &e) {
          // The scope and unpublished result have unwound. Don't mask an unrelated CUDA error.
          const auto status = cudaGetLastError();
          if (status != cudaErrorMemoryAllocation) cuda_mult_check(status, "recalc_f OOM recovery");
          std::cerr << "CUDA recalc_f: " << e.what() << "; retrying " << (cache_blocks ? "without cached blocks" : "without the scope") << '\n';
        }
      }
    }
#endif
    opch = Sym.recalc_chain_end(step, diag, substruct);
  } else {
    const auto [N, M] = step.NM();
    for (const auto i: range0(size_t(P.channels)))
      if (i == M) {
        opch[i] = Sym.recalc_irreduc_substeps(step, diag, i);
      } else {
        for (const auto j: range0(size_t(P.perchannel)))
          opch[i][j] = Sym.recalc_doublet(diag, substruct, opch[i][j]);
      }
  }
}

} // namespace

#endif
