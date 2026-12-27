/*
 "NRG Ljubljana" - Numerical renormalization group for multiple
 impurities and an arbitrary number of channels

 Copyright (C) 2005-2024 Rok Zitko

   This program is free software; you can redistribute it and/or modify it under the terms of the GNU General Public
   License as published by the Free Software Foundation; either version 3 of the License, or (at your option) any
   later version.

   This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied
   warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
   details.

   You should have received a copy of the GNU General Public License along with this program; if not, write to the
   Free Software Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA

   Contact information:
   Rok Zitko
   F1 - Theoretical physics
   "Jozef Stefan" Institute
   Jamova 39
   SI-1000 Ljubljana
   Slovenia

   rok.zitko@ijs.si
*/

#ifndef _nrg_general_hpp_
#define _nrg_general_hpp_

#include <utility>
#include <functional>
#include <iterator>
#include <algorithm>
#include <complex>
#include <numeric>
#include <limits>
#include <memory>
#include <string>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <iostream>
#include <ostream>
#include <iomanip>
#include <vector>
#include <map>
#include <list>
#include <deque>
#include <set>
#include <stdexcept>

// C headers
#include <cmath>
#include <cfloat>
#include <climits>
#include <cstring>
#include <unistd.h>


// Serialization support (used for storing to files and for MPI)
#include <boost/archive/binary_iarchive.hpp>
#include <boost/archive/binary_oarchive.hpp>

// MPI support
#include <boost/mpi/environment.hpp>
#include <boost/mpi/communicator.hpp>

#include <fmt/format.h>
#include <fmt/color.h>
#include <fmt/ranges.h>

#include <range/v3/all.hpp>

#include "nrg-lib.hpp" // exposed interfaces for wrapping into a library
#include "portabil.hpp"
#include "debug.hpp"
#include "basicio.hpp"
#include "misc.hpp"
#include "openmp.hpp"
#include "mp.hpp"
#include "traits.hpp"
#include "workdir.hpp"
#include "params.hpp"
#include "io.hpp"
#include "time_mem.hpp"
#include "outfield.hpp"
#include "core.hpp"
#include "discarded_weight.hpp"
#include "impurity_entanglement.hpp"
#include "mk_sym.hpp"
#include "numerics.hpp"

namespace NRG {

using namespace std::string_literals;
using namespace fmt::literals;

template <scalar S> class NRG_calculation {
private:
  Params P;
  std::shared_ptr<DiagEngine<S>> eng;
  InputData<S> input;
  std::shared_ptr<Symmetry<S>> Sym;
  Stats<S> stats;
  ThermoStore<S> store;
  BackiterStore store_all;
  std::unique_ptr<ZDerivative<S>> z_derivative;
  MemTime mt; // memory and timing statistics
  const Hooks<S> *hooks;

  void preflight_resume_checkpoints() {
    if (!P.laststored) return;
    for (size_t N = P.first_iteration(); N <= P.laststored.value(); N++)
      DiagInfo<S>().load(N, P, false, &P.checkpoint_generations.at(N));
  }

  void select_diag_engine() {
    if (P.diag_mode == "default") {
      if (eng->nodes() == 1) eng = std::make_shared<DiagSerial<S>>();
      return;
    }
    if (P.diag_mode == "MPI") return;
    if (P.diag_mode == "OpenMP") { // override
#if NRG_ENABLE_APP_OPENMP
      eng = std::make_shared<DiagOpenMP<S>>();
#else
      eng = std::make_shared<DiagSerial<S>>();
#endif
      return;
    }
    if (P.diag_mode == "serial") {
      eng = std::make_shared<DiagSerial<S>>();
      return;
    }
    throw std::invalid_argument(fmt::format("Unsupported diag_mode={}", std::string(P.diag_mode)));
  }

  void prepare_rho(const DiagInfo<S> &diag) {
    Step step{P, RUNTYPE::NRG};
    step.set_last();
    auto rho = init_rho(step, diag, *Sym, P);
    rho.save(step.lastndx(), P, fn_rho);
    calc_densitymatrix(rho, store_all, *Sym, mt, P);
  }

  // Trace the unperturbed ground space back to every shell. Applying A here, at the end of
  // the chain, would lose the components of A|GS> discarded in earlier iterations.
  void prepare_ground_state(const DiagInfo<S> &diag) {
    size_t degeneracy = 0;
    auto rho = ground_state_projector<S>(diag, Sym->multfnc(), P.grouptol, &degeneracy);
    fmt::print("tdnrg ground-state degeneracy: {}\n", degeneracy);
    rho.save(P.Nmax - 1, P, fn_rhoGS);
    calc_densitymatrix(rho, store_all, *Sym, mt, P, fn_rhoGS);
  }

  void prepare_rhoFDM() {
    Step step{P, RUNTYPE::NRG};
    step.set_last();
    calc_ZnD(store, stats, *Sym, P);
    if (P.logletter('w'))
      report_ZnD(stats, P);
    fdm_thermodynamics(store, stats, *Sym, P.T, P.fdm_cutoff);
    auto rhoFDM = init_rho_FDM(step.lastndx(), store, stats, Sym->multfnc(), P.T, P.checkrho);
    rhoFDM.save(step.lastndx(), P, fn_rhoFDM);
    calc_fulldensitymatrix(step, rhoFDM, store, store_all, stats, *Sym, mt, P);
    if (P.tdnrg_initial_run()) export_tdnrg_initial_state();
  }

  // For a later tdnrg=final run: the discarded-state weights of the full density matrix for every shell but the last
  // (the last is rhoFDM itself), and the seed eigenvectors. Unitaries and rhoFDM stay in the checkpoint directory.
  static auto check_tdnrg_seed_vectors() {
    const auto fingerprint = checkpoint_file_fingerprint("data");
    if (read_seed_vectors<S>("seed.vec").data != fingerprint)
      throw std::runtime_error("seed.vec does not belong to the current data file");
    return fingerprint;
  }
  void export_tdnrg_initial_state() {
    for (size_t N = P.first_iteration(); N + 1 < P.Nmax; N++)
      init_rho_FDM(N, store, stats, Sym->multfnc(), P.T, P.checkrho).save(N, P, fn_rhoDD);
    const auto fingerprint = check_tdnrg_seed_vectors();
    std::filesystem::copy_file("seed.vec", P.workdir->get() + "/seed.vec", std::filesystem::copy_options::overwrite_existing);
    write_tdnrg_scales(P.workdir->get() + "/" + fn_tdnrg_scales, P, stats, fingerprint);
  }

  void run_dm_phase(const Operators<S> &operators_seed, const Coef<S> &coef_seed, const DiagInfo<S> &diag_seed) {
    run_phase(RUNTYPE::DMNRG, operators_seed, coef_seed, diag_seed);
  }

  auto run_phase(const RUNTYPE runtype, const Operators<S> &operators_seed, const Coef<S> &coef, const DiagInfo<S> &diag_seed) {
    auto operators = operators_seed;
    auto diag = diag_seed;

    // Per-phase setup.
    auto oprecalc = Oprecalc<S>(runtype, operators, Sym, mt, P);
    if (hooks) {
      for (const auto &[family, name] : hooks->requested) {
        const auto *ops = family == "s" ? &operators.ops : family == "p" ? &operators.opsp : family == "g" ? &operators.opsg :
                          family == "d" ? &operators.opd : family == "t" ? &operators.opt : family == "q" ? &operators.opq :
                          family == "ot" ? &operators.opot : family == "quint" ? &operators.opquint : nullptr;
        if (!ops || !ops->contains(name))
          throw std::invalid_argument("NRG hook requests missing seed operator: " + family + " " + name);
        oprecalc.ops.insert({family, name});
        if (family == "d") operators.doublet_masks.erase(name); // the probe may inspect nominally zero blocks too
      }
    }
    auto output = Output<S>(runtype, operators, stats, P);
    if (runtype == RUNTYPE::DMNRG && P.tdnrg_measure())
      output.tdnrg = std::make_unique<TDNRG<S>>(P, *Sym, operators, oprecalc.local, store, stats);
    if (runtype == RUNTYPE::NRG) output.flow.header(*Sym, coef); // "flow.json"
    if (P.h5raw && P.h5all) {
      diag.h5save(*output.h5raw, std::to_string(P.first_iteration()) + "/eigen/");
      operators.h5save(*output.h5raw, std::to_string(P.first_iteration()));
    }

    // Pre-iteration TD calculation.
    Step step{P, runtype};
    if (step.nrg() && P.calc0)
      docalc0(step, operators, diag, stats, output, oprecalc, *Sym, mt, P);

    // Main iteration loop.
    diag = nrg_loop(step, operators, coef, stats, std::move(diag), output, store, store_all, oprecalc, *Sym, eng.get(), mt, P,
                    z_derivative.get(), hooks);

    // Per-phase finalization.
    color_print(P.pretty_out, fmt::emphasis::bold | fg(fmt::color::red), FMT_STRING("\nTotal energy: {:.18}\n"), stats.total_energy);
    stats.GS_energy = stats.total_energy;
    if (step.nrg()) {
      if (!stats.keep_limited.empty())
        std::cout << fmt::format("WARNING: keep={} limited the number of states at N={}, below the energy cutoff keepenergy={}. Increase keep.\n",
                                 P.keep.value(), fmt::join(stats.keep_limited, ","), P.keepenergy.value());
      if (!stats.floquet_lowest_discarded.empty())
        std::cerr << fmt::format("Warning: the states with the lowest quasienergies were discarded at N={}. custom and the FT and DMNRG spectra "
                                 "contain only the remaining replicas and can change abruptly at these shells.\n",
                                 fmt::join(stats.floquet_lowest_discarded, ","));
      if (P.impurity_entanglement) measure_impurity_entanglement(*input.impurity, diag, operators, Sym->multfnc(), P);
      if (z_derivative) z_derivative->save();
      stats.finish_energy_offsets();
      store.set_shell_offsets(stats.shell_offsets);
      if (P.dumpabsenergies) store.dump_all_absolute_energies();
      if (P.dumpsubspaces) store.dump_subspaces();
      if (P.h5raw) stats.h5save_nrg(*output.h5raw); // saved in raw.h5
      if (P.h5raw && P.h5all)
        store.h5save(*output.h5raw, "store");
    }
    if (step.dmnrg()) {
      if (P.h5raw) stats.h5save_dmnrg(*output.h5raw); // saved in raw-dm.h5
    }
    oprecalc.sl.save();
    output.close();
    stats.td.close();
    stats.td_fdm.close();
    fmt::print("\n** Iteration completed.\n\n");
    return diag;
  }

public:
  NRG_calculation(std::unique_ptr<Workdir> workdir, std::shared_ptr<DiagEngine<S>> _eng, const bool embedded, const Hooks<S> *hooks_ = nullptr) :
    P("param", "param", std::move(workdir), embedded), eng(_eng), input(P, "data"), Sym(input.Sym),
    stats(P, Sym->get_td_fields(), input.GS_energy), store(P.first_iteration(), P.Nlen), store_all(P.first_iteration(), P.Nlen), hooks(hooks_)
  {
    if (P.adaptive_broadening) z_derivative = std::make_unique<ZDerivative<S>>(P, input);
    P.initialize_checkpointing();
    preflight_resume_checkpoints();
    if (P.tdnrg_initial_run() && !P.workdir->persistent())
      throw std::invalid_argument("tdnrg=initial requires a persistent checkpoint directory (nrg --checkpoint-dir DIR).");
    if (P.tdnrg_initial_run() || P.tdnrg_final_run()) check_tdnrg_seed_vectors(); // fail before the NRG sweep
    auto operators_seed = std::move(input.operators);
    auto diag_seed = std::move(input.diag);
    auto coef_seed = std::move(input.coef);

    validate_diagonalisation_routine<S>(P.diag);
    validate_cuda_diagonalisation_request(P.diag);
    validate_cuda_multiplication_request(P.mult);
    std::cout << "[Matrix multiply] Backend: " << std::string(P.mult) << std::endl;
    warn_application_openmp_request(P.diag_mode, P.diagth, std::cout, P.taskth);
    select_diag_engine();

    auto diag = run_phase(RUNTYPE::NRG, operators_seed, coef_seed, diag_seed);
    operators_seed.impurity.clear(); // only the forward sweep needs the private projectors
    if (P.discarded_weight_sweep()) calc_discarded_weight<S>(store_all, *Sym, mt, P);
    if (P.dm) {
      if (P.need_rho()) prepare_rho(diag);
      if (P.tdnrg_local_run() && P.tdnrg_state == "ground") prepare_ground_state(diag);
      if (P.need_rhoFDM()) prepare_rhoFDM();
      run_dm_phase(operators_seed, coef_seed, diag_seed);
    }

    if (hooks && hooks->finish) hooks->finish();
    if (P.done) {
      std::ofstream D("DONE"); // Indicate successful completion by creating a flag file
      if (!D) throw std::runtime_error("Can't create DONE");
      D.close();
      if (!D) throw std::runtime_error("Can't finish writing DONE");
    }
  }
  NRG_calculation(const NRG_calculation &) = delete;
  NRG_calculation(NRG_calculation &&) = delete;
  NRG_calculation & operator=(const NRG_calculation &) = delete;
  NRG_calculation & operator=(const NRG_calculation &&) = delete;
  ~NRG_calculation() {
    if (!P.embedded) mt.report(); // only when running as a stand-alone application
  }
};

} // namespace

#endif
