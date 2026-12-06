// discarded_weight.hpp - Discarded-weight estimate of the NRG truncation error
//
// A. Weichselbaum, "Discarded weight and entanglement spectra in the numerical renormalization group",
// Phys. Rev. B 84, 125130 (2011), arXiv:1106.0916.
//
// For each shell n, the fully mixed ground-state space of shell n+n0 is traced back over the n0 later shells. The
// resulting reduced density matrix rho^[n;n0] lives in the kept space of shell n. Its eigenvalues rho_r measure how
// important each kept state is for the low-energy physics of the later shells. The weight of the highest-lying kept
// states then estimates the weight that truncation discarded at shell n. See diagnostics/discarded_weight/README.md.

#ifndef _discarded_weight_hpp_
#define _discarded_weight_hpp_

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

#include "dmnrg.hpp"
#include "diag.hpp"
#include "eigen.hpp"
#include "flow.hpp"
#include "invar.hpp"
#include "operators.hpp"
#include "params.hpp"
#include "store.hpp"
#include "symmetry.hpp"
#include "time_mem.hpp"
#include "traits.hpp"

#include <fmt/format.h>

namespace NRG {

// Discarded-weight data for one shell n, computed from rho^[n;n0].
struct DiscardedWeightShell {
  size_t states = 0;            // kept states covered by rho, multiplicity included
  double trace = 0.0;           // Tr rho^[n;n0], multiplicity included (1 up to round-off)
  double Emax = 0.0;            // largest E_r = <r|H_n|r> (rescaled energy above the shell ground state)
  size_t window = 0;            // states with E_r >= (1-chi) Emax, multiplicity included
  double eps_chi = 0.0;         // average rho_r over the window, Eq. (19a)
  double eps_min = 0.0;         // smallest rho_r, Eq. (19b)
};

// Evaluate Eqs. (13), (15) and (19) of Weichselbaum (2011) for a block-diagonal reduced density matrix.
// rho[I] is the per-state block in subspace I (Tr = sum_I mult(I) Tr rho[I] = 1). energies[I][s] is the rescaled energy
// above the shell ground state of the s-th kept state in subspace I. Each block eigenvalue stands for mult(I)
// degenerate states, so the window average and the state counts include the multiplicity; the result therefore does
// not depend on which symmetry labels the states. Eigenvalues are clipped at zero: rho is positive semidefinite, and
// negative values are round-off of order 1e-16. If spectrum is given, the eigenvalues (rho_r, I) are appended to it.
template<scalar S, typename EnergyMap, typename MF>
DiscardedWeightShell evaluate_discarded_weight(const DensMatElements<S> &rho, const EnergyMap &energies, MF mult,
                                               const double chi,
                                               std::vector<std::pair<double, Invar>> *spectrum = nullptr) {
  if (!(chi > 0.0 && chi < 1.0)) throw std::invalid_argument("discarded_weight_chi must lie in (0, 1)");
  struct State { double rho, E; size_t mult; };
  std::vector<State> states;
  for (const auto &[I, m] : rho) {
    const auto dim = size1(m);
    if (dim == 0) continue;
    if (size2(m) != dim) throw std::logic_error("Reduced density matrix block is not square");
    const auto &E = energies.at(I);
    if (E.size() < dim) throw std::logic_error("Missing kept-state energies for the reduced density matrix");
    const auto g = size_t(mult(I));
    auto copy = m;
    RawEigen<S> d;
    // m is kept, so a convergence failure of the divide-and-conquer solver costs no extra memory to recover from.
    try {
      if constexpr (is_complex<S>::value)
        d = diagonalise_zheevd(copy);
      else
        d = diagonalise_dsyevd(copy);
    } catch (const lapack_convergence_error &) {
      copy = m;
      if constexpr (is_complex<S>::value)
        d = diagonalise_zheev(copy);
      else
        d = diagonalise_dsyev(copy);
    }
    for (size_t r = 0; r < dim; r++) {
      double Er = 0.0; // Eq. (15): H_n is diagonal in the kept energy eigenbasis
      for (size_t s = 0; s < dim; s++) Er += std::norm(d.vec(r, s)) * double(E[s]);
      states.push_back({std::max(double(d.val[r]), 0.0), Er, g});
      if (spectrum != nullptr) spectrum->emplace_back(states.back().rho, I);
    }
  }
  DiscardedWeightShell res;
  if (states.empty()) return res;
  res.Emax = std::ranges::max(states, {}, &State::E).E;
  res.eps_min = std::ranges::min(states, {}, &State::rho).rho;
  const auto threshold = (1.0 - chi) * res.Emax;
  double sum = 0.0;
  for (const auto &st : states) {
    res.states += st.mult;
    res.trace += double(st.mult) * st.rho;
    if (st.E >= threshold) {
      res.window += st.mult;
      sum += double(st.mult) * st.rho;
    }
  }
  res.eps_chi = sum / double(res.window);
  return res;
}

// The fully mixed ground-state space of a shell, Eq. (10): states within grouptol (rescaled units) of the shell ground
// state, each with weight 1/g, where g counts the states including multiplicity.
template<scalar S, typename MF>
DensMatElements<S> ground_state_projector(const DiagInfo<S> &diag, MF mult, const double tol, size_t *degeneracy = nullptr) {
  double Emin = std::numeric_limits<double>::infinity();
  for (const auto &[I, eig] : diag)
    if (eig.getnrstored() > 0) Emin = std::min(Emin, double(eig.values.corr(0)));
  if (!std::isfinite(Emin)) throw std::runtime_error("Discarded weight: shell without stored states");
  std::map<Invar, size_t> count;
  size_t g = 0;
  for (const auto &[I, eig] : diag) {
    size_t c = 0;
    while (c < eig.getnrstored() && double(eig.values.corr(c)) - Emin <= tol) c++;
    if (c == 0) continue;
    count[I] = c;
    g += c * size_t(mult(I));
  }
  if (degeneracy != nullptr) *degeneracy = g;
  DensMatElements<S> rho;
  for (const auto &[I, c] : count) {
    auto m = zero_matrix<S>(c);
    for (size_t i = 0; i < c; i++) m(i, i) = S(1.0 / double(g));
    rho[I] = std::move(m);
  }
  return rho;
}

struct DiscardedWeightRow {
  size_t n = 0; // shell index ndx (iteration N = ndx+1 in the log)
  bool truncated = false;
  size_t kept = 0;  // kept states, multiplicity included
  size_t total = 0; // all states before truncation, multiplicity included
  double rank_bound = 0.0; // g d^n0 >= rank of rho^[n;n0] (Schmidt decomposition over the n0 traced-out sites)
  DiscardedWeightShell w;
};

struct DiscardedWeightSummary {
  std::vector<DiscardedWeightRow> rows; // ascending n
  double eps_chi = 0.0;                 // Eq. (21), max over truncated shells of eps_chi
  double eps_min = 0.0;                 // the same for eps_min
  std::optional<size_t> n_chi, n_min;   // shells where the maxima occur
  size_t rank_deficient = 0;            // truncated shells with more kept states than rank_bound
};

inline DiscardedWeightSummary summarize_discarded_weight(std::vector<DiscardedWeightRow> rows) {
  std::ranges::sort(rows, {}, &DiscardedWeightRow::n);
  DiscardedWeightSummary s;
  for (const auto &r : rows) {
    if (!r.truncated) continue; // Eq. (20): no truncation, no discarded weight
    if (double(r.kept) > r.rank_bound) s.rank_deficient++;
    if (!s.n_chi || r.w.eps_chi > s.eps_chi) { s.eps_chi = r.w.eps_chi; s.n_chi = r.n; }
    if (!s.n_min || r.w.eps_min > s.eps_min) { s.eps_min = r.w.eps_min; s.n_min = r.n; }
  }
  s.rows = std::move(rows);
  return s;
}

inline void write_discarded_weight(const DiscardedWeightSummary &s, const Params &P, const std::string &filename) {
  std::ofstream F(filename);
  if (!F) throw std::runtime_error("Can't open " + filename + " for writing");
  F << "# Discarded weight, A. Weichselbaum, Phys. Rev. B 84, 125130 (2011)\n";
  F << fmt::format("# n0={} chi={} grouptol={}\n", size_t(P.discarded_weight_n0), double(P.discarded_weight_chi),
                   double(P.grouptol));
  // N = ndx+1 is the iteration number of the log and of flow.jsonl; omega_N = SCALE(N) is the shell energy scale.
  const auto shell = [](const std::optional<size_t> &n) { return n ? fmt::format("{}", *n + 1) : std::string("-"); };
  F << fmt::format("# eps_D(chi)={:.10e} at N={}\n", s.eps_chi, shell(s.n_chi));
  F << fmt::format("# eps_D(min)={:.10e} at N={}\n", s.eps_min, shell(s.n_min));
  if (s.rank_deficient > 0)
    F << fmt::format("# WARNING: {} truncated shells keep more states than rank_bound; increase discarded_weight_n0\n",
                     s.rank_deficient);
  F << "# N ndx omega_N truncated kept total trace Emax window eps_chi eps_min rank_bound\n";
  for (const auto &r : s.rows)
    F << fmt::format("{} {} {:.10e} {} {} {} {:.15f} {:.10e} {} {:.10e} {:.10e} {:.6g}\n", r.n + 1, r.n, P.SCALE(r.n + 1),
                     int(r.truncated), r.kept, r.total, r.w.trace, r.w.Emax, r.w.window, r.w.eps_chi, r.w.eps_min,
                     r.rank_bound);
  if (!F) throw std::runtime_error("Error writing " + filename);
}

// Entanglement spectrum of one shell (paper Sec. III): entanglement energies xi_r = -ln rho_r of rho^[n;n0] with the
// symmetry labels of the kept states of shell n, in ascending order. Eigenvalues below rel_floor*max(rho_r) are dropped:
// the eigensolver resolves rho_r only to about 1e-16 of the largest eigenvalue.
struct EntanglementLevel { double xi; Invar I; };

inline std::vector<EntanglementLevel> entanglement_levels(const std::vector<std::pair<double, Invar>> &spectrum,
                                                          const double rel_floor = 1e-15) {
  double rmax = 0.0;
  for (const auto &[r, I] : spectrum) rmax = std::max(rmax, r);
  std::vector<EntanglementLevel> levels;
  if (rmax <= 0.0) return levels;
  for (const auto &[r, I] : spectrum)
    if (r > rel_floor * rmax) levels.push_back({-std::log(r), I});
  std::ranges::sort(levels, [](const auto &a, const auto &b) { return std::tie(a.xi, a.I) < std::tie(b.xi, b.I); });
  return levels;
}

// entanglement/flow.json and entanglement/flow.jsonl in the format of the RG flow output (flow.hpp), so that the flow viewer
// shows the entanglement flow. Levels are xi_r - xi_0 with xi_0 = -ln max(rho_r) given as "xi0" in each record.
template<scalar S, typename MF>
void write_entanglement_flow(const std::vector<std::pair<size_t, std::vector<EntanglementLevel>>> &shells,
                             const Symmetry<S> &Sym, MF mult, const Params &P, const std::string &dir = "entanglement") {
  std::filesystem::create_directories(dir);
  {
    std::ofstream H(dir + "/flow.json");
    H << "{\n";
    H << "  \"format\": \"nrgljubljana-flow\",\n";
    H << "  \"format_version\": " << FlowOutput::format_version << ",\n";
    H << "  \"program\": \"nrg\",\n";
    H << "  \"version\": " << flowjson::str(NRG_PROJECT_VERSION) << ",\n";
    H << "  \"quantity\": \"entanglement\",\n";
    H << "  \"description\": "
      << flowjson::str("Entanglement spectra of the reduced density matrices rho^[n;n0] of the discarded-weight sweep "
                       "(A. Weichselbaum, Phys. Rev. B 84, 125130 (2011), Sec. III). Levels are xi_r - xi0 with "
                       "xi_r = -ln rho_r and xi0 = -ln max rho_r; N labels the shell n=ndx of the kept space.")
      << ",\n";
    H << "  \"n0\": " << size_t(P.discarded_weight_n0) << ",\n";
    H << "  \"records\": \"flow.jsonl\",\n";
    H << "  \"symtype\": " << flowjson::str(std::string(P.symtype)) << ",\n";
    H << "  \"channels\": " << P.channels << ",\n";
    H << "  \"coeffactor\": " << P.coeffactor << ",\n";
    H << "  \"substeps\": " << (P.substeps ? "true" : "false") << ",\n";
    H << "  \"Ninit\": " << P.Ninit.value() << ",\n";
    H << "  \"Nmax\": " << P.Nmax << ",\n";
    H << "  \"Lambda\": " << flowjson::num(double(P.Lambda)) << ",\n";
    H << "  \"z\": " << flowjson::num(double(P.z)) << ",\n";
    H << "  \"discretization\": " << flowjson::str(std::string(P.discretization)) << ",\n";
    H << "  \"bandrescale\": " << flowjson::num(double(P.bandrescale)) << ",\n";
    H << "  \"betabar\": " << flowjson::num(double(P.betabar)) << ",\n";
    H << "  \"energy_unit\": \"entanglement\",\n";
    std::vector<std::string> names(Invar::invdim);
    for (const auto &[name, i] : Invar::names) names[static_cast<size_t>(i)] = name;
    H << "  \"quantum_numbers\": [";
    for (size_t i = 0; i < Invar::invdim; i++)
      H << (i ? ", " : "") << "{\"name\": " << flowjson::str(names[i]) << ", \"type\": " << flowjson::str(typestr(Invar::qntype[i])) << "}";
    H << "],\n";
    H << "  \"invar_singlet\": " << flowjson::invar(Sym.invar_singlet()) << ",\n";
    H << "  \"invar_f\": " << flowjson::invar(Sym.invar_f()) << ",\n";
    H << "  \"chain\": {},\n";
    H << "  \"matrix_chain\": false,\n";
    std::ifstream fparam("param");
    std::ostringstream text;
    if (fparam) text << fparam.rdbuf();
    H << "  \"param_file\": " << (fparam ? flowjson::str(text.str()) : "null") << "\n";
    H << "}\n";
    if (!H) throw std::runtime_error("Error writing " + dir + "/flow.json");
  }
  std::ofstream F(dir + "/flow.jsonl");
  const size_t nmax = P.entanglement_flow;
  for (const auto &[n, levels] : shells) {
    size_t len = std::min(levels.size(), nmax);
    while (len > 0 && len < levels.size() && std::abs(levels[len].xi - levels[len - 1].xi) <= 1e-8) len++; // complete clusters
    const double xi0 = levels.empty() ? 0.0 : levels.front().xi;
    size_t states = 0;
    for (const auto &l : levels) states += size_t(mult(l.I));
    const double omega = P.SCALE(n + 1);
    F << "{\"N\": " << n + 1 << ", \"ndx\": " << n << ", \"last\": false, \"omega\": " << flowjson::num(omega)
      << ", \"T\": " << flowjson::num(omega / P.betabar) << ", \"E0\": null, \"xi0\": " << flowjson::num(xi0)
      << ", \"nlevels\": " << levels.size() << ", \"nkept\": " << levels.size() << ", \"nkept_states\": " << states
      << ", \"Ecut\": null, \"Edisc\": null, \"levels\": [";
    for (size_t i = 0; i < len; i++)
      F << (i ? "," : "") << "[" << flowjson::energy(levels[i].xi - xi0) << "," << flowjson::invar(levels[i].I) << ","
        << mult(levels[i].I) << ",1]";
    F << "]}\n";
  }
  if (!F) throw std::runtime_error("Error writing " + dir + "/flow.jsonl");
}

// Compute the discarded weight for shells ndx = first_iteration() ... Nmax-1-n0 from the unitary checkpoints. One backward
// sweep loads every shell once and propagates up to n0 density matrices at the same time with the DM-NRG backward
// update (calc_densitymatrix_iterN), so the cost is about n0 DM-NRG sweeps over the kept spaces.
template<scalar S>
DiscardedWeightSummary calc_discarded_weight(const BackiterStore &store_all, const Symmetry<S> &Sym, MemTime &mt,
                                             const Params &P, const std::string &filename = "discarded_weight.dat") {
  const auto section_timing = mt.time_it("DW");
  const auto mult = Sym.multfnc();
  const size_t n0 = P.discarded_weight_n0;
  const size_t first = P.first_iteration();
  struct Active { size_t target; DensMatElements<S> rho; size_t g; };
  const double site_states = double(P.combs); // states added per iteration (per substep with substeps=true)
  std::vector<Active> active;
  std::vector<DiscardedWeightRow> rows;
  std::vector<std::pair<size_t, std::vector<EntanglementLevel>>> entanglement; // (ndx, spectrum)
  const bool want_entanglement = P.entanglement_flow > 0;
  for (size_t N = P.Nmax - 1;; N--) {
    const DiagInfo<S> diag(N, P);
    for (auto it = active.begin(); it != active.end();) {
      if (it->target != N) { ++it; continue; }
      std::map<Invar, std::vector<double>> energies;
      for (const auto &[I, eig] : diag) {
        const auto kept = store_all[N].contains(I) ? store_all[N].at(I).kept() : 0;
        auto &E = energies[I];
        for (size_t i = 0; i < kept; i++) E.push_back(double(eig.values.corr(i)));
      }
      DiscardedWeightRow row;
      row.n = N;
      for (const auto &[I, sub] : store_all[N]) {
        row.kept += sub.kept() * size_t(mult(I));
        row.total += sub.total() * size_t(mult(I));
      }
      row.truncated = row.kept < row.total;
      row.rank_bound = double(it->g) * std::pow(site_states, double(n0));
      std::vector<std::pair<double, Invar>> spectrum;
      row.w = evaluate_discarded_weight<S>(it->rho, energies, mult, P.discarded_weight_chi,
                                           want_entanglement ? &spectrum : nullptr);
      if (want_entanglement) entanglement.emplace_back(N, entanglement_levels(spectrum));
      rows.push_back(row);
      it = active.erase(it);
    }
    if (N == first) break;
    if (N >= first + n0) {
      size_t g = 0;
      auto rho = ground_state_projector<S>(diag, mult, P.grouptol, &g);
      active.push_back({N - n0, std::move(rho), g});
    }
    for (auto &a : active) a.rho = calc_densitymatrix_iterN(diag, a.rho, N, store_all, Sym, P);
  }
  auto summary = summarize_discarded_weight(std::move(rows));
  if (want_entanglement) {
    std::ranges::sort(entanglement, {}, &std::pair<size_t, std::vector<EntanglementLevel>>::first);
    write_entanglement_flow(entanglement, Sym, mult, P);
    std::cout << "\nEntanglement spectra written to entanglement/flow.json and entanglement/flow.jsonl." << std::endl;
  }
  if (!P.discarded_weight) return summary;
  write_discarded_weight(summary, P, filename);
  if (summary.rank_deficient > 0)
    std::cout << fmt::format("\nWARNING: discarded weight: {} truncated shells keep more states than the rank bound g*d^n0 "
                             "of the reduced density matrix; eps there is unreliable. Increase discarded_weight_n0.\n",
                             summary.rank_deficient);
  if (summary.rows.empty())
    std::cout << fmt::format("\nDiscarded weight: no shell evaluated (Nmax-Ninit={} must exceed discarded_weight_n0={}).\n",
                             P.Nmax - first, n0);
  else if (!summary.n_chi)
    std::cout << "\nDiscarded weight: no truncation in iterations N=" << summary.rows.front().n + 1 << "-"
              << summary.rows.back().n + 1 << ", eps_D=0." << std::endl;
  else
    std::cout << fmt::format("\nDiscarded weight (n0={}, chi={}): eps_D(chi)={:.3e} at N={}, eps_D(min)={:.3e} at N={}\n",
                             n0, double(P.discarded_weight_chi), summary.eps_chi, *summary.n_chi + 1, summary.eps_min,
                             *summary.n_min + 1);
  return summary;
}

} // namespace NRG

#endif
