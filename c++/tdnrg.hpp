// tdnrg.hpp - Time-dependent NRG for a sudden Hamiltonian or local operator quench (docs/docs/tdnrg.md)
//
// F. B. Anders and A. Schiller, PRL 95, 196801 (2005), PRB 74, 245113 (2006); full-density-matrix initial state:
// H. T. M. Nghiem and T. A. Costi, PRB 89, 075118 (2014). The run with the final Hamiltonian (tdnrg=final) evaluates
//
//   O(t) = sum_m sum_{(r,s) not KK} O_rs(m) rho^{i->f}_sr(m) cos[(E_r - E_s) t],
//   rho^{i->f}(m) = S(m) varrho_i(m) S(m)^T + F(m),
//
// during its DM-NRG forward sweep. S(m) is the overlap of the final and initial eigenbases of shell m, varrho_i(m) the
// full density matrix of the initial run on all its states of shell m (kept block from the backward sweep, discarded
// diagonal of shell m), and F(m) the forward-propagated contribution of the discarded initial states of earlier
// shells. For complex calculations the weights are complex and the sine terms are kept as well. With tdnrg_spec, the
// same sweep accumulates the spectral weights of A(omega, t) (TDNRGSpectral). With tdnrg_work, use the overlaps
// before tracing over initial energies to compute the work distribution and Loschmidt echo (TDNRGWork).
// In a single tdnrg=local run the all-state matrix of A replaces S in both terms of the projected density matrix.

#ifndef _tdnrg_hpp_
#define _tdnrg_hpp_

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <limits>
#include <map>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include <fmt/format.h>

#include "traits.hpp"
#include "invar.hpp"
#include "params.hpp"
#include "eigen.hpp"
#include "operators.hpp"
#include "subspaces.hpp"
#include "symmetry.hpp"
#include "step.hpp"
#include "basicio.hpp"
#include "misc.hpp"
#include "spectrum_names.hpp"
#include "dmnrg.hpp"
#include "tdnrg_local.hpp"
#include "tdnrg_work.hpp"

namespace NRG {

inline const auto fn_tdnrg_scales {"tdnrg_scales"s}; // energy scales omega_N of the shells, written by tdnrg=initial

// The shells of the initial and final runs must describe the same energy windows (same Lambda, z, discretization and
// bandrescale), also when the chain coefficients differ (bath quench). Work also needs the seed energy and
// the individual ground-state shifts in physical units, before they are added to the total energy.
template<scalar S>
void write_tdnrg_scales(const std::string &filename, const Params &P, const Stats<S> &stats, const std::uint64_t seed_data) {
  auto F = safe_open(filename);
  F << "# N omega_N ground_energy_increment (seed energy at Ninit) of the tdnrg=initial run\n";
  F << "# seed-data-fingerprint " << seed_data << ' ' << P.checkpoint_data_fingerprint << ' ' << P.checkpoint_param_fingerprint << '\n';
  for (size_t N = 0; N <= P.Nmax; N++) {
    const auto shift = N < P.first_iteration() ? 0. : N == P.first_iteration() ? stats.seed_energy : stats.abs_Egs[N - 1];
    F << fmt::format("{} {:.17e} {:.17e}\n", N, P.SCALE(static_cast<int>(N)), shift);
  }
  safe_close(F, filename);
}

inline std::vector<double> check_tdnrg_scales(const std::string &filename, const Params &P,
                                              const ForeignCheckpoint &initial, const std::uint64_t seed_data) {
  std::ifstream F(filename);
  if (!F) throw std::runtime_error(fmt::format("Can't open {}: rerun the tdnrg=initial calculation", filename));
  std::vector<double> shifts;
  size_t count = 0;
  bool identified_seed = false;
  for (std::string line; std::getline(F, line);) {
    if (line.starts_with("# seed-data-fingerprint ")) {
      std::istringstream in(line.substr(std::string_view("# seed-data-fingerprint ").size()));
      std::uint64_t seed, data, param;
      if (identified_seed || !(in >> seed >> data >> param) || seed != seed_data ||
          data != initial.data_fingerprint || param != initial.param_fingerprint)
        throw std::runtime_error("Initial seed.vec does not belong to the initial TDNRG checkpoint");
      identified_seed = true;
    }
    if (line.empty() || line[0] == '#') continue;
    std::istringstream in(line);
    size_t N = 0;
    double scale = 0;
    if (!(in >> N >> scale) || N > P.Nmax) throw std::runtime_error(fmt::format("Malformed {}", filename));
    const auto own = P.SCALE(static_cast<int>(N));
    if (std::abs(scale - own) > 1e-12 * std::abs(own))
      throw std::runtime_error(fmt::format("The energy scale of shell {} is {} in the initial run and {} in the final run: both runs "
                                           "need the same Lambda, z, discretization and bandrescale", N, scale, own));
    if (P.tdnrg_work) {
      double shift;
      if (N != count || !(in >> shift) || !std::isfinite(shift))
        throw std::runtime_error(fmt::format("TDNRG work needs the ground-state shifts in {}: rerun the tdnrg=initial calculation", filename));
      shifts.push_back(shift);
    }
    count++;
  }
  if (count != P.Nmax + 1) throw std::runtime_error(fmt::format("{} does not list all shells of the final run", filename));
  // Old scalar checkpoints record the data fingerprint directly. For a combined
  // fingerprint (matrix chain or derivative sidecar), replay the initial run to export the seed identity.
  if (!identified_seed && seed_data != initial.data_fingerprint)
    throw std::runtime_error("Initial seed.vec does not belong to the initial TDNRG checkpoint; replay tdnrg=initial if using an older sidecar checkpoint");
  return shifts;
}

// Seed eigenvectors written by instantiate --seed-vectors or by nrginit++ (tdnrg=initial or final): one eigenvector per row, in
// the order of the data file, in the basis states of the subspace. A line "values complex" after the subspace count
// marks complex entries, written as real and imaginary parts.
template<scalar S = double>
struct SeedVectors {
  std::uint64_t basis = 0;
  std::uint64_t data = 0;
  std::map<Invar, Matrix_traits<S>> vectors;
};

template<scalar S = double>
SeedVectors<S> read_seed_vectors(const std::string &filename) {
  std::ifstream F(filename);
  if (!F) throw std::runtime_error(fmt::format("Can't open {} (write it with nrginit++ and tdnrg set, or with instantiate --seed-vectors)", filename));
  std::vector<std::string> lines;
  for (std::string line; std::getline(F, line);)
    if (!line.empty() && line[0] != '#') lines.push_back(line);
  const auto keyword = [&](const size_t i, const std::string &key) {
    std::istringstream in(i < lines.size() ? lines[i] : "");
    std::string k;
    std::uint64_t value = 0;
    if (!(in >> k >> value) || k != key) throw std::runtime_error(fmt::format("Malformed {}: expected '{}'", filename, key));
    return value;
  };
  SeedVectors<S> seed;
  seed.basis = keyword(0, "basis");
  seed.data = keyword(1, "data");
  const auto nsubs = keyword(2, "subspaces");
  size_t pos = 3;
  const bool complex_values = pos < lines.size() && lines[pos] == "values complex";
  if (complex_values) {
    if constexpr (!is_complex<S>::value) throw std::runtime_error(fmt::format("{} has complex seed eigenvectors: a complex calculation is required", filename));
    pos++;
  }
  for (size_t k = 0; k < nsubs; k++) {
    if (pos + 2 >= lines.size()) throw std::runtime_error(fmt::format("Truncated {}", filename));
    std::istringstream qn(lines[pos]);
    const auto I = read_one<Invar>(qn);
    const auto dim = std::stoul(lines[pos + 1]); // basis states
    std::istringstream energies(lines[pos + 2]);
    size_t nvec = 0;
    for (double e; energies >> e;) nvec++;      // eigenvectors (fewer than dim when nrginit++ BASISRULE projects the seed)
    if (nvec == 0 || nvec > dim) throw std::runtime_error(fmt::format("Malformed eigenvalues of subspace {} in {}", I.str(), filename));
    pos += 3; // quantum numbers, dimension, eigenvalues
    Matrix_traits<S> V(nvec, dim);
    for (size_t r = 0; r < nvec; r++, pos++) {
      if (pos >= lines.size()) throw std::runtime_error(fmt::format("Truncated {}", filename));
      std::istringstream row(lines[pos]);
      for (size_t c = 0; c < dim; c++) {
        double re = 0, im = 0;
        if (!(row >> re) || (complex_values && !(row >> im)))
          throw std::runtime_error(fmt::format("Malformed eigenvector row in {}", filename));
        if constexpr (is_complex<S>::value) V(r, c) = S(re, im); else V(r, c) = re;
      }
    }
    if (!seed.vectors.emplace(I, std::move(V)).second) throw std::runtime_error(fmt::format("Duplicate subspace in {}", filename));
  }
  return seed;
}

template<scalar S = double>
using OverlapBlocks = std::map<Invar, Matrix_traits<S>>;

// One step of the overlap recursion S(m) = sum_i U_f(i) S^{KK}(m-1)[anc_i] U_i(i)^dagger (rows of U: <r|basis>). prev holds, for each subspace of
// shell m-1, the overlap between the kept final (rows) and kept initial (columns) states, i.e. the states from which
// shell m is built. The result has a row for every final and a column for every initial state of shell m.
template<scalar S, typename Ancestor>
OverlapBlocks<S> propagate_overlap(const OverlapBlocks<S> &prev, const DiagInfo<S> &diag_f, const DiagInfo<S> &diag_i,
                                   const size_t ncombs, Ancestor ancestor) {
  OverlapBlocks<S> result;
  for (const auto &[I, eig_f] : diag_f) {
    const auto it_i = diag_i.find(I);
    if (it_i == diag_i.end()) continue;
    const auto &eig_i = it_i->second;
    Matrix_traits<S> Sm = Matrix_traits<S>::Zero(eig_f.getnrstored(), eig_i.getnrstored());
    for (size_t i = 0; i < ncombs; i++) {
      if (i >= eig_f.U.size() || i >= eig_i.U.size()) break;
      const auto &Uf = eig_f.U.get(i);
      const auto &Ui = eig_i.U.get(i);
      if (Uf.size() == 0 || Ui.size() == 0) continue;
      const auto p = prev.find(ancestor(I, i));
      if (p == prev.end()) continue;
      if (p->second.rows() != Uf.cols() || p->second.cols() != Ui.cols())
        throw std::runtime_error(fmt::format("TDNRG overlap: dimension mismatch in subspace {} block {}", I.str(), i));
      Sm.noalias() += Uf * p->second * Ui.adjoint();
    }
    result.emplace(I, std::move(Sm));
  }
  return result;
}

// Frequency-binned weights of O(t) = sum [w cos(omega t) + v sin(omega t)], omega >= 0. A term c cos(omega t) + d
// sin(omega t) with omega of either sign is stored at |omega| with w = c and v = sign(omega) d; v vanishes in real
// calculations. The bins are logarithmic in |omega|; each keeps the sums of the weights, and the representative frequency
// is the mean of |omega| weighted by |w| + |v|. The weights have both signs, so a mean weighted by w itself could lie
// outside the bin (even below zero) when they nearly cancel. Pairs with |omega| below zero_tol (degenerate or equal
// states) give the static part.
class TDNRGSpectrum {
 private:
   struct Bin {
     double w = 0;     // sum of the cosine weights
     double v = 0;     // sum of the sine weights
     double aw = 0;    // sum of |w| + |v|
     double awo = 0;   // sum of (|w| + |v|) |omega|
   };
   std::map<long, Bin> bins;
   double zero = 0;
   double per_decade;
   [[nodiscard]] double frequency(const long k, const Bin &b) const {
     return b.aw > 0 ? b.awo / b.aw : std::pow(10.0, (static_cast<double>(k) + 0.5) / per_decade);
   }
 public:
   explicit TDNRGSpectrum(const double per_decade_) : per_decade(per_decade_) {}
   // Adds c cos(omega t) + d sin(omega t).
   void add(const double omega, const double c, const double d, const double zero_tol) {
     const auto x = std::abs(omega);
     if (x <= zero_tol) { zero += c; return; }
     const auto k = static_cast<long>(std::floor(std::log10(x) * per_decade));
     auto &b = bins[k];
     const auto v = omega < 0 ? -d : d;
     b.w += c;
     b.v += v;
     b.aw += std::abs(c) + std::abs(v);
     b.awo += (std::abs(c) + std::abs(v)) * x;
   }
   void add(const double omega, const double w, const double zero_tol) { add(omega, w, 0.0, zero_tol); }
   [[nodiscard]] double static_part() const { return zero; }
   [[nodiscard]] double total() const {
     double sum = zero;
     for (const auto &b : bins) sum += b.second.w;
     return sum;
   }
   [[nodiscard]] double at(const double t) const {
     double sum = zero;
     for (const auto &[k, b] : bins) {
       const auto y = frequency(k, b) * t;
       sum += b.w * std::cos(y) + b.v * std::sin(y);
     }
     return sum;
   }
   // Rows |omega| w v; the first row is the static part.
   void write_bins(std::ostream &F) const {
     F << fmt::format("{:.10e} {:.16e} {:.16e}\n", 0.0, zero, 0.0);
     for (const auto &[k, b] : bins) F << fmt::format("{:.10e} {:.16e} {:.16e}\n", frequency(k, b), b.w, b.v);
   }
};

// TDNRG weights kept separately for each shell m, with the energy scale omega_m of the shell, so that the terms of
// shell m can be damped by exp(-alpha omega_m t) [Anders and Schiller, PRB 74, 245113 (2006), Eq. (42)]. The static
// part (zero frequency) is not damped.
class TDNRGShellSpectra {
 private:
   double per_decade;
   std::map<size_t, std::pair<double, TDNRGSpectrum>> shells; // N -> (omega_N, weights)
 public:
   explicit TDNRGShellSpectra(const double per_decade_) : per_decade(per_decade_) {}
   void add(const size_t N, const double scale, const double omega, const double c, const double d, const double zero_tol) {
     auto it = shells.find(N);
     if (it == shells.end()) it = shells.emplace(N, std::make_pair(scale, TDNRGSpectrum(per_decade))).first;
     it->second.second.add(omega, c, d, zero_tol);
   }
   void add(const size_t N, const double scale, const double omega, const double w, const double zero_tol) { add(N, scale, omega, w, 0.0, zero_tol); }
   [[nodiscard]] double static_part() const {
     double sum = 0;
     for (const auto &sh : shells) sum += sh.second.second.static_part();
     return sum;
   }
   [[nodiscard]] double total() const {
     double sum = 0;
     for (const auto &sh : shells) sum += sh.second.second.total();
     return sum;
   }
   [[nodiscard]] double at(const double t, const double alpha = 0.0) const {
     double sum = 0;
     for (const auto &[N, sh] : shells) {
       const auto &[scale, spec] = sh;
       sum += spec.static_part() + std::exp(-alpha * scale * t) * (spec.at(t) - spec.static_part());
     }
     return sum;
   }
   // Rows |omega| weight omega_m sine_weight; the first row is the static part (omega = 0, not damped, omega_m = 0).
   void write_bins(std::ostream &F) const {
     F << fmt::format("{:.10e} {:.16e} {:.10e} {:.16e}\n", 0.0, static_part(), 0.0, 0.0);
     for (const auto &[N, sh] : shells) {
       std::ostringstream S;
       sh.second.write_bins(S);
       std::istringstream in(S.str());
       std::string line;
       std::getline(in, line); // the static part of the shell, included in the first row
       while (std::getline(in, line)) {
         std::istringstream row(line);
         std::string omega, w, v;
         row >> omega >> w >> v;
         F << omega << ' ' << w << fmt::format(" {:.10e} ", sh.first) << v << '\n';
       }
     }
   }
};

// Weights of the spectral function after the quench, binned in the excitation energy x and the frequency Omega of the
// time dependence. A term W exp(-i Omega t) / (omega - x + i eta) of the retarded Green function G(omega, t) contributes
//
//   A(omega, t) = Re[W e^{-i Omega t}] delta(omega - x) - Im[W e^{-i Omega t}] P/(pi (omega - x)),
//
// stored at (x, |Omega|) as four real sums: with sigma = sign(Omega),
//   a(t) = ac cos(|Omega| t) + as sin(|Omega| t),  ac = sum Re W,  as = sum sigma Im W,
//   b(t) = bs sin(|Omega| t) + bc cos(|Omega| t),  bs = sum sigma Re W, bc = -sum Im W,
// and A(omega, t) = sum_cells [a(t) delta(omega - x) + b(t) P/(pi (omega - x))]. Both axes are logarithmic (per_decade
// bins per decade, x of both signs); |x| or |Omega| below zero_tol go to the zero bin of that axis. The representative x
// and |Omega| of a cell are the means weighted by |W|; the zero bins are at exactly zero.
class TDNRGSpectral {
 private:
   struct Cell {
     double ac = 0, as = 0, bs = 0, bc = 0;
     double aw = 0, awx = 0, awo = 0; // sum |W|, sum |W| x, sum |W| |Omega|
   };
   std::unordered_map<std::uint64_t, Cell> cells;
   double per_decade;
   static constexpr std::int64_t offset = std::int64_t{1} << 30; // positive for |e| > 1e-1000 at 1e6 bins per decade
 public:
   explicit TDNRGSpectral(const double per_decade_) : per_decade(per_decade_) {}
   // Bin index of an energy: 0 for |e| <= zero_tol, otherwise sign(e) (offset + floor(log10|e| per_decade)).
   [[nodiscard]] std::int64_t index(const double e, const double zero_tol) const {
     const auto a = std::abs(e);
     if (a <= zero_tol) return 0;
     const auto k = offset + static_cast<std::int64_t>(std::floor(std::log10(a) * per_decade));
     return e < 0 ? -k : k;
   }
   // Adds W exp(-i Omega t) / (omega - x + i eta); ix = index(x), io = index(Omega).
   void add(const std::int64_t ix, const std::int64_t io, const double x, const double Omega, const std::complex<double> W) {
     const auto key = (static_cast<std::uint64_t>(static_cast<std::uint32_t>(static_cast<std::int32_t>(ix))) << 32) |
                      static_cast<std::uint32_t>(io < 0 ? -io : io);
     auto &c = cells[key];
     const double sigma = io > 0 ? 1.0 : io < 0 ? -1.0 : 0.0;
     c.ac += W.real();
     c.as += sigma * W.imag();
     c.bs += sigma * W.real();
     c.bc -= W.imag();
     const auto aw = std::abs(W);
     c.aw += aw;
     c.awx += ix == 0 ? 0.0 : aw * x; // the zero bins are at exactly zero
     c.awo += io == 0 ? 0.0 : aw * std::abs(Omega);
   }
   void add(const double x, const double Omega, const std::complex<double> W, const double zero_tol) {
     add(index(x, zero_tol), index(Omega, zero_tol), x, Omega, W);
   }
   [[nodiscard]] size_t size() const { return cells.size(); }
   // Integral of A(omega, t) over omega: sum a(t) (the principal-value part integrates to zero).
   [[nodiscard]] double weight(const double t) const {
     double sum = 0;
     for (const auto &[key, c] : cells) {
       const auto o = c.aw > 0 ? c.awo / c.aw : 0.0;
       sum += c.ac * std::cos(o * t) + c.as * std::sin(o * t);
     }
     return sum;
   }
   // Rows x |Omega| ac as bs bc, ordered by x and |Omega|.
   void write(std::ostream &F) const {
     std::vector<std::array<double, 6>> rows;
     rows.reserve(cells.size());
     for (const auto &[key, c] : cells) {
       if (c.ac == 0 && c.as == 0 && c.bs == 0 && c.bc == 0) continue;
       const auto x = c.aw > 0 ? c.awx / c.aw : 0.0;
       const auto o = c.aw > 0 ? c.awo / c.aw : 0.0;
       rows.push_back({x, o, c.ac, c.as, c.bs, c.bc});
     }
     std::sort(rows.begin(), rows.end());
     for (const auto &r : rows) F << fmt::format("{:.10e} {:.10e} {:.16e} {:.16e} {:.16e} {:.16e}\n", r[0], r[1], r[2], r[3], r[4], r[5]);
   }
};

template<scalar S>
class TDNRG {
 private:
   using Matrix = Matrix_traits<S>;
   const Params &P;
   const Symmetry<S> &Sym;
   const std::optional<TDNRGLocalOp> local;
   const ThermoStore<S> &store;
   const Stats<S> &stats;
   double preparation_weight = 1.0; // p_A = <A^dagger A>, one normalization for the entire chain
   ForeignCheckpoint initial;
   OverlapBlocks<S> overlap;  // kept-kept overlap of the previous shell (at the start: the seed overlap)
   MatrixElements<S> forward; // F^{KK}(m-1) + X(m-1) on the kept final states of the previous shell
   std::map<std::string, TDNRGShellSpectra> spectra;
   std::map<std::string, TDNRGShellSpectra> spectra_kd; // the part from pairs with one kept and one discarded state
   double trace = 0;          // sum_m tr rho^{i->f}(m) over the discarded final states: must be 1
   std::ofstream shells;      // per-shell trace contributions
   struct SpectralRequest {    // spectral function of the doublet operators op1, op2 (tdnrg_spec), spin component
     std::string name, op1, op2;
     int spin;
     TDNRGSpectral weights;
   };
   std::vector<SpectralRequest> spectral;
   std::optional<TDNRGWork<S>> work;

   static Matrix seed_overlap(const Matrix &Vf, const Matrix &Vi) { return Vf * Vi.adjoint(); }

   void initialize_overlap() {
     initial.dir = P.tdnrg_initial;
     const auto own = read_seed_vectors<S>("seed.vec");
     if (own.data != checkpoint_file_fingerprint("data"))
       throw std::runtime_error("seed.vec does not belong to the current data file");
     const auto other = read_seed_vectors<S>(initial.dir + "/seed.vec");
     DiagInfo<S>().load_foreign(P.first_iteration(), P, initial); // identify the checkpoint for all TDNRG observables
     const auto shifts = check_tdnrg_scales(initial.dir + "/" + fn_tdnrg_scales, P, initial, other.data);
     if (own.basis != other.basis)
       throw std::runtime_error("The seeds of the initial and final runs use different bases (prepare both with nrginit++ and the same model, "
                                "or instantiate both from one template).");
     for (const auto &[I, Vf] : own.vectors) {
       const auto it = other.vectors.find(I);
       if (it == other.vectors.end() || it->second.rows() != Vf.rows() || it->second.cols() != Vf.cols())
         throw std::runtime_error(fmt::format("Seed subspace {} differs between the initial and final runs", I.str()));
       overlap.emplace(I, seed_overlap(Vf, it->second));
     }
     if (own.vectors.size() != other.vectors.size())
       throw std::runtime_error("The initial and final runs have different seed subspaces");
     if (P.tdnrg_work) {
       if (spectra.contains("work") || spectra.contains("echo"))
         throw std::invalid_argument("tdnrg_work: operator name 'work' or 'echo' conflicts with a TDNRG output file");
       work.emplace(P, Sym, initial, shifts, stats);
     }
   }

   // Earlier discarded shells: propagate F^KK + X and keep F^KK for the next step.
   DensMatElements<S> propagate_forward(const DiagInfo<S> &diag, const SubspaceStructure &substruct) {
     DensMatElements<S> rho;
     if (forward.empty()) return rho;
     auto F = Sym.recalc_singlet(diag, substruct, forward, 1);
     forward.clear();
     for (auto &[pair, m] : F) {
       m /= double(Sym.nr_combs());
       const auto k = diag.at(pair.first).Krange().size();
       if (k) forward[pair] = m.topLeftCorner(k, k);
       rho.emplace(pair.first, std::move(m));
     }
     return rho;
   }

   void normalize_local(const Step &step, DensMatElements<S> &rho, const double operator_norm_sq) {
     if (step.first()) {
       // Before any truncation the full shell trace includes every final discard shell.
       // The sum of the normalized DD traces is an independent completeness check.
       preparation_weight = rho.trace(Sym.multfnc());
       // An exactly forbidden transition can acquire roundoff-sized amplitudes on diagonalization.
       // Compare squared norms so that rescaling A does not change the test.
       constexpr double eps = std::numeric_limits<double>::epsilon();
       if (!(preparation_weight > eps * eps * operator_norm_sq) || !std::isfinite(preparation_weight))
         throw std::runtime_error(fmt::format("tdnrg_apply={}: zero or invalid preparation weight p_A={}", P.tdnrg_apply.value(), preparation_weight));
       const auto info = fmt::format("tdnrg_state={} tdnrg_apply={} p_A={:.16e}", P.tdnrg_state.value(), P.tdnrg_apply.value(), preparation_weight);
       fmt::print("tdnrg local: {}\n", info);
       shells << "# " << info << '\n';
     }
     // Keep forward unnormalized; only the matrix entering the observables is divided by p_A.
     for (auto &m : rho | ranges::views::values) m /= preparation_weight;
   }

   DensMatElements<S> projected_density(const Step &step, const DiagInfo<S> &diag, const SubspaceStructure &substruct,
                                        const Operators<S> &operators, const DensMatElements<S> &rhoFDM) {
     const auto N = step.ndx();
     auto rho = propagate_forward(diag, substruct);
     const bool thermal = P.tdnrg_local_thermal();
     DensMatElements<S> source;
     if (!local) source.load_foreign(N, P, fn_rhoFDM, initial);
     else if (!thermal) source.load(N, P, fn_rhoGS, P.remove_consumed_files());
     const auto &R = thermal ? rhoFDM : source;
     DensMatDiagonal Pd;
     double operator_norm_sq = 0;
     // M has all outgoing rows and incoming columns. For an overlap J == I; for an insertion
     // J and I can differ. At the final shell R includes all the weight, also for a compact
     // ground-state projector which contains only the lowest columns in each occupied sector.
     const auto project = [&](const Invar &J, const Invar &I, const Matrix &M) {
       if (local && step.first()) operator_norm_sq += Sym.mult(J) * M.squaredNorm();
       const auto r = R.find(I);
       const long nr = r == R.end() ? 0 : r->second.rows();
       const auto p = Pd.find(I);
       if (!nr && p == Pd.end()) return;
       auto &block = rho[J];
       if (!block.size()) block = Matrix::Zero(M.rows(), M.rows());
       if (nr) block.noalias() += M.leftCols(nr) * r->second * M.leftCols(nr).adjoint();
       if (p != Pd.end() && M.cols() > nr) {
         const auto nd = M.cols() - nr;
         const auto MD = M.rightCols(nd);
         Matrix weighted = MD;
         for (long c = 0; c < nd; c++) weighted.col(c) *= p->second[nr + c];
         block.noalias() += weighted * MD.adjoint();
         // Only the discarded source, not M R M^dagger, feeds later shells.
         if (const auto k = diag.at(J).Krange().size()) {
           auto &next = forward[{J, J}];
           if (!next.size()) next = Matrix::Zero(k, k);
           next.noalias() += weighted.topRows(k) * MD.topRows(k).adjoint();
         }
       }
     };

     if (local) {
       if (thermal && !step.last()) Pd = init_rho_FDM_diagonal(N, store, stats, Sym.multfnc(), P.T, P.checkrho);
       local->for_each_block(diag, operators, Sym, project);
       normalize_local(step, rho, operator_norm_sq);
     } else {
       DiagInfo<S> diag_i;
       diag_i.load_foreign(N, P, initial);
       const auto S_m = propagate_overlap(overlap, diag, diag_i, Sym.nr_combs(), [this](const Invar &I, const size_t i) { return Sym.ancestor(I, i); });
       DensMatElements<S> discarded;
       if (!step.last()) {
         discarded.load_foreign(N, P, fn_rhoDD, initial);
         for (const auto &[I, m] : discarded) {
           auto &weights = Pd[I];
           for (long i = 0; i < m.rows(); i++) weights.push_back(std::real(m(i, i)));
         }
       }
       if (work) work->measure(N, diag, diag_i, S_m, step.last() ? R : discarded);
       overlap.clear();
       for (const auto &[I, M] : S_m) {
         project(I, I, M);
         if (!step.last()) overlap.emplace(I, M.topLeftCorner(diag.at(I).getnrkept(), diag_i.at(I).getnrkept()));
       }
     }
     return rho;
   }

 public:
   TDNRG(const Params &P_, const Symmetry<S> &Sym_, const Operators<S> &operators, const std::optional<TDNRGLocalOp> &local_,
         const ThermoStore<S> &store_, const Stats<S> &stats_) : P(P_), Sym(Sym_), local(local_), store(store_), stats(stats_) {
     for (const auto &name : operators.ops | ranges::views::keys) {
       spectra.emplace(name, TDNRGShellSpectra(P.tdnrg_bins));
       spectra_kd.emplace(name, TDNRGShellSpectra(P.tdnrg_bins));
     }
     const string_token tokens(P.tdnrg_spec);
     const auto spin_max = Sym.isfield() ? 1 : 0;
     for (int spin = -spin_max; spin <= spin_max; spin += 2)
       for (const auto &name1 : operators.opd | ranges::views::keys)
         for (const auto &name2 : operators.opd | ranges::views::keys)
           if (const auto name = spectrum_correlator(name1, name2, spin); tokens.find(name))
             spectral.push_back({name, name1, name2, spin, TDNRGSpectral(P.tdnrg_spec_bins)});
     std::istringstream requested(P.tdnrg_spec.value());
     for (std::string name; requested >> name;)
       if (std::none_of(spectral.begin(), spectral.end(), [&name](const auto &r) { return r.name == name; }))
         throw std::invalid_argument(fmt::format("tdnrg_spec: {} is not a correlator of the doublet operators", name));
     if (!local) initialize_overlap();
     shells = safe_open("tdnrg_shells.dat");
     shells << "# N omega_N trace_contribution\n";
   }

   // Called in the DM-NRG sweep after the operators of shell step.ndx() are recalculated with all states.
   void measure(const Step &step, const DiagInfo<S> &diag, const SubspaceStructure &substruct, const Operators<S> &operators,
                const DensMatElements<S> &rhoFDM) {
     {
       const auto N = step.ndx();
       const auto scale = step.energyscale();
       const auto zero_tol = 1e-10 * scale;
       const auto rho_all = projected_density(step, diag, substruct, operators, rhoFDM);
       double shell_trace = 0;
       for (const auto &[I, rho] : rho_all) {
         const auto &eig = diag.at(I);
         const auto n_f = eig.getnrstored();
         if (n_f == 0) continue;
         const auto boundary = static_cast<long>(eig.Krange().size()); // kept states excluded from the sum (none at the last shell)
         const double mult = Sym.mult(I);
         for (long r = boundary; r < static_cast<long>(n_f); r++) shell_trace += mult * std::real(rho(r, r));
         for (const auto &[name, op] : operators.ops) {
           const auto o_it = op.find(Twoinvar(I, I));
           if (o_it == op.end()) continue;
           const auto &O = o_it->second;
           if (O.rows() != static_cast<long>(n_f) || O.cols() != static_cast<long>(n_f))
             throw std::runtime_error(fmt::format("TDNRG: operator {} is not available for all states of subspace {}", name, I.str()));
           auto &spec = spectra.at(name);
           auto &spec_kd = spectra_kd.at(name);
           for (long r = 0; r < static_cast<long>(n_f); r++)
             for (long s = 0; s < static_cast<long>(n_f); s++) {
               if (r < boundary && s < boundary) continue;
               // O_rs rho_sr exp(i omega t) with omega = E_r - E_s: real part w cos - imaginary part w sin.
               const S w = mult * O(r, s) * rho(s, r);
               if (w == S(0)) continue;
               const auto omega = eig.values.abs_zero(r) - eig.values.abs_zero(s);
               const auto c = std::real(w), d = -std::imag(w);
               spec.add(N, scale, omega, c, d, zero_tol);
               if (r < boundary || s < boundary) spec_kd.add(N, scale, omega, c, d, zero_tol);
             }
         }
       }
       for (auto &req : spectral) accumulate_spectral(req, step, diag, operators, rho_all);
       trace += shell_trace;
       shells << fmt::format("{} {:.10e} {:.16e}\n", N, scale, shell_trace);
       if (step.last()) write();
     }
   }

   // Retarded Green function at the reference time t = t2 > 0 [Nghiem and Costi, PRL 119, 156601 (2017); Nghiem, Dang
   // and Costi, PRB 101, 115117 (2020), Eq. (20)], with op = d^dag of the doublet list (matrix elements <j|op|i>, j in Ij):
   //   G(omega, t) = sum_m sum_{(a,b,c) not KKK} rho_ca e^{-i(E_c - E_a)t} [ <a|op1^dag|b><b|op2|c> / (omega - (E_b - E_a) + i eta)
   //                                                                       + <a|op2|b><b|op1^dag|c> / (omega - (E_c - E_b) + i eta) ].
   // In the first term a, c lie in Ii and b in Ij; in the second a, c lie in Ij and b in Ii. The factor of the symmetry
   // type is that of the equilibrium spectral functions (BaseSpectrum::calc).
   void accumulate_spectral(SpectralRequest &req, const Step &step, const DiagInfo<S> &diag, const Operators<S> &operators,
                            const std::map<Invar, Matrix> &rho_all) {
     const auto &op1 = operators.opd.at(req.op1);
     const auto &op2 = operators.opd.at(req.op2);
     const auto ff = Sym.SpecdensFactorFnc();
     const auto cf = Sym.SpecdensCheckSpinFnc();
     const auto zero_tol = 1e-10 * step.energyscale();
     auto &spec = req.weights;
     for (const auto &entry : op1) {
       // Named references, not structured bindings: clang < 16 cannot capture a binding in the lambda below.
       const auto &II = entry.first;
       const auto &m1 = entry.second;
       const auto &[Ij, Ii] = II;
       const auto m2_it = op2.find(II);
       if (m2_it == op2.end() || !cf(Ij, Ii, req.spin)) continue;
       const auto &m2 = m2_it->second;
       const auto di = diag.find(Ii), dj = diag.find(Ij);
       if (di == diag.end() || dj == diag.end()) continue;
       const auto &ei = di->second, &ej = dj->second;
       const long ni = ei.getnrstored(), nj = ej.getnrstored();
       if (m1.rows() != nj || m1.cols() != ni || m2.rows() != nj || m2.cols() != ni)
         throw std::runtime_error(fmt::format("TDNRG: operator {} or {} is not available for all states of {} and {}",
                                              req.op1, req.op2, Ii.str(), Ij.str()));
       const double factor = ff(Ii, Ij);
       const long ki = ei.Krange().size(), kj = ej.Krange().size();
       std::vector<double> Ei(ni), Ej(nj);
       for (long k = 0; k < ni; k++) Ei[k] = ei.values.abs_zero(k);
       for (long k = 0; k < nj; k++) Ej[k] = ej.values.abs_zero(k);
       // rho on the subspace (nA states, kA kept); the intermediate subspace (nB, kB); M1(b,a) = <b|op1|a>, M2(b,c) = <b|op2|c>.
       const auto add_term = [&](const Matrix &rho, const std::vector<double> &EA, const std::vector<double> &EB, const long kA,
                                 const long kB, const bool first) {
         const long nA = EA.size(), nB = EB.size();
         std::vector<std::int64_t> io(nA * nA), ix(nA * nB);
         for (long a = 0; a < nA; a++) {
           for (long c = 0; c < nA; c++) io[a * nA + c] = spec.index(EA[c] - EA[a], zero_tol);
           for (long b = 0; b < nB; b++) ix[a * nB + b] = spec.index(first ? EB[b] - EA[a] : EA[a] - EB[b], zero_tol);
         }
         for (long a = 0; a < nA; a++)
           for (long c = 0; c < nA; c++) {
             const std::complex<double> r = factor * rho(c, a);
             if (r == 0.0) continue;
             const auto Omega = EA[c] - EA[a];
             const auto kk = a < kA && c < kA;
             for (long b = kk ? kB : 0; b < nB; b++) {
               // first: <a|op1^dag|b><b|op2|c>, pole at E_b - E_a; second: <a|op2|b><b|op1^dag|c>, pole at E_c - E_b,
               // where the matrices are stored as <B|op|A> (B = intermediate in the first term, B in Ii in the second).
               const std::complex<double> W = first ? r * std::complex<double>(conj_me(m1(b, a))) * std::complex<double>(m2(b, c))
                                                    : r * std::complex<double>(m2(a, b)) * std::complex<double>(conj_me(m1(c, b)));
               if (W == 0.0) continue;
               if (first) spec.add(ix[a * nB + b], io[a * nA + c], EB[b] - EA[a], Omega, W);
               else spec.add(ix[c * nB + b], io[a * nA + c], EA[c] - EB[b], Omega, W);
             }
           }
       };
       if (const auto r = rho_all.find(Ii); r != rho_all.end()) add_term(r->second, Ei, Ej, ki, kj, true);
       if (const auto r = rho_all.find(Ij); r != rho_all.end()) add_term(r->second, Ej, Ei, kj, ki, false);
     }
   }

   void write() {
     safe_close(shells, "tdnrg_shells.dat");
     if (local && (!std::isfinite(trace) || std::abs(trace - 1.0) > 1e-8))
       throw std::runtime_error(fmt::format("TDNRG: normalized local state has trace {} (p_A={})", trace, preparation_weight));
     const auto tmax = P.tdnrg_tmax > 0.0 ? P.tdnrg_tmax.value() : 100.0 / P.SCALE(P.Nmax);
     const auto decades = std::log10(tmax / P.tdnrg_tmin);
     const auto n = static_cast<size_t>(std::ceil(std::max(decades, 0.0) * double(P.tdnrg_ppd))) + 1;
     std::vector<double> times{0.0};
     for (const auto k : range0(n))
       times.push_back(P.tdnrg_tmin * std::pow(10.0, decades * double(k) / double(std::max<size_t>(n - 1, 1))));
     if (work) work->write(times);
     for (const auto &[name, spec] : spectra) {
       const auto &kd = spectra_kd.at(name);
       const auto fn = "tdnrg_" + name + ".dat";
       auto F = safe_open(fn);
       F << "# TDNRG O(t) after the quench, docs/docs/tdnrg.md. Static part " << fmt::format("{:.16e}", spec.static_part())
         << ", damping alpha " << P.tdnrg_alpha.value() << (local ? fmt::format(", p_A={:.16e}", preparation_weight) : "")
         << ", trace of rho " << fmt::format("{:.16e}", trace)
         << "\n# t O(t) O_KD(t) O_DD(t)\n";
       auto row = [&](const double t, const double total, const double part) {
         F << fmt::format("{:.10e} {:.16e} {:.16e} {:.16e}\n", t, total, part, total - part);
       };
       for (const auto t : times)
         if (t == 0) row(t, spec.total(), kd.total());
         else row(t, spec.at(t, P.tdnrg_alpha), kd.at(t, P.tdnrg_alpha));
       safe_close(F, fn);
       const auto fn_bins = "tdnrg_" + name + ".bin";
       auto B = safe_open(fn_bins);
       B << "# |omega| weight omega_m sine_weight; O(t) = sum [weight cos(omega t) + sine_weight sin(omega t)] exp(-alpha omega_m t), here alpha="
         << P.tdnrg_alpha.value() << "\n";
       spec.write_bins(B);
       safe_close(B, fn_bins);
       fmt::print("tdnrg {}: O(0)={:.12g} O(t->inf)={:.12g}\n", name, spec.total(), spec.static_part());
     }
     for (const auto &req : spectral) {
       const auto fn = "tdnrg_spec_" + req.name + ".bin";
       auto F = safe_open(fn);
       F << "# TDNRG spectral function after the quench, docs/docs/tdnrg.md: A(omega,t) = sum [a(t) delta(omega-x) + b(t) P/(pi (omega-x))],\n"
         << "# a(t) = ac cos(Omega t) + as sin(Omega t), b(t) = bs sin(Omega t) + bc cos(Omega t). Sum rule at t=0: "
         << fmt::format("{:.16e}", req.weights.weight(0.0)) << "\n# x Omega ac as bs bc\n";
       req.weights.write(F);
       safe_close(F, fn);
       fmt::print("tdnrg spectral function {}: {} cells, integral at t=0 {:.15g}\n", req.name, req.weights.size(), req.weights.weight(0.0));
     }
     fmt::print("tdnrg trace of the projected initial density matrix: {:.15g}\n", trace);
   }
};

} // namespace NRG

#endif
