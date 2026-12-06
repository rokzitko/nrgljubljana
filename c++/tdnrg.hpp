// tdnrg.hpp - Time-dependent NRG for a sudden quench H_i -> H_f (docs/docs/tdnrg.md)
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
// shells. Only real calculations are supported.

#ifndef _tdnrg_hpp_
#define _tdnrg_hpp_

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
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

namespace NRG {

inline const auto fn_rhoDD {"rhodd"s}; // discarded-state weights of the full density matrix, written by tdnrg=initial
inline const auto fn_tdnrg_scales {"tdnrg_scales"s}; // energy scales omega_N of the shells, written by tdnrg=initial

// The shells of the initial and final runs must describe the same energy windows (same Lambda, z, discretization and
// bandrescale), also when the chain coefficients differ (bath quench). The initial run records omega_N, N = 0..Nmax.
inline void write_tdnrg_scales(const std::string &filename, const Params &P) {
  std::ofstream F(filename);
  F << "# N omega_N of the tdnrg=initial run\n";
  for (size_t N = 0; N <= P.Nmax; N++) F << fmt::format("{} {:.17e}\n", N, P.SCALE(static_cast<int>(N)));
  if (!F) throw std::runtime_error(fmt::format("Error writing {}", filename));
}

inline void check_tdnrg_scales(const std::string &filename, const Params &P) {
  std::ifstream F(filename);
  if (!F) throw std::runtime_error(fmt::format("Can't open {}: rerun the tdnrg=initial calculation", filename));
  size_t count = 0;
  for (std::string line; std::getline(F, line);) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream in(line);
    size_t N = 0;
    double scale = 0;
    if (!(in >> N >> scale) || N > P.Nmax) throw std::runtime_error(fmt::format("Malformed {}", filename));
    const auto own = P.SCALE(static_cast<int>(N));
    if (std::abs(scale - own) > 1e-12 * std::abs(own))
      throw std::runtime_error(fmt::format("The energy scale of shell {} is {} in the initial run and {} in the final run: both runs "
                                           "need the same Lambda, z, discretization and bandrescale", N, scale, own));
    count++;
  }
  if (count != P.Nmax + 1) throw std::runtime_error(fmt::format("{} does not list all shells of the final run", filename));
}

// Seed eigenvectors written by instantiate --seed-vectors or by nrginit++ (with tdnrg set): one eigenvector per row, in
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

template<scalar S>
class TDNRG {
 private:
   using Matrix = Matrix_traits<S>;
   const Params &P;
   const Symmetry<S> &Sym;
   ForeignCheckpoint initial;
   OverlapBlocks<S> overlap;  // kept-kept overlap of the previous shell (at the start: the seed overlap)
   MatrixElements<S> forward; // F^{KK}(m-1) + X(m-1) on the kept final states of the previous shell
   std::map<std::string, TDNRGShellSpectra> spectra;
   std::map<std::string, TDNRGShellSpectra> spectra_kd; // the part from pairs with one kept and one discarded state
   double trace = 0;          // sum_m tr rho^{i->f}(m) over the discarded final states: must be 1
   std::ofstream shells;      // per-shell trace contributions

   static Matrix seed_overlap(const Matrix &Vf, const Matrix &Vi) { return Vf * Vi.adjoint(); }

 public:
   TDNRG(const Params &P_, const Symmetry<S> &Sym_, const Operators<S> &operators) : P(P_), Sym(Sym_) {
     initial.dir = P.tdnrg_initial;
     check_tdnrg_scales(initial.dir + "/" + fn_tdnrg_scales, P);
     const auto own = read_seed_vectors<S>("seed.vec");
     if (own.data != checkpoint_file_fingerprint("data"))
       throw std::runtime_error("seed.vec does not belong to the current data file");
     const auto other = read_seed_vectors<S>(initial.dir + "/seed.vec");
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
     for (const auto &name : operators.ops | ranges::views::keys) {
       spectra.emplace(name, TDNRGShellSpectra(P.tdnrg_bins));
       spectra_kd.emplace(name, TDNRGShellSpectra(P.tdnrg_bins));
     }
     shells.open("tdnrg_shells.dat");
     shells << "# N omega_N trace_contribution\n";
   }

   // Called in the DM-NRG sweep after the operators of shell step.ndx() are recalculated with all states.
   void measure(const Step &step, const DiagInfo<S> &diag, const SubspaceStructure &substruct, const Operators<S> &operators) {
     {
       const auto N = step.ndx();
       const double d = Sym.nr_combs();
       DiagInfo<S> diag_i;
       diag_i.load_foreign(N, P, initial);
       auto S_m = propagate_overlap(overlap, diag, diag_i, Sym.nr_combs(), [this](const Invar &I, const size_t i) { return Sym.ancestor(I, i); });
       DensMatElements<S> R, Pd;
       R.load_foreign(N, P, fn_rhoFDM, initial);
       if (!step.last()) Pd.load_foreign(N, P, fn_rhoDD, initial);
       MatrixElements<S> F;
       if (!forward.empty()) F = Sym.recalc_singlet(diag, substruct, forward, 1);
       OverlapBlocks<S> next_overlap;
       MatrixElements<S> next_forward;
       double shell_trace = 0;
       for (const auto &[I, eig] : diag) {
         const auto n_f = eig.getnrstored();
         if (n_f == 0) continue;
         const auto boundary = static_cast<long>(eig.Krange().size()); // kept states excluded from the sum (none at the last shell)
         const auto kept_f = static_cast<long>(eig.getnrkept());
         Matrix rho = Matrix::Zero(n_f, n_f);
         if (const auto f = F.find(Twoinvar(I, I)); f != F.end()) rho += f->second / d;
         const auto s_it = S_m.find(I);
         if (s_it != S_m.end()) {
           const auto &Smat = s_it->second;
           const auto n_i = Smat.cols();
           const auto r_it = R.find(I);
           const long kept_i = r_it == R.end() ? 0 : r_it->second.rows();
           if (kept_i > 0) rho.noalias() += Smat.leftCols(kept_i) * r_it->second * Smat.leftCols(kept_i).adjoint();
           if (const auto p_it = Pd.find(I); p_it != Pd.end() && n_i > kept_i) {
             const auto &p = p_it->second;
             const auto nd = n_i - kept_i;
             const Matrix SD = Smat.rightCols(nd);
             Matrix weighted = SD;
             for (long c = 0; c < nd; c++) weighted.col(c) *= p(kept_i + c, kept_i + c);
             rho.noalias() += weighted * SD.adjoint();
             if (!step.last()) { // X(m) on the kept final states, for the forward recursion
               Matrix X = weighted.topRows(kept_f) * SD.topRows(kept_f).adjoint();
               next_forward[Twoinvar(I, I)] = X;
             }
           }
           if (!step.last()) {
             const auto kept_i_next = static_cast<long>(diag_i.at(I).getnrkept());
             next_overlap.emplace(I, Smat.topLeftCorner(kept_f, kept_i_next));
           }
         }
         if (!step.last()) {
           if (const auto f = F.find(Twoinvar(I, I)); f != F.end()) {
             const Matrix FK = f->second.topLeftCorner(kept_f, kept_f) / d;
             auto &nf = next_forward[Twoinvar(I, I)];
             if (nf.size() == 0) nf = FK; else nf += FK;
           }
         }
         const double mult = Sym.mult(I);
         for (long r = boundary; r < static_cast<long>(n_f); r++) shell_trace += mult * std::real(rho(r, r));
         const auto zero_tol = 1e-10 * step.scale();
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
               spec.add(N, step.scale(), omega, c, d, zero_tol);
               if (r < boundary || s < boundary) spec_kd.add(N, step.scale(), omega, c, d, zero_tol);
             }
         }
       }
       trace += shell_trace;
       shells << fmt::format("{} {:.10e} {:.16e}\n", N, step.scale(), shell_trace);
       overlap = std::move(next_overlap);
       forward = std::move(next_forward);
       if (step.last()) write();
     }
   }

   void write() const {
     const auto tmax = P.tdnrg_tmax > 0.0 ? P.tdnrg_tmax.value() : 100.0 / P.SCALE(P.Nmax);
     const auto decades = std::log10(tmax / P.tdnrg_tmin);
     const auto n = static_cast<size_t>(std::ceil(std::max(decades, 0.0) * double(P.tdnrg_ppd))) + 1;
     for (const auto &[name, spec] : spectra) {
       const auto &kd = spectra_kd.at(name);
       std::ofstream F("tdnrg_" + name + ".dat");
       F << "# TDNRG O(t) after the quench, docs/docs/tdnrg.md. Static part " << fmt::format("{:.16e}", spec.static_part())
         << ", damping alpha " << P.tdnrg_alpha.value() << ", trace of rho " << fmt::format("{:.16e}", trace)
         << "\n# t O(t) O_KD(t) O_DD(t)\n";
       auto row = [&](const double t, const double total, const double part) {
         F << fmt::format("{:.10e} {:.16e} {:.16e} {:.16e}\n", t, total, part, total - part);
       };
       row(0.0, spec.total(), kd.total());
       for (size_t k = 0; k < n; k++) {
         const auto t = P.tdnrg_tmin * std::pow(10.0, decades * double(k) / double(std::max<size_t>(n - 1, 1)));
         row(t, spec.at(t, P.tdnrg_alpha), kd.at(t, P.tdnrg_alpha));
       }
       std::ofstream B("tdnrg_" + name + ".bin");
       B << "# |omega| weight omega_m sine_weight; O(t) = sum [weight cos(omega t) + sine_weight sin(omega t)] exp(-alpha omega_m t), here alpha="
         << P.tdnrg_alpha.value() << "\n";
       spec.write_bins(B);
       fmt::print("tdnrg {}: O(0)={:.12g} O(t->inf)={:.12g}\n", name, spec.total(), spec.static_part());
     }
     fmt::print("tdnrg trace of the projected initial density matrix: {:.15g}\n", trace);
   }
};

} // namespace NRG

#endif
