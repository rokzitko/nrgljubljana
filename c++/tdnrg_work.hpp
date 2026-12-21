// Two energy measurements on the complete initial and final NRG bases (docs/docs/tdnrg.md).
#ifndef _tdnrg_work_hpp_
#define _tdnrg_work_hpp_

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <fstream>
#include <limits>
#include <map>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

#include <fmt/format.h>

#include "eigen.hpp"
#include "operators.hpp"
#include "stats.hpp"
#include "symmetry.hpp"

namespace NRG {

// Keep the rounding residual of a ground-energy shift. It can determine the sign of a
// nearly cancelling work line or the relative phase of two twists at long times.
struct WorkEnergy {
  double hi = 0, lo = 0;

  static WorkEnergy sum(double a, double b) { // TwoSum
    const double s = a + b, v = s - a;
    return {s, (a - (s - v)) + (b - v)};
  }
  WorkEnergy operator+(WorkEnergy b) const {
    const auto s = sum(hi, b.hi);
    return sum(s.hi, s.lo + (lo + b.lo));
  }
  WorkEnergy operator*(double x) const {
    const double product = hi * x;
    return sum(product, std::fma(hi, x, -product) + lo * x);
  }
};

// Ground-energy difference of a pair of shells, relative to zero and to Delta E0.
// Accumulate the former from the seed and the latter backwards from the last shell.
struct WorkOrigins {
  WorkEnergy zero, edge;
  void shift(double dE) {
    zero = zero + WorkEnergy{dE};
    edge = edge + WorkEnergy{dE};
  }
};

template<scalar S>
std::vector<WorkOrigins> work_origins(const Params &P, const std::vector<double> &initial, const Stats<S> &final) {
  std::vector<WorkOrigins> result(P.Nmax);
  const auto first = P.first_iteration();
  auto offset = WorkEnergy::sum(final.seed_energy, -initial.at(first));
  for (size_t n = first; n < P.Nmax; n++) {
    offset = offset + WorkEnergy::sum(final.abs_Egs[n], -initial.at(n + 1));
    result[n].zero = offset;
  }
  offset = {};
  for (size_t n = P.Nmax; n > first; --n) {
    result[n - 1].edge = offset;
    offset = offset + WorkEnergy::sum(initial[n], -final.abs_Egs[n - 1]);
  }
  return result;
}

// Keep both signs of W, and resolve the zero-temperature edge Delta E0 even when it is far from W=0.
// Each bin carries its probability and first moment. Accumulate relative to its first line to avoid
// losing resolution near the edge or underflowing W*p for very weak lines.
class WorkDistribution {
 private:
   struct Bin {
     double first = 0, probability = 0, moment = 0;
   };
   std::array<std::unordered_map<double, Bin>, 4> bins;
   double per_decade;
   WorkEnergy edge;

   void bin(const double W, const double relative, const double p) {
     if (p == 0) return;
     if (!std::isfinite(W) || !std::isfinite(relative) || !std::isfinite(p) || p < 0) throw std::runtime_error("Invalid TDNRG work line");
     const bool near_edge = std::abs(relative) < std::abs(W);
     const auto x = near_edge ? relative : W;
     const auto k = x == 0 ? -std::numeric_limits<double>::infinity() : std::floor(per_decade * std::log10(std::abs(x)));
     auto &b = bins[2 * near_edge + (x < 0)][k];
     if (b.probability == 0) b.first = x;
     b.probability += p;
     b.moment += (x - b.first) * p;
   }
 public:
   WorkDistribution(const double per_decade_, WorkEnergy edge_) : per_decade(per_decade_), edge(edge_) {}

   void add(const WorkOrigins &origins, double final, double initial, double p) {
     const auto excitation = WorkEnergy::sum(final, -initial);
     bin((origins.zero + excitation).hi, (origins.edge + excitation).hi, p);
   }

   struct Line {
     double W, p, x; // x is the signed distance from the nearer reference
     bool near_edge;
   };
   [[nodiscard]] auto lines() const {
     std::vector<Line> result;
     for (size_t side = 0; side < bins.size(); ++side)
       for (const auto &[k, b] : bins[side]) {
         const double x = b.first + b.moment / b.probability;
         const bool near_edge = side >= 2;
         result.push_back({near_edge ? (edge + WorkEnergy{x}).hi : x, b.probability, x, near_edge});
       }
     std::sort(result.begin(), result.end(), [](const Line &a, const Line &b) { return a.W == b.W ? a.x < b.x : a.W < b.W; });
     return result;
   }

   [[nodiscard]] std::complex<double> amplitude(const std::vector<Line> &weights, double t) const {
     std::complex<double> zero{}, shifted{};
     for (const auto &line : weights) (line.near_edge ? shifted : zero) += std::polar(line.p, -line.x * t);
     // Rounding Delta E0 * t to a single double can change the relative phase of two twists by order one.
     const auto phase = edge * (-t);
     return zero + std::polar(1., phase.hi) * std::polar(1., phase.lo) * shifted;
   }

   void write(const std::vector<double> &times) const {
     const auto weights = lines();
     double norm = 0;
     WorkEnergy mean;
     for (const auto &line : weights) {
       norm += line.p;
       const auto W = line.near_edge ? edge + WorkEnergy{line.x} : WorkEnergy{line.x};
       mean = mean + W * line.p;
     }
     if (!std::isfinite(norm) || std::abs(norm - 1) > 1e-8)
       throw std::runtime_error(fmt::format("TDNRG work probabilities sum to {} instead of 1", norm));
     std::ofstream B("tdnrg_work.bin");
     B << fmt::format("# TDNRG work W=E_f-E_i, Delta_E0={:.16e} sum_p={:.16e} mean_W={:.16e}\n# W probability\n", edge.hi, norm, mean.hi);
     for (const auto &line : weights) {
       // Keep the two numeric columns readable by existing tools. The comment belongs to the following row.
       if (line.near_edge) B << fmt::format("# W_parts {:.16e} {:.16e} {:.16e}\n", edge.hi, edge.lo, line.x);
       B << fmt::format("{:.16e} {:.16e}\n", line.W, line.p);
     }
     B.close();
     if (!B) throw std::runtime_error("Error writing tdnrg_work.bin");
     std::ofstream F("tdnrg_echo.dat");
     F << "# TDNRG Loschmidt amplitude G(t)=sum p exp(-i W t), echo L(t)=|G(t)|^2\n# t Re_G Im_G L\n";
     for (const auto t : times) {
       const auto G = amplitude(weights, t);
       F << fmt::format("{:.16e} {:.16e} {:.16e} {:.16e}\n", t, G.real(), G.imag(), std::norm(G));
     }
     F.close();
     if (!F) throw std::runtime_error("Error writing tdnrg_echo.dat");
     fmt::print("tdnrg work: {} bins, sum p={:.15g} mean W={:.15g} Delta E0={:.15g}\n", weights.size(), norm, mean.hi, edge.hi);
   }
};

// In a pair of different shells, project each discarded multiplet of the earlier shell onto the kept
// space of the other run. Propagate its projector in that run, collecting discarded diagonals and
// passing on only KK. The earlier energy must stay attached to the projector throughout.
template<scalar S>
class TDNRGWork {
 private:
   using Matrix = Matrix_traits<S>;
   // Keep the thermal factor outside the matrix products, including in the low-probability tails.
   using Projectors = std::map<std::pair<double, double>, DensMatElements<S>>; // (earlier shell excitation, initial weight or 1)
   const Params &P;
   const Symmetry<S> &Sym;
   ForeignCheckpoint &initial;
   const std::vector<WorkOrigins> origins;
   WorkDistribution distribution;
   const std::vector<double> initial_shifts;
   const Stats<S> &stats;

   // towards_final: the earlier initial weight already includes d^(N-m), so each added site contributes 1/d.
   // In the opposite direction the thermal weight enters only at the later, initial shell, with its own environment.
   void propagate(const size_t m, Projectors &batch, const bool towards_final) {
     auto offset = origins[m];
     for (size_t n = m + 1; n < P.Nmax && !batch.empty(); n++) {
       // Advance just one Hamiltonian from shell m to n, with the sign of E_f - E_i.
       offset.shift(towards_final ? stats.abs_Egs[n] : -initial_shifts[n + 1]);
       DiagInfo<S> diag;
       DensMatElements<S> thermal;
       if (towards_final) {
         diag.load(n, P); // read ahead of the DM sweep, which removes checkpoints only after consuming them
       } else {
         diag.load_foreign(n, P, initial);
         thermal.load_foreign(n, P, n + 1 == P.Nmax ? fn_rhoFDM : fn_rhoDD, initial);
       }
       for (auto &[source, blocks] : batch) {
         if (blocks.empty()) continue;
         const auto [energy, weight] = source;
         DensMatElements<S> next;
         for (const auto &[I, eig] : diag) {
           const size_t kept = eig.Krange().size();
           const double mult = Sym.mult(I);
           // At low T many initial shells have vanishing discarded weights. Only propagate KK there.
           const auto *pd = towards_final || eig.Drange().empty() ? nullptr : &thermal.at(I);
           auto rows = eig.getnrstored();
           if (pd)
             while (rows > kept && (*pd)(rows - 1, rows - 1) == S{}) --rows;
           if (!rows) continue;
           for (const auto i : range0(eig.U.size())) {
             const auto &U = eig.U.get(i);
             if (U.size() == 0) continue;
             const auto it = blocks.find(Sym.ancestor(I, i));
             if (it == blocks.end()) continue;
             const auto &A = it->second;
             if (A.rows() != U.cols()) throw std::runtime_error("TDNRG work: incompatible ancestor dimensions");
             Matrix UA = U.topRows(rows) * A;
             if (towards_final) UA /= double(P.combs);
             if (kept) {
               auto &K = next[I];
               if (!K.size()) K = Matrix::Zero(kept, kept);
               K.noalias() += UA.topRows(kept) * U.topRows(kept).adjoint();
             }
             // Only the diagonal of DD is needed. A is positive semidefinite; a null projection can
             // round just below zero. Test the sign before applying possibly tiny Boltzmann factors.
             for (const auto r : boost::irange(kept, rows)) {
               const auto p = std::real(U.row(r).dot(UA.row(r)));
               if (p < 0 && p >= -1e-12 * std::real(A.trace())) continue;
               const auto E = eig.values.abs_zero(r);
               if (towards_final) distribution.add(offset, E, energy, mult * p * weight);
               else distribution.add(offset, energy, E, mult * p * std::real((*pd)(r, r)));
             }
           }
         }
         blocks = std::move(next);
       }
     }
     batch.clear();
   }

 public:
   TDNRGWork(const Params &P_, const Symmetry<S> &Sym_, ForeignCheckpoint &initial_, const std::vector<double> &shifts, const Stats<S> &stats_)
     : P(P_), Sym(Sym_), initial(initial_), origins(work_origins(P, shifts, stats_)), distribution(P.tdnrg_bins, origins.back().zero),
       initial_shifts(shifts), stats(stats_) {}

   void measure(const size_t m, const DiagInfo<S> &diag_f, const DiagInfo<S> &diag_i,
                const std::map<Invar, Matrix> &overlap, const DensMatElements<S> &thermal) {
     // Bounded batches trade checkpoint rereads for memory. Exactly degenerate levels can share a projector.
     constexpr size_t batch_size = 128;
     Projectors to_final, to_initial;
     for (const auto &[I, Sm] : overlap) {
       const auto &ef = diag_f.at(I), &ei = diag_i.at(I);
       const auto kf = ef.Krange().size(), ki = ei.Krange().size();
       const double mult = Sym.mult(I);
       for (const auto l : ei.Drange()) {
         const auto p = std::real(thermal.at(I)(l, l));
         if (p == 0) continue;
         const auto E = ei.values.abs_zero(l);
         for (const auto r : ef.Drange()) distribution.add(origins[m], ef.values.abs_zero(r), E, mult * p * std::norm(Sm(r, l)));
         const auto v = Sm.col(l).head(kf);
         if (kf && !v.isZero(0)) {
           auto &A = to_final[{E, p}][I];
           if (!A.size()) A = Matrix::Zero(kf, kf);
           A.noalias() += v * v.adjoint();
           if (to_final.size() >= batch_size) propagate(m, to_final, true);
         }
       }
       if (ki)
         for (const auto r : ef.Drange()) {
           const auto v = Sm.row(r).head(ki);
           if (v.isZero(0)) continue;
           auto &A = to_initial[{ef.values.abs_zero(r), 1.0}][I];
           if (!A.size()) A = Matrix::Zero(ki, ki);
           A.noalias() += v.adjoint() * v;
           if (to_initial.size() >= batch_size) propagate(m, to_initial, false);
         }
     }
     propagate(m, to_final, true);
     propagate(m, to_initial, false);
   }

   void write(const std::vector<double> &times) const { distribution.write(times); }
};

} // namespace NRG

#endif
