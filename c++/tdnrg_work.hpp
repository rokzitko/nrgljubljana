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
#include "symmetry.hpp"

namespace NRG {

// Keep both signs of W, and resolve the zero-temperature edge Delta E0 even when it is far from W=0.
// Each bin carries its probability and first moment. Accumulate relative to its first line to avoid
// losing resolution near the edge or underflowing W*p for very weak lines.
class WorkDistribution {
 private:
   struct Bin {
     double first = 0, probability = 0, moment = 0;
   };
   std::array<std::unordered_map<double, Bin>, 4> bins;
   double per_decade, edge;
 public:
   WorkDistribution(const double per_decade_, const double edge_) : per_decade(per_decade_), edge(edge_) {}

   void add(const double W, const double p) {
     if (p == 0) return;
     if (!std::isfinite(W) || !std::isfinite(p) || p < 0) throw std::runtime_error("Invalid TDNRG work line");
     const bool near_edge = std::abs(W - edge) < std::abs(W);
     const auto x = near_edge ? W - edge : W;
     const auto k = x == 0 ? -std::numeric_limits<double>::infinity() : std::floor(per_decade * std::log10(std::abs(x)));
     auto &b = bins[2 * near_edge + (x < 0)][k];
     if (b.probability == 0) b.first = W;
     b.probability += p;
     b.moment += (W - b.first) * p;
   }

   [[nodiscard]] auto lines() const {
     std::vector<std::pair<double, double>> result;
     for (const auto &side : bins)
       for (const auto &[k, b] : side) result.emplace_back(b.first + b.moment / b.probability, b.probability);
     std::sort(result.begin(), result.end());
     return result;
   }

   void write(const std::vector<double> &times) const {
     const auto weights = lines();
     double norm = 0, mean = 0;
     for (const auto &[W, p] : weights) {
       norm += p;
       mean += W * p;
     }
     if (!std::isfinite(norm) || std::abs(norm - 1) > 1e-8)
       throw std::runtime_error(fmt::format("TDNRG work probabilities sum to {} instead of 1", norm));
     std::ofstream B("tdnrg_work.bin");
     B << fmt::format("# TDNRG work W=E_f-E_i, Delta_E0={:.16e} sum_p={:.16e} mean_W={:.16e}\n# W probability\n", edge, norm, mean);
     for (const auto &[W, p] : weights) B << fmt::format("{:.16e} {:.16e}\n", W, p);
     B.close();
     if (!B) throw std::runtime_error("Error writing tdnrg_work.bin");
     std::ofstream F("tdnrg_echo.dat");
     F << "# TDNRG Loschmidt amplitude G(t)=sum p exp(-i W t), echo L(t)=|G(t)|^2\n# t Re_G Im_G L\n";
     for (const auto t : times) {
       std::complex<double> G{};
       for (const auto &[W, p] : weights) G += std::polar(p, -W * t);
       F << fmt::format("{:.16e} {:.16e} {:.16e} {:.16e}\n", t, G.real(), G.imag(), std::norm(G));
     }
     F.close();
     if (!F) throw std::runtime_error("Error writing tdnrg_echo.dat");
     fmt::print("tdnrg work: {} bins, sum p={:.15g} mean W={:.15g} Delta E0={:.15g}\n", weights.size(), norm, mean, edge);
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
   using Projectors = std::map<std::pair<double, double>, DensMatElements<S>>; // (earlier energy, initial weight or 1)
   const Params &P;
   const Symmetry<S> &Sym;
   ForeignCheckpoint &initial;
   WorkDistribution distribution;

   double ground_difference() const {
     const auto ground = [](const DiagInfo<S> &diag) {
       double E = std::numeric_limits<double>::infinity();
       for (const auto &eig : diag.eigs())
         if (eig.getnrstored()) E = std::min(E, eig.values.abs_T(0));
       if (!std::isfinite(E)) throw std::runtime_error("TDNRG work: missing ground-state energy");
       return E;
     };
     DiagInfo<S> last_i;
     last_i.load_foreign(P.Nmax - 1, P, initial);
     return ground(DiagInfo<S>(P.Nmax - 1, P)) - ground(last_i);
   }

   // towards_final: the earlier initial weight already includes d^(N-m), so each added site contributes 1/d.
   // In the opposite direction the thermal weight enters only at the later, initial shell, with its own environment.
   void propagate(const size_t m, Projectors &batch, const bool towards_final) {
     for (size_t n = m + 1; n < P.Nmax && !batch.empty(); n++) {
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
               const auto E = eig.values.abs_T(r);
               if (towards_final) distribution.add(E - energy, mult * p * weight);
               else distribution.add(energy - E, mult * p * std::real((*pd)(r, r)));
             }
           }
         }
         blocks = std::move(next);
       }
     }
     batch.clear();
   }

 public:
   TDNRGWork(const Params &P_, const Symmetry<S> &Sym_, ForeignCheckpoint &initial_)
     : P(P_), Sym(Sym_), initial(initial_), distribution(P.tdnrg_bins, ground_difference()) {}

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
         const auto E = ei.values.abs_T(l);
         for (const auto r : ef.Drange()) distribution.add(ef.values.abs_T(r) - E, mult * p * std::norm(Sm(r, l)));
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
           auto &A = to_initial[{ef.values.abs_T(r), 1.0}][I];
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
