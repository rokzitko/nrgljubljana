// bins.h - Binning of the spectral data
// Copyright (C) 2009-2020 Rok Zitko

#ifndef _bins_hpp_
#define _bins_hpp_

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <complex>
#include <cstddef>
#include <iostream>
#include <ostream>
#include <stdexcept>

#include <range/v3/all.hpp>
#include "portabil.hpp"
#include "traits.hpp"
#include "spectral.hpp"
#include "params.hpp"
#include "numerics.hpp"

namespace NRG {

// Binned spectral peaks. P.bins defines the number of bins per energy decade. The lowest and highest energies are
// defined by the zero-th and last NRG energy scale. Unless P.emax is given, the grid is extended upwards when a peak
// above its end is added. The existing bins do not change, so that the bins of different runs can be averaged.

// bins[i].first is the energy of the representative point (it is NOT an interval boundary!). Thus bins[i].second
// represents the spectral weight at energy bins[i].first. This implies that when the spectral weight is collected
// [see function add()], the weight of a delta peak with energy between two consecutive representative points is
// divided between the two points in grid coordinates (log energy on the standard grid). This also implies that
// during broadening, we may consider "bins" as delta peaks, rather than as interval representations (true bins). In
// other words, what we are doing here is coarse graining rather than binning!

template<scalar S>
class Bins {
 private:
   using t_weight = weight_traits<S>;
   double emin{}, emax{};
   double log10emin{}, log10emax{}; // base-10 log of the limits
   size_t initial_size{};           // number of bins before any extension
   double next_acc{};               // unshifted energy of the next point of the grid with shifted accumulation point
   void setlimits();
   void loggrid_std(); // standard NRG logarithmic mesh for spec. funcions
   void loggrid_acc(); // log grid with shifted accumulation point
   void loggrid();
   void extend(); // by one decade
   [[nodiscard]] double shifted(const double e) const { return (emax - P.accumulation) / emax * e + P.accumulation; }
   const Params &P;

   // These control the energy range of the bins. This is the shift in the (10-base) exponent of the top-most and
   // bottom-most bins.
   inline static const double max_bin_shift = 2.0;
   inline static const double min_bin_shift = 2.0;
   inline static const double base = 10;
   inline static const double discarded_weight_warn_limit = 1e-8;

 public:
   Spikes<S> bins; // Note: Spikes is vector of (t_eigen,t_weight) pairs  // XXX: make private
   explicit Bins(const Params &P_) : P(P_) { loggrid(); } // default: logarithmic grid
   // Position of an energy on the grid: the weight goes to bins[index] (kind single), or is divided between
   // bins[index] and bins[index+1] in proportions 1-rem and rem (kind split), or is discarded. The initial grid depends
   // only on Params, so a slot located by one Bins object is valid for all others constructed with the same Params.
   // Above the initial grid (kind above) the bins are found by add(), which extends the grid if necessary.
   struct Slot {
     enum class Kind { discard, single, split, above };
     double energy = 0.0;
     size_t index  = 0;
     double rem    = 0.0;
     Kind kind     = Kind::discard;
   };
   [[nodiscard]] Slot locate(const double energy) const { return locate(energy, initial_size); }
   [[nodiscard]] Slot locate(const double energy, const size_t size) const; // on the first 'size' bins
   void extend_to(const double energy) {
     while (energy > bins.back().first) extend();
   }
   inline void add(const Slot &slot, const t_weight weight);
   inline void add(const double energy, const t_weight weight) { add(locate(energy), weight); }
   void merge(const Bins<S> &b);
   void trim();
   auto total_weight() const { return bins.sum_weights(); }
};

template<scalar S>
void Bins<S>::setlimits() {
  emax = (P.emax > 0 ? P.emax : P.SCALE(0) * std::pow(base, max_bin_shift));
  emin = (P.emin > 0 ? P.emin : P.last_step_scale() / std::pow(base, min_bin_shift));
  if (!std::isfinite(emin) || !std::isfinite(emax) || emin <= 0.0 || emax <= 0.0 || emin >= emax)
    throw std::invalid_argument("Invalid binning limits: require finite 0 < emin < emax.");
  // Trick: use ceil/floor to obtain uniform binning grids for different values of the twist parameter z!
  log10emin = std::floor(std::log10(emin));
  log10emax = std::ceil(std::log10(emax));
}

template<scalar S>
void Bins<S>::loggrid() {
  if (P.bins.value() == 0) throw std::invalid_argument("bins must be greater than 0.");
  setlimits();
  if (P.accumulation > 0.0)
    loggrid_acc();
  else
    loggrid_std();
  initial_size = bins.size();
}

template<scalar S>
void Bins<S>::extend() {
  for (size_t i = 0; i < P.bins; i++) {
    if (P.accumulation > 0.0) {
      bins.emplace_back(shifted(next_acc), 0);
      next_acc *= std::pow(base, 1.0 / P.bins);
    } else {
      bins.emplace_back(std::pow(base, log10emin + (double)bins.size() / P.bins), 0);
    }
  }
}

template<scalar S>
void Bins<S>::loggrid_acc() {
  const double a = P.accumulation;
  my_assert(a > 0.0);
  bins.resize(0);
  for (next_acc = emin; next_acc <= emax; next_acc *= std::pow(base, 1.0 / P.bins))
    bins.emplace_back(shifted(next_acc), 0);
  if (P.linstep > 0)
    for (auto e = a; e > 0.0; e -= P.linstep) bins.emplace_back(e, 0);
  bins.emplace_back(DBL_MIN, 0); // add zero point
  ranges::sort(bins, sortfirst());
  my_assert(bins.size() >= 2);
}

template<scalar S>
void Bins<S>::loggrid_std() {
  const auto nrbins = (size_t)((log10emax - log10emin) * P.bins + 1.0);
  bins.resize(nrbins); // Note: Spikes is a vector type!
  for (const auto i : range0(nrbins)) bins[i] = { std::pow(base, log10emin + (double)i / P.bins), 0 };
}

// Unbiased assignment of the spectral weight to bins: locate() finds the bin(s), add() adds the weight.
template<scalar S>
typename Bins<S>::Slot Bins<S>::locate(const double energy, const size_t size) const {
  using Kind = typename Slot::Kind;
  const bool extendable = !(P.emax > 0.0) && P.accumulation < emax;
  if (extendable && energy > bins[size - 1].first && std::isfinite(energy)) return {energy, 0, 0.0, Kind::above};
  if (P.accumulation > 0.0) {
    // First interval [e_i, e_{i+1}] that contains the energy (binary search; the grid is sorted). If there is none,
    // the weight is discarded.
    const auto end = bins.begin() + size;
    const auto it  = std::lower_bound(bins.begin() + 1, end, energy, [](const auto &b, const double e) { return b.first < e; });
    if (it == end) return {energy, 0, 0.0, Kind::discard};
    const auto i = static_cast<size_t>(it - bins.begin()) - 1;
    const auto e1 = bins[i].first, e2 = bins[i + 1].first;
    if (!(e1 <= energy)) return {energy, 0, 0.0, Kind::discard};
    const auto dx = e2 - e1;
    return {energy, i, dx != 0.0 ? (energy - e1) / dx : 0.5, Kind::split}; // dx=0: divide equally
  }
  // Important: if 'energy' is lower than the lower limit of the first interval, the weight is assigned to the first
  // bin. This is especially relevant for collecting the omega=0 data in bosonic correlators. (rz, 25 Oct 2012)
  if (energy < emin) return {energy, 0, 0.0, Kind::single};
  const double log10e   = std::log10(energy);
  const double x        = (log10e - log10emin) * P.bins;
  const double int_part = std::floor(x);
  if (int_part < 0) return {energy, 0, 0.0, Kind::single};
  if (const auto index = size_t(int_part); index >= size - 1) return {energy, size - 1, 0.0, Kind::single};
  return {energy, size_t(int_part), x - int_part, Kind::split};
}

template<scalar S>
inline void Bins<S>::add(const Slot &slot, const t_weight weight) {
  using Kind = typename Slot::Kind;
  if (std::abs(weight) < P.discard_immediately * slot.energy) return;
  switch (slot.kind) {
  case Kind::discard: return;
  case Kind::single: bins[slot.index].second += weight; return;
  case Kind::split:
    bins[slot.index].second += (1.0 - slot.rem) * weight;
    bins[slot.index + 1].second += slot.rem * weight;
    return;
  case Kind::above:
    extend_to(slot.energy);
    add(locate(slot.energy, bins.size()), weight);
    return;
  }
}

// Merge two bins. They need to agree in the representative energies
// (first element of the pairs).
template<scalar S>
void Bins<S>::merge(const Bins<S> &b) {
  extend_to(b.bins.back().first);
  my_assert(bins.size() >= b.bins.size());
  for (const auto i: range0(b.bins.size())) {
    auto &[e1, w1] = bins[i];
    const auto &[e2, w2] = b.bins[i];
    my_assert(e1 == e2);
    w1 += w2;
  }
}

// Only keep bins which are "heavy" enough.
template<scalar S>
void Bins<S>::trim() {
  Spikes<S> orig{};
  orig.swap(bins);
  bucket discarded_weight_abs;
  // nr-1, because we need to compute the energy interval size 'ewidth'
  for (const auto i: range0(orig.size()-1)) {
    const auto [e, w] = orig[i];
    const auto e_next = orig[i+1].first;
    my_assert(e_next >= e);  // increasing!
    const auto e_width = e_next - e;
    if (std::abs(w) >= P.discard_trim * e_width)
      bins.push_back(orig[i]);
    else
      discarded_weight_abs += std::abs(w);
  }
  // Always keep the last one.. This ensures that we keep information about the energy range on which the
  // calculations has been performed.
  bins.push_back(orig.back());
  if (discarded_weight_abs > discarded_weight_warn_limit) std::cout << "WARNING: we are probably discarding too much weight!" << std::endl;
}

} // namespace

#endif // _bins_hpp_
