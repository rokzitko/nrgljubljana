#ifndef _spectrum_hpp_
#define _spectrum_hpp_

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <iostream>
#include <iterator>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include "traits.hpp"
#include "params.hpp"
#include "bins.hpp"
#include "matsubara.hpp"
#include "io.hpp" // {fmt}, color_print

#include <fmt/format.h>

namespace NRG {

template<scalar S, typename t_weight = weight_traits<S>>
class ChainBinning {
 private:
   Bins<S> spos, sneg;
 public:
   explicit ChainBinning(const Params &P) : spos(P), sneg(P) {}
   void add(const double energy, const t_weight weight) {
     if (energy >= 0.0)
       spos.add(energy, weight);
     else
       sneg.add(-energy, weight);
   }
   void add(const std::pair<double, t_weight> &p, const t_weight factor) {
      const auto & [energy, weight] = p;
      this->add(energy, factor * weight);
   }
   // Several weights at the same energy: locate the bins once (valid for all ChainBinning objects with the same Params)
   struct Slot {
     bool positive;
     typename Bins<S>::Slot bin;
   };
   [[nodiscard]] Slot locate(const double energy) const {
     return energy >= 0.0 ? Slot{true, spos.locate(energy)} : Slot{false, sneg.locate(-energy)};
   }
   void add(const Slot &slot, const t_weight weight, const t_weight factor) {
     (slot.positive ? spos : sneg).add(slot.bin, factor * weight);
   }
   auto total_weight() const { return spos.total_weight() + sneg.total_weight(); }
   template<scalar U> friend class SpectrumRealFreq;
};

template<scalar S, typename t_weight = weight_traits<S>>
class ChainMatsubara {
 private:
   Matsubara<S> m;
 public:
   explicit ChainMatsubara(const Params &P, const gf_type gt) : m(P.mats, gt, P.T) {}
   [[nodiscard]] auto frequency(const size_t n) const { return m.frequency(n); }
   void add(const size_t n, const t_weight w) { m.add(n, w); }
   template<scalar U> friend class GFMatsubara;
};

template<scalar S, typename t_weight = weight_traits<S>>
class ChainTempDependence {
 private:
   Spikes<S> values;
 public:
   void add(const double temperature, const t_weight value) {
     for (auto &[T, weight] : values) {
       if (T == temperature) {
         weight += value;
         return;
       }
     }
     values.emplace_back(temperature, value);
   }
   template<scalar U> friend class TempDependence;
};

// Real-frequency spectral function
template<scalar S>
class SpectrumRealFreq {
 private:
   const std::string name, algoname, filename; // e.g. "A_d-A_d", "FT", "spec_A_d-A_d_dens_FT.dat"
   const Params &P;
   Bins<S> fspos, fsneg; // Full spectral information, separately for positive and negative frequencies
   void mergeNN2half(Bins<S> &fullspec, const Bins<S> &cs, const Step &step);
   void weight_report(const double imag_tolerance = 1e-10);
   void trim() {
     fspos.trim();
     fsneg.trim();
   }
   void savebins();
   void continuous();
 public:
   SpectrumRealFreq(const std::string &name_, const std::string &algoname_, const std::string &filename_, const Params &P_) :
     name(name_), algoname(algoname_), filename(filename_), P(P_), fspos(P_), fsneg(P_) {}
   void mergeCFS(const ChainBinning<S> &cs) {
     fspos.merge(cs.spos); // Collect delta peaks
     fsneg.merge(cs.sneg);
   }
   void mergeNN2(const ChainBinning<S> &cs, const Step &step) {
     if (!step.N_for_merging()) return;
     mergeNN2half(fspos, cs.spos, step); // Spectrum merging using the N/N+n patching.
     mergeNN2half(fsneg, cs.sneg, step);
   }
   void save() {
     color_print(P.pretty_out, fmt::emphasis::bold, "Spectrum: {} {} -> ", name, algoname); // savebins() & continuous() append the filenames
     trim();
     if (P.savebins) savebins();
     if (P.broaden) continuous();
     weight_report();
   }
};

inline double windowfunction(const double E, const double Emin, const double Ex, const double Emax, const Step &step, const Params &P) {
  if (E <= Ex && step.last()) return 1.0;  // Exception 1
  if (E >= Ex && step.first()) return 1.0; // Exception 2
  if (E <= Emin || E >= Emax) return 0.0;  // Optimization
  // The normalized tanh window differs from the linear window at order steepness squared.
  const auto window = [steepness = P.NNtanh.value()](const double x) {
    if (!(steepness > std::sqrt(std::numeric_limits<double>::epsilon()))) return x;
    const auto endpoint = std::tanh(0.5 * steepness);
    return (std::tanh(steepness * (x - 0.5)) + endpoint) / (2.0 * endpoint);
  };
  if (Emin < E && E <= Ex) return window((E - Emin) / (Ex - Emin));
  if (Ex < E && E < Emax) return 1.0 - window((E - Ex) / (Emax - Ex));
  my_assert_not_reached();
}

// Here we perform the actual merging of data using the N/N+2 scheme. Note that we use a windowfunction (see above)
// to accomplish the smooth combining of data.
// See R. Bulla, T. A. Costi, D. Vollhardt, Phys. Rev. B 64, 045103 (2001)
template<scalar S>
void SpectrumRealFreq<S>::mergeNN2half(Bins<S> &fullspec, const Bins<S> &cs, const Step &step) {
  const auto Emin = step.scale() * P.getEmin(); // p
  const auto Ex   = step.scale() * P.getEx();   // p Lambda
  const auto Emax = step.scale() * P.getEmax(); // p Lambda^2
  const auto len = fullspec.bins.size();
  my_assert(len == cs.bins.size()); // We require equivalent bin sets!!
  for (const auto i: range0(len)) {
    const auto [energy, weight] = cs.bins[i];
    if (Emin < energy && energy < Emax && weight != 0.0) {
      const auto factor = P.NN2avg ? 0.5 : 1.0;
      fullspec.bins[i].second += factor * weight * windowfunction(energy, Emin, Ex, Emax, step, P);
    }
  }
}

template<scalar S>
void SpectrumRealFreq<S>::weight_report(const double imag_tolerance) {
  const auto fmt = [imag_tolerance](const auto x) -> std::string { return std::abs(x.imag()) < imag_tolerance ? to_string(x.real()) : to_string(x); };
  const auto twneg = fsneg.total_weight();
  const auto twpos = fspos.total_weight();
  std::cout << std::endl << "pos=" << fmt(twpos) << " neg=" << fmt(twneg) << " sum= " << fmt(twpos + twneg) << std::endl;
  for (int m = 1; m <= 4; m++) {
    const auto mom = moment(fsneg.bins, fspos.bins, m);   // Spectral moments from delta-peaks
    std::cout << fmt::format("mu{}={} ", m, fmt(mom));
  }
  std::cout << std::endl;
  const auto f = fd_fermi(fsneg.bins, fspos.bins, P.T);
  const auto b = fd_bose (fsneg.bins, fspos.bins, P.T);
  std::cout << "f=" << fmt(f) << " b=" << fmt(b) << std::endl;
}

// With reim=true, all records contain (energy, real weight, imaginary weight), including for a real-scalar run.
template<scalar S>
void SpectrumRealFreq<S>::savebins() {
  const auto fn = filename + ".bin";
  std::cout << " " << fn;
  std::ofstream Fbins = safe_open(fn, true); // true=binary!
  for (const auto &[e, w] : fspos.bins) {
    const auto [wr, wi] = reim(w);
    my_assert(e > 0.0);
    Fbins.write((char *)&e,  sizeof(double));
    Fbins.write((char *)&wr, sizeof(double));
    if (P.reim)
      Fbins.write((char *)&wi, sizeof(double));
  }
  for (const auto &[abse, w] : fsneg.bins) {
    const auto [wr, wi] = reim(w);
    const auto e = -abse;
    my_assert(e < 0.0); // attention!
    Fbins.write((char *)&e,  sizeof(double));
    Fbins.write((char *)&wr, sizeof(double));
    if (P.reim)
      Fbins.write((char *)&wi, sizeof(double));
  }
}

// Energy mesh for spectral functions
inline std::vector<double> make_mesh(const Params &P) {
  const double broaden_max = P.broaden_max;
  const double broaden_min = P.get_broaden_min();
  const double broaden_ratio = P.broaden_ratio;
  if (!std::isfinite(broaden_ratio) || broaden_ratio <= 1.0)
    throw std::invalid_argument("broaden_ratio must be finite and greater than 1.");
  if (!std::isfinite(broaden_max) || broaden_max <= 0.0)
    throw std::invalid_argument("broaden_max must be finite and greater than 0.");
  if (!std::isfinite(broaden_min) || broaden_min <= 0.0)
    throw std::invalid_argument("Effective broaden_min must be finite and greater than 0.");
  if (broaden_min >= broaden_max)
    throw std::invalid_argument("Effective broaden_min must be smaller than broaden_max.");
  std::vector<double> vecE; // Energies on the mesh
  for (double E = broaden_max; E > broaden_min; E /= broaden_ratio) vecE.push_back(E);
  return vecE;
}

template<scalar S>
void SpectrumRealFreq<S>::continuous() {
  using t_weight = weight_traits<S>;
  const double alpha  = P.alpha;
  const double omega0 = P.omega0 < 0.0 ? P.omega0_ratio * P.T : P.omega0;
  if (!std::isfinite(alpha) || alpha <= 0.0)
    throw std::invalid_argument("alpha must be finite and greater than 0.");
  if (!std::isfinite(omega0) || omega0 <= 0.0)
    throw std::invalid_argument("Effective omega0 must be finite and greater than 0.");
  Spikes<S> densitypos, densityneg;
  const auto vecE = make_mesh(P); // Energies on the mesh
  for (const auto E : vecE) {
    t_weight valpos{}, valneg{};
    for (const auto &[e, w] : fspos.bins) {
      my_assert(e > 0.0);
      valpos += w * BR_NEW(E, e, alpha, omega0);
      valneg += w * BR_NEW(-E, e, alpha, omega0);
    }
    for (const auto &[e, w] : fsneg.bins) {
      my_assert(e > 0.0); // attention!
      valneg += w * BR_NEW(-E, -e, alpha, omega0);
      valpos += w * BR_NEW(E, -e, alpha, omega0);
    }
    densitypos.emplace_back(E, valpos);
    densityneg.emplace_back(-E, valneg);
  }
  ranges::sort(densityneg, sortfirst());
  ranges::sort(densitypos, sortfirst());
  const auto fn = filename + ".dat";
  std::cout << " " << fn;
  std::ofstream Fdensity = safe_open(fn);
  densityneg.save(Fdensity, P.prec_xy, P.reim, P.clip_tol_imag);
  densitypos.save(Fdensity, P.prec_xy, P.reim, P.clip_tol_imag);
}

template<scalar S>
class GFMatsubara {
 private:
   const std::string name, algoname, filename;
   const Params &P;
   Matsubara<S> results;
 public:
   GFMatsubara(const std::string &name_, const std::string &algoname_, const std::string &filename_, gf_type gt, const Params &P_) :
     name(name_), algoname(algoname_), filename(filename_), P(P_), results(P_.mats, gt, P_.T) {}
   void merge(const ChainMatsubara<S> &cm) {
     results.merge(cm.m);
   }
   void save() {
     color_print(P.pretty_out, fmt::emphasis::bold, "GF Matsubara: {} {} -> {}\n", name, algoname, filename);
     results.save(safe_open(filename + ".dat"), P.prec_xy, P.clip_tol_imag);
   }
};

template<scalar S>
class TempDependence {
 private:
   const std::string name, algoname, filename;
   const Params &P;
   Spikes<S> results;
 public:
   TempDependence(const std::string &name_, const std::string &algoname_, const std::string &filename_, const Params &P_) :
     name(name_), algoname(algoname_), filename(filename_),  P(P_) {}
   void merge(const ChainTempDependence<S> &ctd) {
     std::copy(ctd.values.cbegin(), ctd.values.cend(), std::back_inserter(results));
   }
   void save() {
     color_print(P.pretty_out, fmt::emphasis::bold, "Temperature dependence: {} {} -> {}\n", name, algoname, filename);
     ranges::sort(results, sortfirst());
     results.save(safe_open(filename + ".dat"), P.prec_xy, P.reim, P.clip_tol_imag);
   }
};

} // namespace

#endif
