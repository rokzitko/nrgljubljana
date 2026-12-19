#include "self_energy_internal.hpp"
#include <Eigen/LU>
#include <algorithm>
#include <cmath>
#include <numbers>

namespace NRG::Workflow {

using namespace detail;
namespace num = NRG::Numerics;

Estimator estimator(std::string_view name) {
  if (name == "fg") return Estimator::fg;
  if (name == "fg-right") return Estimator::fg_right;
  if (name == "ifg") return Estimator::ifg;
  if (name == "ifg-im") return Estimator::ifg_im;
  if (name == "ifg-crossover") return Estimator::ifg_crossover;
  throw std::invalid_argument("Unknown self-energy estimator: " + std::string(name));
}

ProcessingOrder processing_order(std::string_view name) {
  if (name == "discrete-per-z") return ProcessingOrder::discrete_per_z;
  if (name == "discrete-averaged") return ProcessingOrder::discrete_averaged;
  if (name == "continuous-per-z") return ProcessingOrder::continuous_per_z;
  if (name == "continuous-averaged") return ProcessingOrder::continuous_averaged;
  throw std::invalid_argument("Unknown self-energy order: " + std::string(name));
}

CorrelatorSpectrum detail::pooled(std::span<const CorrelatorSpectrum> input) {
  if (input.empty()) throw std::invalid_argument("No input twists.");
  const std::size_t n = input.front().orbitals;
  matrix(input.front().hartree, n);
  Matrix h = Matrix::Zero(n, n);
  std::map<double, Matrix> bins;
  for (const auto &s : input) {
    if (s.orbitals != n) throw std::invalid_argument("Twist dimensions differ.");
    h += matrix(s.hartree, n);
    for (const auto &[e, w] : s.poles) {
      if (!std::isfinite(e)) throw std::invalid_argument("Invalid pole energy.");
      auto [it, fresh] = bins.try_emplace(e, 2*n, 2*n);
      if (fresh) it->second.setZero();
      it->second += matrix(w, 2*n);
    }
  }
  const auto count = static_cast<double>(input.size());
  CorrelatorSpectrum result{input.front().orbitals, flatten(h / count), {}};
  for (const auto &[e, w] : bins)
    if (!empty_weight(w)) result.poles.push_back({e, flatten(w / count)});
  return result;
}

namespace {

bool reconstruct(Estimator method) {
  return method == Estimator::ifg_im || method == Estimator::ifg_crossover;
}

FdmMatrix point(Estimator method, unsigned n, std::span<const Complex> h, std::span<const Complex> g,
                std::span<const Complex> l, std::span<const Complex> r, std::span<const Complex> i) {
  if (method == Estimator::ifg) return symmetric_self_energy(n, h, g, l, r, i);
  if (method != Estimator::fg && method != Estimator::fg_right)
    throw std::invalid_argument("Imaginary-part estimators require a continuous real-frequency mesh.");
  const bool left = method == Estimator::fg;
  Matrix lhs = matrix(g, n), rhs = matrix(left ? l : r, n);
  if (left) {
    lhs.transposeInPlace();
    rhs.transposeInPlace();
  }
  const Eigen::FullPivLU<Matrix> lu(lhs);
  if (!lu.isInvertible()) throw std::runtime_error("Singular G in FG estimator.");
  Matrix value = lu.solve(rhs);
  if (left) value.transposeInPlace();
  return flatten(value);
}

FdmMatrix retarded(const std::vector<SpectralPole> &poles, std::size_t index, const std::vector<double> &mesh,
                   const SelfEnergyOptions &options) {
  auto b = options.broadening;
  const auto thermal = b.final_derfd_gamma;
  if (options.piecewise_thermal) b.final_derfd_gamma.reset();
  FdmMatrix result(mesh.size());
  for (const bool imaginary : {false, true}) {
    num::SpectrumBins bins;
    for (const auto &p : poles) {
      const auto w = imaginary ? p.weight[index].imag() : p.weight[index].real();
      if (w != 0.) bins.push_back({p.energy, w});
    }
    if (imaginary && bins.empty()) continue;
    auto a = num::broaden({bins}, mesh, b);
    if (options.piecewise_thermal && thermal) thermal_convolution(a, *thermal * b.temperature, b.jobs);
    const auto kk = num::kramers_kronig(a, b.jobs);
    for (std::size_t k = 0; k < mesh.size(); ++k)
      result[k] -= std::numbers::pi * Complex{kk.y[k], a.y[k]} * (imaginary ? Complex{0., 1.} : Complex{1.});
  }
  return result;
}

FdmMatrix continuous(const CorrelatorSpectrum &s, const std::vector<double> &omega, const SelfEnergyOptions &options) {
  const std::size_t n = s.orbitals;
  FdmResult data;
  data.orbitals = s.orbitals;
  data.hartree = s.hartree;
  data.omega = omega;
  for (auto *block : {&data.green, &data.left, &data.right, &data.composite}) block->resize(n*n*omega.size());
  for (std::size_t i = 0; i < 2*n; ++i)
    for (std::size_t j = 0; j < 2*n; ++j) {
      auto &target = i < n ? (j < n ? data.green : data.right) : (j < n ? data.left : data.composite);
      const auto values = retarded(s.poles, i*2*n+j, omega, options);
      for (std::size_t k = 0; k < omega.size(); ++k) target[k*n*n+(i%n)*n+j%n] = values[k];
    }
  return estimate_self_energy(data, options);
}

} // namespace

FdmMatrix evaluate_self_energy(const CorrelatorSpectrum &s, Complex frequency, Estimator method) {
  const std::size_t n = s.orbitals;
  matrix(s.hartree, n);
  Matrix m = Matrix::Zero(2*n, 2*n);
  if (!std::isfinite(std::abs(frequency))) throw std::invalid_argument("Invalid probe frequency.");
  for (const auto &[e, w] : s.poles) {
    if (!std::isfinite(e) || frequency == e) throw std::invalid_argument("Invalid pole or probe on an input pole.");
    m += matrix(w, 2*n) / (frequency - e);
  }
  return point(method, s.orbitals, s.hartree, flatten(m.topLeftCorner(n,n)), flatten(m.bottomLeftCorner(n,n)),
               flatten(m.topRightCorner(n,n)), flatten(m.bottomRightCorner(n,n)));
}

FdmMatrix estimate_self_energy(const FdmResult &s, const SelfEnergyOptions &options) {
  const auto n = s.orbitals;
  matrix(s.hartree, n);
  const auto stride = s.hartree.size();
  const auto method = options.method;
  const bool kk = reconstruct(method);
  if (s.omega.empty() || !options.broadening.jobs) throw std::invalid_argument("Empty self-energy mesh or no workers.");
  for (std::size_t k = 0; k < s.omega.size(); ++k)
    if (!std::isfinite(s.omega[k]) || (k && s.omega[k] <= s.omega[k-1])) throw std::invalid_argument("Invalid self-energy mesh.");
  if ((kk || options.clip) && n != 1) throw std::invalid_argument("Imaginary-part estimators and clipping require scalar data.");
  if (options.clip && (!std::isfinite(*options.clip) || *options.clip < 0.)) throw std::invalid_argument("Invalid damping floor.");
  const double c = options.crossover, w = options.width;
  if (method == Estimator::ifg_crossover && !(c/w > 0. && w > 1. && std::isfinite(c*w)))
    throw std::invalid_argument("Invalid crossover interval.");
  for (const auto *v : {&s.green, &s.left, &s.right, &s.composite})
    if (v->size() != stride*s.omega.size() || std::any_of(v->begin(), v->end(), [](Complex x) { return !std::isfinite(std::abs(x)); }))
      throw std::invalid_argument("Missing or nonfinite correlator samples.");
  FdmMatrix result;
  num::Table im{s.omega, {}};
  for (std::size_t k = 0; k < s.omega.size(); ++k) {
    const auto block = [&](const FdmMatrix &m) { return std::span(m).subspan(k*stride, stride); };
    if (!kk) {
      const auto v = point(method, n, s.hartree, block(s.green), block(s.left), block(s.right), block(s.composite));
      result.insert(result.end(), v.begin(), v.end());
    } else {
      const auto g = s.green[k], l = s.left[k], r = s.right[k], i = s.composite[k];
      double weight = 0.;
      if (method == Estimator::ifg_crossover) {
        const auto x = std::abs(s.omega[k]);
        const auto t = x <= c/w ? 0. : x >= c*w ? 1. : std::clamp(0.5 * (1. + (std::log(x)-std::log(c))/std::log(w)), 0., 1.);
        weight = std::clamp(t*t*t*(10. + t*(-15. + 6.*t)), 0., 1.);
      }
      double damping = 0.;
      if (weight > 0.) {
        if (g == Complex{}) throw std::runtime_error("Invalid impurity Green function");
        damping = weight * (i - l/g*r).imag();
      }
      if (weight < 1.) {
        if (g.imag() == 0.) throw std::runtime_error("Zero imaginary Green function");
        damping += (1. - weight) * (i.imag() - l.imag()/g.imag()*r.imag());
      }
      if (!std::isfinite(damping)) throw std::runtime_error("Nonfinite imaginary self-energy.");
      result.emplace_back(0., damping);
    }
    if (options.clip) result.back().imag(std::min(result.back().imag(), -*options.clip));
    if (kk) im.y.push_back(result.back().imag());
  }
  if (kk) {
    auto re = num::kramers_kronig(im, options.broadening.jobs);
    for (std::size_t k = 0; k < result.size(); ++k) result[k].real(re.y[k] + s.hartree[0].real());
  }
  return result;
}

SelfEnergyResult calculate_self_energy(const std::vector<CorrelatorSpectrum> &twists, const std::vector<double> &omega,
                                      const SelfEnergyOptions &options) {
  if (twists.empty()) throw std::invalid_argument("No input twists.");
  const auto order = options.order;
  const bool discrete = order == ProcessingOrder::discrete_per_z || order == ProcessingOrder::discrete_averaged;
  const bool average_first = order == ProcessingOrder::continuous_averaged || order == ProcessingOrder::discrete_averaged;
  if (!discrete && order != ProcessingOrder::continuous_per_z && order != ProcessingOrder::continuous_averaged)
    throw std::invalid_argument("Invalid self-energy processing order.");
  if (options.piecewise_thermal && !options.broadening.final_derfd_gamma)
    throw std::invalid_argument("Piecewise thermal convolution requires a thermal width.");
  if (!discrete && omega.empty()) throw std::invalid_argument("Continuous estimators require a frequency mesh.");
  if (discrete && options.clip) throw std::invalid_argument("Apply any damping floor after discrete reconstruction.");
  const auto stride = twists.front().hartree.size();
  SelfEnergyResult result;
  result.values.resize(stride*omega.size());
  const auto count = average_first ? std::size_t{1} : twists.size();
  for (std::size_t k = 0; k < count; ++k) {
    if (twists[k].orbitals != twists.front().orbitals) throw std::invalid_argument("Twist dimensions differ.");
    const auto group = average_first ? std::span(twists) : std::span(twists).subspan(k, 1);
    try {
      if (discrete) {
        result.expansions.push_back(discrete_self_energy(average_first ? pooled(group) : twists[k], options.method,
                                                         options.broadening.jobs));
      } else {
        const auto values = continuous(pooled(group), omega, options);
        for (std::size_t j = 0; j < values.size(); ++j) result.values[j] += values[j] / static_cast<double>(count);
      }
    } catch (const std::exception &e) {
      throw std::runtime_error((average_first ? "Pooled input: " : "Twist " + std::to_string(k+1) + ": ") + e.what());
    }
  }
  if (discrete && !omega.empty()) {
    FdmMatrix h(stride);
    std::vector<SpectralPole> poles;
    for (const auto &expansion : result.expansions) {
      for (std::size_t j = 0; j < stride; ++j) h[j] += expansion.constant[j] / static_cast<double>(count);
      for (auto p : expansion.poles) {
        for (auto &v : p.weight) v /= static_cast<double>(count);
        poles.push_back(std::move(p));
      }
    }
    for (std::size_t j = 0; j < stride; ++j) {
      const auto values = retarded(poles, j, omega, options);
      for (std::size_t k = 0; k < omega.size(); ++k) result.values[k*stride+j] = h[j] + values[k];
    }
  }
  for (const auto v : result.values)
    if (!std::isfinite(v.real()) || !std::isfinite(v.imag())) throw std::runtime_error("Nonfinite self-energy result.");
  return result;
}

} // namespace NRG::Workflow
