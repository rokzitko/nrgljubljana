#ifndef NRG_BROADEN_ADAPTIVE_HPP
#define NRG_BROADEN_ADAPTIVE_HPP

#include <algorithm>
#include <array>
#include <limits>
#include <map>
#include <span>
#include <string>
#include <vector>

#include "broadening_core.hpp"
#include "spectrum_file.hpp"

namespace NRG::Broaden {

class AdaptiveSpectrum {
  static constexpr double log_cutoff = 8.0;
  struct LogPeak { double log_frequency, weight; };
  struct Group {
    double width;
    std::vector<LogPeak> peaks;
  };
  struct LinearSource {
    std::vector<double> points, density;
  };
  std::map<std::pair<double, double>, double> weights;
  std::array<std::vector<Group>, 2> groups;
  std::vector<double> twists;
  SpectrumFile::Run run{};
  std::string name;
  bool imaginary = false;
  double elastic = 0.0;
  double narrowest = std::numeric_limits<double>::infinity();

  [[nodiscard]] double density(double omega) const {
    if (omega == 0.0) return 0.0;
    const auto log_frequency = std::log(std::abs(omega));
    double density = 0.0;
    for (const auto &[width, peaks] : groups[omega > 0.0]) {
      const auto center = log_frequency - width * (width / 4.0);
      const auto low = center - log_cutoff * width;
      const auto high = center + log_cutoff * width;
      if (low > peaks.back().log_frequency || high < peaks.front().log_frequency) continue;
      auto it = std::ranges::lower_bound(peaks, low, {}, &LogPeak::log_frequency);
      double sum = 0.0;
      for (; it != peaks.end() && it->log_frequency <= high; ++it) {
        const auto x = (center - it->log_frequency) / width;
        sum += it->weight * std::exp(-x * x);
      }
      density += sum / width;
    }
    return (density / Broadening::sqrt_pi) / std::abs(omega);
  }

  // On an equally spaced log grid, consecutive Gaussian samples differ by a geometric ratio whose
  // successive values themselves form a geometric sequence. Restart it at each tile to limit roundoff.
  static void add_log_peaks(const Group &group, double first, double step, std::span<double> sum) {
    const auto &[width, peaks] = group;
    const auto shift = width * (width / 4.0);
    const auto radius = log_cutoff * width;
    const auto h = step / width;
    constexpr size_t lanes = 4;
    const auto lane_step = lanes * h;
    const auto ratio_step = std::exp(-2.0 * lane_step * lane_step);
    const auto high = first + (sum.size() - 1) * step - shift + radius;
    auto peak = std::ranges::lower_bound(peaks, first - shift - radius, {}, &LogPeak::log_frequency);
    for (; peak != peaks.end() && peak->log_frequency <= high; ++peak) {
      const auto center = peak->log_frequency + shift;
      const auto index = [&](double x) { return static_cast<size_t>(std::clamp(x, 0.0, double(sum.size()))); };
      auto begin = index(std::ceil((center - radius - first) / step));
      const auto end = index(std::floor((center + radius - first) / step) + 1.0);
      if (begin >= end) continue;
      const auto x = (std::fma(double(begin), step, first) - center) / width;
      const auto scale = peak->weight / width;
      std::array<double, lanes> values, ratios;
      for (size_t lane = 0; lane < lanes; ++lane) {
        const auto y = x + lane * h;
        values[lane] = std::exp(-y * y);
        ratios[lane] = std::exp(-2.0 * lane_step * (y + 0.5 * lane_step));
      }
      for (; begin + lanes <= end; begin += lanes) {
        for (size_t lane = 0; lane < lanes; ++lane) {
          sum[begin + lane] += scale * values[lane];
          values[lane] *= ratios[lane];
          ratios[lane] *= ratio_step;
        }
      }
      for (size_t lane = 0; begin + lane < end; ++lane) sum[begin + lane] += scale * values[lane];
    }
  }

  [[nodiscard]] LinearSource linear_source(double extent, size_t jobs) const {
    if (!(extent > 0.0) || !std::isfinite(extent)) throw std::invalid_argument("Invalid adaptive convolution extent.");
    double minimum = std::numeric_limits<double>::infinity();
    for (const auto &by_sign : groups)
      for (const auto &[width, peaks] : by_sign)
        minimum = std::min(minimum, peaks.front().log_frequency + width * (width / 4.0 - log_cutoff));
    const auto highest = std::log(extent);
    if (minimum >= highest) return {{0.0}, {0.0}};
    const auto step = std::log(mesh_ratio());
    const auto lowest = std::max(std::log(std::numeric_limits<double>::min()), minimum - 2.0 * step);
    const auto samples = 1.0 + std::ceil((highest - lowest) / step);
    LinearSource source;
    if (!(samples > 0.0) || samples >= double(source.points.max_size() / 2))
      throw std::length_error("Unrepresentable adaptive convolution mesh size.");
    const auto count = static_cast<size_t>(samples);
    source.points.resize(2 * count + 1);
    source.density.resize(source.points.size());
    constexpr size_t tile_size = 2048;
    const auto tiles = (count + tile_size - 1) / tile_size;
    Tools::for_each_index(2 * tiles, jobs, [&](size_t tile) {
      const auto sign = tile / tiles;
      const auto begin = (tile % tiles) * tile_size;
      const auto size = std::min(tile_size, count - begin);
      const auto first = std::fma(double(begin) - double(count - 1), step, highest);
      std::array<double, tile_size> sum{};
      for (const auto &group : groups[sign]) add_log_peaks(group, first, step, std::span(sum).first(size));
      for (size_t i = 0; i < size; ++i) {
        const auto omega = std::exp(std::fma(double(i), step, first));
        const auto index = sign == 0 ? count - 1 - begin - i : count + 1 + begin + i;
        source.points[index] = sign == 0 ? -omega : omega;
        source.density[index] = sum[i] / Broadening::sqrt_pi / omega;
      }
    });
    return source;
  }

 public:
  void add(const SpectrumFile::Spectrum &spectrum, const std::string &path, size_t component) {
    if (!spectrum.run || !spectrum.adaptive || component == 0 || component >= spectrum.columns())
      throw std::invalid_argument(path + ": missing adaptive component or run metadata");
    const auto &input = *spectrum.run;
    if (!(input.z > 0.0 && input.z <= 1.0 && input.lambda > 1.0 && input.temperature > 0.0 && input.bandrescale > 0.0))
      throw std::invalid_argument(path + ": invalid adaptive run metadata");
    if (twists.empty()) {
      run = input;
      name = spectrum.name;
      imaginary = spectrum.imaginary;
    } else if (name != spectrum.name || run.lambda != input.lambda || run.temperature != input.temperature ||
               run.bandrescale != input.bandrescale || imaginary != spectrum.imaginary) {
      throw std::invalid_argument(path + ": adaptive spectrum metadata differs across z runs");
    }
    twists.push_back(input.z);
    const auto &bins = spectrum.sensitivities.bins;
    const auto columns = spectrum.columns() + 1;
    const auto cap = std::max(0.01, 8.0 * std::log(run.lambda));
    const auto margin = cap * (8.0 * std::numeric_limits<double>::epsilon());
    for (size_t i = 0; i < bins.size(); i += columns) {
      const auto frequency = bins[i], sensitivity = bins[i+1];
      if (frequency == 0.0 || sensitivity < 0.01 || sensitivity > cap + margin)
        throw std::invalid_argument(path + ": invalid adaptive bin frequency or sensitivity");
      weights[{frequency, sensitivity}] += bins[i + component + 1];
    }
    elastic += spectrum.sensitivities.elastic[component - 1];
  }

  void prepare(double alpha, double temperature, double low, double high, bool nonnegative, bool negative,
               std::vector<double> &frequencies, std::vector<double> &sums) {
    if (!std::isfinite(alpha) || !(alpha > 0.0) || !std::isfinite(temperature) ||
        std::abs(temperature - run.temperature) > 1e-12 * run.temperature)
      throw std::invalid_argument("Adaptive broadening needs finite alpha and the temperature recorded in the spectrum.");
    std::ranges::sort(twists);
    const auto count = twists.size();
    const auto spacing = 1.0 / count;
    for (size_t i = 0; i < count; ++i) {
      const auto gap = i + 1 < count ? twists[i+1] - twists[i] : 1.0 + twists.front() - twists.back();
      if (std::abs(gap - spacing) > 1e-6 * spacing)
        throw std::invalid_argument("Adaptive broadening requires a complete, uniformly spaced z cycle.");
    }

    std::array<std::map<double, std::vector<LogPeak>>, 2> sorted;
    std::map<double, double> collapsed;
    for (const auto &[key, total] : weights) {
      const auto &[frequency, sensitivity] = key;
      if (std::abs(frequency) < low || std::abs(frequency) > high || (frequency > 0.0 ? !nonnegative : !negative) || total == 0.0)
        continue;
      const auto width = (alpha / count) * sensitivity;
      const auto weight = total / count;
      if (!(width > 0.0) || !std::isfinite(width * width) || !std::isfinite(weight))
        throw std::invalid_argument("Unrepresentable adaptive kernel width or weight.");
      sorted[frequency > 0.0][width].push_back({std::log(std::abs(frequency)), weight});
      collapsed[frequency] += weight;
      narrowest = std::min(narrowest, width);
    }
    weights.clear();
    for (size_t sign = 0; sign < sorted.size(); ++sign)
      for (auto &[width, peaks] : sorted[sign]) {
        // The frequency and negative-frequency grids have opposite signs.
        if (sign == 0) std::ranges::reverse(peaks);
        groups[sign].push_back({width, std::move(peaks)});
      }
    elastic = nonnegative && low <= 0.0 && high >= 0.0 ? elastic / count : 0.0;
    if (!std::isfinite(elastic)) throw std::invalid_argument("Unrepresentable elastic weight.");
    if (elastic != 0.0) collapsed[0.0] = elastic;
    for (const auto &[frequency, weight] : collapsed) {
      frequencies.push_back(frequency);
      sums.push_back(weight);
    }
  }

  [[nodiscard]] double mesh_ratio() const {
    const auto ratio = std::exp(std::min(std::log(1.01), narrowest / 4.0));
    if (!(ratio > 1.0)) throw std::invalid_argument("The adaptive width is too small for a representable logarithmic mesh.");
    return ratio;
  }

  [[nodiscard]] double elastic_weight() const { return elastic; }

  [[nodiscard]] std::vector<double> evaluate(const std::vector<double> &mesh, size_t jobs) const {
    std::vector<double> values(mesh.size());
    Tools::for_each_index(mesh.size(), jobs, [&](size_t i) { values[i] = density(mesh[i]); });
    return values;
  }

  // Integrate the linearly interpolated first pass against the normalized linear kernel. Integrate each piece in
  // kernel-width units so the result does not depend on whether the output mesh samples a narrow peak.
  [[nodiscard]] std::vector<double> convolve(const std::vector<double> &mesh, double sigma, bool gaussian, size_t jobs) const {
    if (!(sigma > 0.0) || !std::isfinite(sigma)) throw std::invalid_argument("Invalid adaptive linear width.");
    if (mesh.empty()) return {};
    const auto cutoff = gaussian ? 8.0 : 38.0;
    const auto extent = std::max(std::abs(mesh.front()), std::abs(mesh.back())) + (cutoff + 1.0) * sigma;
    const auto [source_mesh, source_values] = linear_source(extent, jobs);
    const auto kernel = gaussian ? Core::gaussian_kernel : Core::derfd_kernel;
    constexpr std::array nodes{0.0694318442029737, 0.330009478207572, 0.669990521792428, 0.930568155797026};
    constexpr std::array coefficients{0.173927422568727, 0.326072577431273, 0.326072577431273, 0.173927422568727};
    std::vector<double> result(mesh.size());
    Tools::for_each_index(mesh.size(), jobs, [&, &source = source_mesh, &values = source_values](size_t i) {
      const auto x = mesh[i];
      double sum = elastic == 0.0 ? 0.0 : elastic * kernel(x, 0.0, sigma);
      const auto first = std::lower_bound(source.begin(), source.end(), x - cutoff * sigma) - source.begin();
      for (auto j = std::max<decltype(first)>(1, first); j < std::ssize(source) && source[j-1] < x + cutoff * sigma; ++j) {
        const auto a = std::max(-cutoff, (source[j-1] - x) / sigma);
        const auto b = std::min(cutoff, (source[j] - x) / sigma);
        if (a >= b) continue;
        const auto pieces = std::max(1, static_cast<int>(std::ceil(b - a)));
        const auto step = (b - a) / pieces;
        for (int p = 0; p < pieces; ++p)
          for (size_t n = 0; n < nodes.size(); ++n) {
            const auto u = a + (p + nodes[n]) * step;
            const auto t = std::clamp(std::fma(sigma, u, x - source[j-1]) / (source[j] - source[j-1]), 0.0, 1.0);
            sum += step * coefficients[n] * kernel(u, 0.0, 1.0) * std::lerp(values[j-1], values[j], t);
          }
      }
      result[i] = sum;
    });
    return result;
  }
};

} // namespace NRG::Broaden

#endif
