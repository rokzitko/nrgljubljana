#ifndef _tools_common_mesh_range_hpp_
#define _tools_common_mesh_range_hpp_

#include <algorithm>
#include <cmath>
#include <functional>
#include <utility>
#include <vector>

namespace NRG::Tools {

// Default upper limit of the frequency mesh of a broadened spectrum. The mesh extends to at least twice the highest frequency
// of the spectrum, where the tail of the log-Gaussian is small. Bins with less than 1e-6 of the total absolute weight at the
// upper end are disregarded. The limit is increased by powers of the mesh ratio, so that a mesh that starts from it has the
// same points below the original limit.
inline double extended_mesh_limit(const double limit, const double ratio, const std::vector<double> &frequencies,
                                  const std::vector<double> &weights) {
  std::vector<std::pair<double, double>> bins(frequencies.size());
  double total = 0.0;
  for (std::size_t i = 0; i < frequencies.size(); ++i) {
    bins[i] = {std::abs(frequencies[i]), std::abs(weights[i])};
    total += bins[i].second;
  }
  if (!(std::isfinite(total) && total > 0.0) || !(std::isfinite(ratio) && ratio > 1.0)) return limit;
  std::sort(bins.begin(), bins.end(), std::greater<>());
  double sum = 0.0, highest = 0.0;
  for (const auto &[frequency, weight] : bins) {
    sum += weight;
    highest = frequency;
    if (sum > 1e-6 * total) break;
  }
  if (!(std::isfinite(highest) && 2.0 * highest > limit)) return limit;
  return limit * std::pow(ratio, std::ceil(std::log(2.0 * highest / limit) / std::log(ratio)));
}

} // namespace NRG::Tools

#endif
