#include "chain-length.hpp"

#include <cmath>
#include <limits>
#include <locale>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <string_view>

#include "basicio.hpp"

namespace NRG {
namespace {

unsigned resolve_length(const std::map<std::string, std::string> &param_section, const std::optional<unsigned> fallback,
                        const bool allow_zero) {
  const bool has_nmax = param_section.contains("Nmax");
  const bool has_tmin = param_section.contains("Tmin");
  if (has_nmax && has_tmin) throw std::runtime_error("Specify either Nmax or Tmin, not both!");

  std::string nmax;
  if (has_nmax) {
    nmax = strip_whitespace(param_section.at("Nmax"));
    auto digits = std::string_view(nmax);
    if (digits.starts_with('-')) digits.remove_prefix(1);
    if (digits.empty() || digits.find_first_not_of("0123456789") != std::string_view::npos)
      throw std::runtime_error("Nmax must be an integer: " + nmax);
  }

  const auto numeric = [&](const std::string &name, double default_value = 0.0) {
    const auto entry = param_section.find(name);
    if (entry == param_section.end()) return default_value;
    const auto text = strip_whitespace(entry->second);
    static const std::regex number(R"([+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?)");
    std::istringstream input(text);
    input.imbue(std::locale::classic());
    double value = 0;
    const bool decimal = std::regex_match(text, number);
    if (decimal) input >> value;
    // libc++ sets failbit for underflow, even for representable subnormals or a value rounded to the minimum normal.
    const bool underflow = input.fail() && input.eof() && !input.bad() && std::abs(value) <= std::numeric_limits<double>::min();
    if (!decimal || (input.fail() && !underflow) || !std::isfinite(value))
      throw std::runtime_error(name + " must be a finite number: " + text);
    if (value == 0 && text.substr(0, text.find_first_of("eE")).find_first_of("123456789") != std::string::npos)
      throw std::runtime_error("Numeric underflow in " + name);
    return value;
  };

  double tmin = 0.0;
  if (has_tmin) tmin = numeric("Tmin");
  else if (param_section.contains("T") && param_section.contains("Tmin_ratio")) {
    const double temperature = numeric("T");
    const double ratio = numeric("Tmin_ratio");
    if (temperature > 0 && ratio > 0) {
      tmin = temperature * ratio;
      if (!std::isfinite(tmin) || tmin <= 0)
        throw std::runtime_error("T*Tmin_ratio must be a finite representable number");
    }
  }

  if (tmin > 0) {
    const double lambda = numeric("Lambda", 2.0);
    if (lambda <= 1.0) throw std::runtime_error("Lambda must be greater than 1");
    const double z = numeric("z", 1.0);
    if (!(0.0 < z && z <= 1.0)) throw std::runtime_error("z must satisfy 0 < z <= 1");
    const double bandrescale = numeric("bandrescale", 1.0);
    if (bandrescale <= 0.0) throw std::runtime_error("bandrescale must be positive");
    const auto discretization = param_section.contains("discretization") ? strip_whitespace(param_section.at("discretization")) : "Z";
    const char scheme = discretization.empty() ? '\0' : discretization.front();
    if (scheme != 'C' && scheme != 'Y' && scheme != 'Z')
      throw std::runtime_error("Unknown discretization: " + discretization);

    const double prefactor = scheme == 'Y' ? (1.0 + 1.0 / lambda) / 2.0 : (1.0 - 1.0 / lambda) / std::log(lambda);
    const double sc0 = prefactor * std::pow(lambda, 1.0 - z);
    unsigned resolved = 0;
    while (true) {
      // Keep the scalar operation order and inclusive threshold. Reassociation,
      // logarithmic inversion or pre-multiplying bandrescale changes boundaries.
      const double scale = sc0 * std::pow(lambda, -static_cast<double>(resolved) / 2.0) * bandrescale;
      if (!std::isfinite(scale)) throw std::runtime_error("Wilson scale is not finite");
      if (scale < tmin) break;
      if (++resolved >= 999) throw std::runtime_error("Tmin resolves to Nmax >= 999, unsupported by nrginit");
    }
    if (resolved == 0) throw std::runtime_error("Tmin is above the first Wilson scale and resolves to Nmax=0");
    return resolved;
  }

  if (!has_nmax && !has_tmin && fallback) return *fallback;
  if (!has_nmax) throw std::runtime_error("Specify Nmax, a positive Tmin, or positive T and Tmin_ratio");
  // Range-check only the effective Nmax; a positive ratio cutoff can override
  // even an arbitrarily long integer, but cannot override malformed syntax.
  const auto first = nmax.find_first_not_of('0');
  nmax.erase(0, first == std::string::npos ? nmax.size() - 1 : first);
  if (nmax.size() > 3 || nmax.front() == '-' || (!allow_zero && nmax == "0") || nmax == "999") {
    const auto minimum = allow_zero ? "0" : "1";
    throw std::runtime_error(std::string("Nmax must be an integer in the range ") + minimum + "..998: " + nmax);
  }
  return static_cast<unsigned>(std::stoul(nmax));
}

} // namespace

unsigned resolve_wilson_chain_length(const std::map<std::string, std::string> &param_section, const std::optional<unsigned> fallback) {
  return resolve_length(param_section, fallback, false);
}

unsigned resolve_seed_chain_length(const std::map<std::string, std::string> &param_section) {
  return resolve_length(param_section, std::nullopt, true);
}

} // namespace NRG
