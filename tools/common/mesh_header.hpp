#ifndef _tools_common_mesh_header_hpp_
#define _tools_common_mesh_header_hpp_

#include <cmath>
#include <fstream>
#include <map>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>

namespace NRG::Tools {

// The parameters on which the tables GSOL*.dat and FSOL*.dat depend in addition to the hybridization function. adapt
// writes them in the first line of each table, for example "# Lambda=2 bandrescale=1 adapt=false boundary=0", and the
// programs that read the tables compare them with their own parameters. boundary is zero if there is no hard gap.
struct MeshHeader {
  double Lambda = 2.0, bandrescale = 1.0;
  bool adapt = false;
  double boundary = 0.0;

  [[nodiscard]] static std::string number(const double x) {
    std::ostringstream text;
    for (int precision = 15; precision <= 17; ++precision) {
      text.str("");
      text.precision(precision);
      text << x;
      if (std::stod(text.str()) == x) break;
    }
    return text.str();
  }

  [[nodiscard]] std::map<std::string, std::string> entries() const {
    return {{"Lambda", number(Lambda)}, {"bandrescale", number(bandrescale)}, {"adapt", adapt ? "true" : "false"}, {"boundary", number(boundary)}};
  }

  [[nodiscard]] std::string line() const {
    const auto e = entries();
    return "# Lambda=" + e.at("Lambda") + " bandrescale=" + e.at("bandrescale") + " adapt=" + e.at("adapt") + " boundary=" + e.at("boundary");
  }

  // Tables of other origin can lack the first line. Returns false if there is nothing to compare.
  [[nodiscard]] bool check(const std::string &filename) const {
    std::ifstream input(filename);
    std::string first;
    std::getline(input, first);
    if (!first.starts_with("# Lambda=")) return false;
    const auto expected = entries();
    std::istringstream fields(first.substr(1));
    for (std::string field; fields >> field;) {
      const auto separator = field.find('=');
      const auto name = field.substr(0, separator);
      const auto known = expected.find(name);
      if (separator == std::string::npos || known == expected.end()) continue;
      const auto value = field.substr(separator + 1);
      if (value != known->second)
        throw std::runtime_error(filename + " was calculated with " + name + "=" + value + ", but " + name + "=" + known->second
                                 + " now. Run adapt again for both signs of the energy.");
    }
    return true;
  }
};

} // namespace NRG::Tools

#endif
