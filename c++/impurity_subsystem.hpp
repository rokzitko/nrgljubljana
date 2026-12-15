// The bare impurity in a native seed, shared by nrginit++ and nrg.
#ifndef NRG_IMPURITY_SUBSYSTEM_HPP
#define NRG_IMPURITY_SUBSYSTEM_HPP

#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include "misc.hpp"
#include "symmetry_traits.hpp"

namespace NRG {

struct ImpuritySubsystem {
  std::optional<int> two_spin; // absent: one spinful orbital; otherwise a single spin S, including a projected orbital
  static constexpr std::string_view header = " impurity_entanglement ";

  [[nodiscard]] std::string description() const { return two_spin ? "spin " + std::to_string(*two_spin) : "orbital"; }

  static ImpuritySubsystem parse(const std::string &text) {
    if (text == "orbital") return {};
    std::istringstream input(text);
    std::string kind, extra;
    int spin;
    if (!(input >> kind >> spin) || kind != "spin" || spin < 0 || spin > 12 || input >> extra)
      throw std::invalid_argument("Invalid impurity_entanglement header in data");
    return {spin};
  }

  // For a spin ket the projection index runs from m=S to m=-S. For spin 1/2 use the same operators
  // as for a singly occupied orbital, so either representation gives the same two-level density matrix.
  [[nodiscard]] std::vector<std::string> singlets(const SymmetryTraits &sym) const {
    if (two_spin) {
      if (!sym.field) return {}; // the spin density matrix is fixed by SU(2)
      if (*two_spin == 1) return {"Pu", "Pd"};
      std::vector<std::string> names;
      for (const auto i : range0(*two_spin + 1)) names.push_back("Pm" + std::to_string(i));
      return names;
    }
    std::vector<std::string> names{"P0", "P2"};
    if (sym.field) names.insert(names.end(), {"Pu", "Pd"});
    else names.push_back("P1");
    if (sym.pairing) names.push_back("pair_d");
    return names;
  }
};

} // namespace NRG

#endif
