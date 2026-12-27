// bath_settings.hpp - checks of the settings of the bath that the initializers and the tools have in common

#ifndef NRG_TOOLS_COMMON_BATH_SETTINGS_HPP
#define NRG_TOOLS_COMMON_BATH_SETTINGS_HPP

#include <map>
#include <stdexcept>
#include <string>

namespace NRG::Tools {

// nrgchain, and instantiate with a template of nrginit. The initializers use band=flat by default, and these programs
// would need the tables of adapt instead; without a default the same param never gives two different baths.
inline void require_band(const std::map<std::string, std::string> &parameters) {
  if (!parameters.contains("band"))
    throw std::invalid_argument("param: band is not set. Set band=flat for a flat band, or band=asymode for a tabulated hybridization function "
                                "(dos and the tables FSOL.dat and FSOLNEG.dat of adapt).");
}

// A flat band would silently replace the tabulated hybridization function.
inline void refuse_dos_with_flat_band(const std::map<std::string, std::string> &parameters) {
  const auto band = parameters.find("band");
  if (band != parameters.end() && band->second != "flat" && band->second != "flat_with_bulk_field") return;
  if (parameters.contains("dos"))
    throw std::invalid_argument("param: dos has no effect for a flat band" + std::string(band == parameters.end() ? ", the default of band" : "") +
                                ". Set band=asymode for a tabulated hybridization function, or remove dos.");
}

// Zero is a valid value: the mesh without a gap.
inline void require_gap_edge(const bool hardgap, const bool boundary_given) {
  if (hardgap && !boundary_given)
    throw std::invalid_argument("param: hardgap=true requires boundary, the edge of the gap in units of the half-bandwidth.");
}

} // namespace NRG::Tools

#endif
