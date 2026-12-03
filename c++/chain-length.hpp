#ifndef _chain_length_hpp_
#define _chain_length_hpp_

#include <map>
#include <optional>
#include <string>

namespace NRG {

unsigned resolve_wilson_chain_length(const std::map<std::string, std::string> &param_section,
                                    std::optional<unsigned> fallback = std::nullopt);
unsigned resolve_seed_chain_length(const std::map<std::string, std::string> &param_section);

} // namespace NRG

#endif
