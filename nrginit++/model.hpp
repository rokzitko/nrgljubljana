#ifndef NRGLJUBLJANA_INIT_MODEL_HPP
#define NRGLJUBLJANA_INIT_MODEL_HPP

#include "seed.hpp"
#include "parameter_sections.hpp"

#include <functional>
#include <string_view>
#include <vector>

namespace NRG {
class Params;
}

namespace NRG::Initializer {

struct Model {
  SeedLayout layout;
  Wolfram::Value hamiltonian;
  PairingTables pairing;
  std::vector<Observable> observables;
};

std::string read_text(const std::filesystem::path &path);
using PrepareChain = std::function<const SeedChain &(std::size_t channels)>;
Model evaluate_model(const ParameterSection &settings, const ParameterSection &extra, const Params &params,
                     const PrepareChain &chain_for = {}, bool complex_data = false, std::optional<int> floquet_cutoff = {});

} // namespace NRG::Initializer

#endif
