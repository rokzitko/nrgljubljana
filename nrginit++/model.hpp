#ifndef NRGLJUBLJANA_INIT_MODEL_HPP
#define NRGLJUBLJANA_INIT_MODEL_HPP

#include "model-description.hpp"
#include "impurity_subsystem.hpp"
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
  std::optional<ImpuritySubsystem> impurity{};
  std::vector<std::string> notes{}; // Warnings and information for the user.
};

std::string read_text(const std::filesystem::path &path);
using PrepareChain = std::function<const SeedChain &(std::size_t channels)>;
// Without chain_for, the symbolic Hamiltonian of a template (options=GENERATE_TEMPLATE).
Model evaluate_model(const ParameterSection &settings, const ParameterSection &extra, const Params &params,
                     const PrepareChain &chain_for = {}, bool complex_data = false, std::optional<int> floquet_cutoff = {});
// Evaluates the model as evaluate_model does, up to the layout of the seed, with its parameters unbound and without
// observables. The model need not assign H.
ModelDescription describe_model(const ParameterSection &settings, const ParameterSection &extra, const Params &params);

} // namespace NRG::Initializer

#endif
