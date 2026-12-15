#ifndef NRGLJUBLJANA_INIT_MODEL_DESCRIPTION_HPP
#define NRGLJUBLJANA_INIT_MODEL_DESCRIPTION_HPP

#include <cstddef>
#include <string>
#include <vector>

namespace NRG::Initializer {

// The conduction channels and the impurity orbitals of a model, the orbitals in the order of the seed: those of
// impuritybasis ("d[1]", "a[]"), or the declared d[], a[], b[] without it.
struct ModelDescription {
  std::size_t channels;
  std::vector<std::string> impurity_orbitals;
};

} // namespace NRG::Initializer

#endif
