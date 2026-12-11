#ifndef NRGLJUBLJANA_INIT_INITIALIZE_HPP
#define NRGLJUBLJANA_INIT_INITIALIZE_HPP

#include "model-description.hpp"

#include <string>

namespace NRG::Initializer {

// Reads param in the current directory and writes data there (with dhdz.in for adaptive broadening), or data.in
// and its companion matrices with options=GENERATE_TEMPLATE. Returns the name of the main file written.
std::string initialize();

// Reads param in the current directory and describes its model (describe_model); writes nothing.
ModelDescription describe();

} // namespace NRG::Initializer

#endif
