// previous_seed.hpp - Removal of the solver input of an earlier run

#ifndef NRGLJUBLJANA_COMMON_PREVIOUS_SEED_HPP
#define NRGLJUBLJANA_COMMON_PREVIOUS_SEED_HPP

#include <filesystem>
#include <stdexcept>
#include <string>

namespace NRG::Tools {

// Called by the programs that write data, before the initialization: if it fails, nrg must not use the data of an earlier
// run. seed.vec and dhdz.in belong to that file. Not for templates (data.in).
inline void remove_previous_seed() {
  namespace fs = std::filesystem;
  for (const std::string name : {"data", "seed.vec", "dhdz.in"}) {
    if (fs::is_directory(fs::symlink_status(name))) throw std::invalid_argument("Expected a file destination: " + name);
    fs::remove(name);
  }
}

} // namespace NRG::Tools

#endif
