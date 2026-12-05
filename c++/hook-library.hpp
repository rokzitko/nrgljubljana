#ifndef NRG_HOOK_LIBRARY_HPP
#define NRG_HOOK_LIBRARY_HPP

#include "probe.hpp"
#include <dlfcn.h>
#include <filesystem>

namespace NRG {

class HookLibrary {
  void *handle;
  template<typename F> F symbol(const char *name) const {
    auto address = dlsym(handle, name);
    if (!address) throw std::runtime_error(std::string("NRG hook: missing symbol ") + name);
    return reinterpret_cast<F>(address);
  }
public:
  explicit HookLibrary(const std::string &path) : handle(dlopen(std::filesystem::absolute(path).c_str(), RTLD_NOW | RTLD_LOCAL)) {
    if (!handle) throw std::runtime_error("Loading NRG hook " + path + ": " + dlerror());
  }
  HookLibrary(const HookLibrary &) = delete;
  ~HookLibrary() { dlclose(handle); }

  template<scalar S> void configure(Hooks<S> &hooks) const {
    if (std::string_view(symbol<const char *(*)()>("nrg_hook_build_id")()) != NRG_HOOK_SIGNATURE)
      throw std::runtime_error("Incompatible NRG hook: rebuild with this installation's nrg-hook-build");
    symbol<void (*)(Hooks<S> &)>(std::is_same_v<S, double> ? "nrg_hook_real" : "nrg_hook_complex")(hooks);
  }
};

} // namespace NRG
#endif
