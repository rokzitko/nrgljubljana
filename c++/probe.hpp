#ifndef NRG_PROBE_HPP
#define NRG_PROBE_HPP

#include "hook-context.hpp"
#include "hook-build-id.hpp"
#include <boost/version.hpp>

// Include information from the *consumer's* headers as well as the SDK stamp.
// In particular, different libstdc++ string ABIs can share one compiler version.
#define NRG_HOOK_STR_IMPL(x) #x
#define NRG_HOOK_STR(x) NRG_HOOK_STR_IMPL(x)
#define NRG_HOOK_SIGNATURE NRG_HOOK_BUILD_ID ":" NRG_HOOK_STR(BOOST_VERSION) ":" NRG_HOOK_STR(FMT_VERSION) \
  ":" NRG_HOOK_STR(EIGEN_WORLD_VERSION) "." NRG_HOOK_STR(EIGEN_MAJOR_VERSION) "." NRG_HOOK_STR(EIGEN_MINOR_VERSION) \
  ":" NRG_HOOK_STR(EIGEN_MAX_ALIGN_BYTES) ":" NRG_HOOK_STR(_GLIBCXX_USE_CXX11_ABI) ":" NRG_HOOK_STR(_GLIBCXX_DEBUG) \
  ":" NRG_HOOK_STR(_LIBCPP_ABI_VERSION) ":" NRG_HOOK_STR(H5_VERS_MAJOR) "." NRG_HOOK_STR(H5_VERS_MINOR)

// Define a single registration function template; only the solver's scalar
// specialization is invoked. C linkage is for discovery, not a stable C++ ABI.
#define NRG_REGISTER_HOOK(register_fn) \
  extern "C" const char *nrg_hook_build_id() { return NRG_HOOK_SIGNATURE; } \
  extern "C" void nrg_hook_real(NRG::Hooks<double> &hooks) { register_fn(hooks); } \
  extern "C" void nrg_hook_complex(NRG::Hooks<std::complex<double>> &hooks) { register_fn(hooks); }

#endif
