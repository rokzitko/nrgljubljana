#include "probe.hpp"
#include <fstream>
#include <iomanip>

template<NRG::scalar S> void configure(NRG::Hooks<S> &hooks) {
  hooks.spectrum_ready = [written = std::set<std::string>{}](const NRG::SpectrumContext<S> &c) mutable {
    const auto N = c.step.N();
    for (const auto &[I, eig] : c.diag) {
      const auto count = std::min<size_t>(5, eig.getnrkept());
      if (!count || eig.values.corr(0) >= 5) continue;
      const auto name = fmt::format("{}_{}_{:g}.dat", N % 2 ? "odd" : "even", I.get("Q"), NRG::S(I.get("SS")));
      std::ofstream out(name, written.insert(name).second ? std::ios::trunc : std::ios::app);
      out.exceptions(std::ios::badbit | std::ios::failbit);
      for (size_t i = 0; i < count && eig.values.corr(i) < 5; ++i)
        out << N << ' ' << std::setprecision(12) << eig.values.corr(i) << '\n';
      out.close();
    }
  };
}
NRG_REGISTER_HOOK(configure)
