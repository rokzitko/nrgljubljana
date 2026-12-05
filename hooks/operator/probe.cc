#include "probe.hpp"
#include <fstream>
#include <iomanip>

template<NRG::scalar S> void configure(NRG::Hooks<S> &hooks) {
  hooks.requested.emplace("s", "n_d");
  hooks.operators_recalculated = [](const NRG::OperatorContext<S> &c) {
    if (!c.step.nrg() || !c.step.last()) return;
    for (const auto &[I, eig] : c.diag) {
      if (!eig.getnrstored() || eig.values.corr(0) != 0) continue;
      const auto &m = c.operators.ops.at("n_d").at({I, I});
      const auto n = std::min<size_t>(4, eig.getnrstored());
      std::ofstream out("n_d.dat");
      out.exceptions(std::ios::badbit | std::ios::failbit);
      out << "# N " << c.step.N() << " Q " << I.get("Q") << " S " << NRG::S(I.get("SS")) << '\n';
      out << std::fixed << std::setprecision(10) << "# E";
      for (size_t i = 0; i < n; ++i) out << std::setw(16) << eig.values.corr(i);
      out << "\n# i";
      for (size_t j = 0; j < n; ++j) out << std::setw(16) << j;
      out << '\n';
      for (size_t i = 0; i < n; ++i) {
        out << std::setw(3) << i;
        for (size_t j = 0; j < n; ++j) {
          // This example has a real Hamiltonian and a real scalar operator.
          if (std::abs(std::imag(m(i,j))) > 1e-12) throw std::runtime_error("Expected real n_d");
          out << std::setw(16) << std::real(m(i,j));
        }
        out << '\n';
      }
      out.close();
      return;
    }
    throw std::runtime_error("Ground-state sector not found");
  };
}
NRG_REGISTER_HOOK(configure)
