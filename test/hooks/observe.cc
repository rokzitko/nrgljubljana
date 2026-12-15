#include "probe.hpp"
#include <fstream>

template<NRG::scalar S> void configure(NRG::Hooks<S> &hooks) {
  const auto missing = std::filesystem::exists("request-missing");
  hooks.requested.emplace("d", missing ? "missing" : "A_d");
  hooks.spectrum_ready = [](const NRG::SpectrumContext<S> &c) {
    std::ofstream("events", std::ios::app) << "s " << c.step.N() << ' ' << (c.all_values != nullptr) << ' '
      << c.diag.loaded_from_checkpoint() << ' ' << (c.decision != nullptr) << '\n';
  };
  hooks.operators_recalculated = [](const NRG::OperatorContext<S> &c) {
    const auto &op = c.operators.opd.at("A_d");
    if (op.empty()) throw std::runtime_error("Requested doublet was cleared");
    for (const auto &[pair, m] : op) {
      if (NRG::size1(m) != c.diag.at(pair.first).getnrstored() || NRG::size2(m) != c.diag.at(pair.second).getnrstored())
        throw std::runtime_error("Operator and eigensystem are in different bases");
    }
    std::ofstream("events", std::ios::app) << "o " << c.step.N() << ' ' << c.step.nrg() << ' ' << c.kept_only << '\n';
  };
  hooks.finish = [] {
    std::ofstream("events", std::ios::app) << "end " << std::is_same_v<S, std::complex<double>> << '\n';
    if (std::filesystem::exists("fail-finish")) throw std::runtime_error("finish failed");
  };
}
NRG_REGISTER_HOOK(configure)
