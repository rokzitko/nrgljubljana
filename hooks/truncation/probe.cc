#include "probe.hpp"
#include <fstream>
#include <optional>

// For this static SIAM, fixeps assigns every member its cluster's lowest
// raw excitation energy. Group by that actual corrected value, not by a
// second, potentially different tolerance in the probe.
struct Member {
  NRG::Invar I;
  size_t i;
  double raw;
  bool kept;
};

std::string value(const std::optional<double> x) { return x ? fmt::format("{:.10f}", *x) : "NA"; }

template<NRG::scalar S> void configure(NRG::Hooks<S> &hooks) {
  hooks.spectrum_ready = [](const NRG::SpectrumContext<S> &c) {
    const auto mode = c.step.first() ? std::ios::trunc : std::ios::app;
    std::ofstream shells("truncation.dat", mode), clusters("clusters.dat", mode), members("members.dat", mode);
    for (auto *out : {&shells, &clusters, &members}) out->exceptions(std::ios::failbit | std::ios::badbit);
    if (c.step.first()) {
      shells << "# N  multiplets   physical    target  safeguard     kept    kept_phys       last_kept    first_discard             gap\n";
      clusters << "# N  group              raw_min              raw_max        width        corrected   kept   disc\n";
      members << "# N  group    Q     S   index                  raw   kept\n";
    }
    size_t total = 0, physical = 0, kept = 0, kept_phys = 0;
    std::optional<double> last, first;
    std::map<double, std::vector<Member>> groups;
    for (const auto &[I, eig] : c.diag) {
      if (eig.getnrcomputed() != eig.getdim()) throw std::runtime_error("Example requires full diagonalization");
      const auto mult = c.symmetry.mult(I);
      for (auto i : eig.all()) {
        const bool k = i < eig.getnrkept();
        const double e = eig.values.corr(i);
        ++total;
        physical += mult;
        if (k) {
          ++kept;
          kept_phys += mult;
          last = std::max(last.value_or(e), e);
        } else {
          first = std::min(first.value_or(e), e);
        }
        groups[e].push_back({I, i, eig.values.rel_zero(i), k});
      }
    }
    const auto N = c.step.N();
    const auto *d = c.decision;
    shells << fmt::format("{:3} {:10} {:10} {:>9} {:>10} {:8} {:12} {:>15} {:>16} {:>15}\n", N, total, physical,
      d ? std::to_string(d->target) : "NA", d ? std::to_string(d->safeguard) : "NA", kept, kept_phys,
      value(last), value(first), value(last && first ? std::optional(*first - *last) : std::nullopt));
    size_t id = 0;
    for (const auto &[e, group] : groups) {
      if (group.size() == 1) continue;
      ++id;
      const auto k = std::count_if(group.begin(), group.end(), [](const auto &m) { return m.kept; });
      auto lo = group.front().raw, hi = lo;
      for (const auto &m : group) {
        lo = std::min(lo, m.raw);
        hi = std::max(hi, m.raw);
        members << fmt::format("{:3} {:6} {:4} {:5g} {:7} {:20.16f} {:6}\n", N, id, m.I.get("Q"), NRG::S(m.I.get("SS")), m.i, m.raw, int(m.kept));
      }
      clusters << fmt::format("{:3} {:6} {:20.16f} {:20.16f} {:12.4e} {:16.10f} {:6} {:6}\n", N, id, lo, hi, hi-lo, e, k, group.size()-k);
    }
    for (auto *out : {&shells, &clusters, &members}) out->close();
  };
}
NRG_REGISTER_HOOK(configure)
