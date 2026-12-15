// Selection of the seed operator A in a local quench rho -> A rho A^dagger (docs/docs/tdnrg.md).
#ifndef NRG_TDNRG_LOCAL_HPP
#define NRG_TDNRG_LOCAL_HPP

#include <optional>
#include <stdexcept>
#include <string>
#include <fmt/format.h>

#include "operators.hpp"
#include "params.hpp"
#include "spectrum_names.hpp"
#include "symmetry.hpp"

namespace NRG {

// A single Abelian transfer maps each incoming sector to one outgoing sector. The prepared density
// matrix is then a scalar, even though A itself need not be. Reduced SU(2) doublets are not components.
struct TDNRGLocalOp {
  std::string family, name;
  bool adjoint = false;
  int spin = 0;

  template<scalar S>
  TDNRGLocalOp(const Params &P, const Operators<S> &ops) : name(P.tdnrg_apply) {
    const std::string prefix = "adjoint:";
    if (name.starts_with(prefix)) {
      adjoint = true;
      name.erase(0, prefix.size());
    }
    if (name == "1") return;
    if (ops.ops.contains(name)) {
      family = "s";
      return;
    }
    if (P.symtype == "QSZ" || P.symtype == "SPU1") {
      if (ops.opt.contains(name)) {
        family = "t";
        std::optional<int> transfer;
        for (const auto &[pair, m] : ops.opt.at(name)) {
          if (m.isZero(0)) continue;
          const int delta = pair.first.get("SSZ") - pair.second.get("SSZ");
          if (transfer && *transfer != delta) throw std::invalid_argument("tdnrg_apply requires a single spin transfer.");
          transfer = delta;
        }
        spin = transfer.value_or(0);
        return;
      }
      for (const int s : {-1, 1}) {
        const auto suffix = spectrum_spin_suffix(s);
        if (!name.ends_with(suffix)) continue;
        const auto base = name.substr(0, name.size() - suffix.size());
        if (ops.opd.contains(base)) {
          family = "d";
          name = base;
          spin = s;
          return;
        }
      }
      if (ops.opd.contains(name)) throw std::invalid_argument("tdnrg_apply: select a doublet component with -u or -d.");
    }
    if (ops.opd.contains(name)) {
      if (P.symtype != "U1" && P.symtype != "SL" && P.symtype != "P" && P.symtype != "NONE")
        throw std::invalid_argument("tdnrg_apply: use QSZ for spin-resolved electron injection or removal.");
      family = "d";
      return;
    }
    throw std::invalid_argument(fmt::format("tdnrg_apply: '{}' is not a supported local operator in data. Include the seed name in ops "
                                            "and use QSZ for spin-resolved doublets (e.g. ops=A_d, tdnrg_apply=A_d-u).", P.tdnrg_apply.value()));
  }

  template<scalar S, typename Apply>
  void for_each_block(const DiagInfo<S> &diag, const Operators<S> &ops, const Symmetry<S> &sym, Apply apply) const {
    if (family.empty()) {
      for (const auto &[I, eig] : diag) apply(I, I, Matrix_traits<S>::Identity(eig.getnrstored(), eig.getnrstored()));
      return;
    }
    const auto &blocks = (family == "s" ? ops.ops : family == "d" ? ops.opd : ops.opt).at(name);
    for (const auto &[pair, m] : blocks) {
      const auto &[bra, ket] = pair;
      if (family == "d" && spin && !sym.check_SPIN(bra, ket, spin)) continue;
      if (family == "t" && bra.get("SSZ") - ket.get("SSZ") != spin) continue;
      if (m.rows() != static_cast<long>(diag.at(bra).getnrstored()) || m.cols() != static_cast<long>(diag.at(ket).getnrstored()))
        throw std::runtime_error(fmt::format("tdnrg_apply: {} is not available for all states of {} and {}", name, bra.str(), ket.str()));
      if (adjoint) apply(ket, bra, m.adjoint());
      else apply(bra, ket, m);
    }
  }
};

} // namespace NRG

#endif
