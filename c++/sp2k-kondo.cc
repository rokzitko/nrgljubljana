#include "sp2k-kondo.hpp"
#include "sp2k-impurity.hpp"

#include "params.hpp"
#include "su2_shell.hpp"

namespace NRG {

void write_sp2k_kondo_seed(std::ostream &out, Params &P, const size_t nmax, const SP2KKondo &model) {
  const auto name = P.symtype.value();
  if (!is_symplectic(name)) throw std::invalid_argument("Use symtype=SP2KSU2 or SP2KSZ with --sp2k-kondo");
  const int tS = model.bath_only ? 0 : model.twice_spin;
  if (tS < 0 || tS > std::numeric_limits<int>::max()/4) throw std::invalid_argument("Impurity spin outside the supported label range");
  if (!std::isfinite(model.jz) || !std::isfinite(model.jperp) || !std::isfinite(model.anisotropy) ||
      !std::isfinite(model.field) || !std::isfinite(model.quartic))
    throw std::invalid_argument("The Kondo couplings must be finite");
  if (model.bath_only && (!P.ops.value().empty() || !P.specs.value().empty() || !P.spect.value().empty() ||
                          !P.specd.value().empty() || !P.specgt.value().empty()))
    throw std::invalid_argument("--bath-only has no impurity spin operators or local fermion responses");

  SP2K::SP2KImpurity impurity;
  impurity.channels = model.channels;
  impurity.sectors.push_back({tS,{},1,SP2K::Matrix::Zero(1,1)});
  if (!model.bath_only) {
    impurity.field = model.field;
    impurity.anisotropy = model.anisotropy;
    impurity.quartic = model.quartic;
    impurity.exchange.push_back({"",model.jz,model.jperp});
    const bool axial = name == "SP2KSZ";
    std::istringstream names(P.ops.value());
    for (std::string op; names >> op;) {
      if (!axial && (op == "f0" || op == "T_imp")) continue;
      const int rank = op == (axial ? "Sz_imp" : "S_imp") ? 1 : op == (axial ? "Qzz_imp" : "Q_imp") ? 2 : 0;
      if (!rank) throw std::invalid_argument("Unsupported " + name + " impurity operator: " + op);
      auto &tensor = impurity.tensors[op];
      tensor = {2*rank,{},1,{}};
      // Fix the zero component on |S,S> to Sz or Sz^2-S(S+1)/3.
      if (rank <= tS) {
        const double stretched = rank == 1 ? tS/2. : (tS/2.)*(tS-1)/3.;
        const double rme = stretched / SU2Shell::clebsch_gordan(tS,tS,2*rank,0,tS,tS);
        tensor.blocks[{0,0,0}] = SP2K::Matrix::Constant(1,1,rme);
      }
    }
  }
  SP2K::SP2KSeedBuilder(impurity).write(out,P,nmax,model.complex_data);
}

} // namespace NRG
