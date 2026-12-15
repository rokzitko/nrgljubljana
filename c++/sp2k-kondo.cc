#include "sp2k-kondo.hpp"
#include "sp2k-impurity.hpp"

#include "params.hpp"
#include "su2_shell.hpp"

namespace NRG {

// Internal seed construction in sp2k-seed.cc, after validation below.
void write_grouped_kondo_seed(std::ostream &out, Params &P, size_t nmax, const SP2KKondo &model);
void write_spin_mixed_kondo_seed(std::ostream &out, Params &P, size_t nmax, const SP2KKondo &model);

void write_sp2k_kondo_seed(std::ostream &out, Params &P, const size_t nmax, const SP2KKondo &model) {
  const auto name = P.symtype.value();
  if (!is_symplectic(name)) throw std::invalid_argument("Use a symplectic symmetry with --sp2k-kondo");
  const int tS = model.bath_only ? 0 : model.twice_spin;
  if (tS < 0 || tS > std::numeric_limits<int>::max()/4) throw std::invalid_argument("Impurity spin outside the supported label range");
  if (!std::isfinite(model.jz) || !std::isfinite(model.jperp) || !std::isfinite(model.anisotropy) ||
      !std::isfinite(model.field) || !std::isfinite(model.quartic) || !std::isfinite(model.rhombic) ||
      !std::isfinite(model.bx) || !std::isfinite(model.by))
    throw std::invalid_argument("The Kondo couplings must be finite");
  if (model.bath_only && (!P.ops.value().empty() || !P.specs.value().empty() || !P.spect.value().empty() ||
                          !P.specd.value().empty() || !P.specgt.value().empty()))
    throw std::invalid_argument("--bath-only has no impurity spin operators or local fermion responses");

  if (is_spin_mixed_symplectic(name)) {
    if (!model.exchange.empty()) throw std::invalid_argument("Group exchanges require grouped symplectic symmetry");
    return write_spin_mixed_kondo_seed(out,P,nmax,model);
  }
  if (model.rhombic || model.bx || model.by || !model.spin_matrix.empty())
    throw std::invalid_argument("E, Bx, By and spinmatrix require SP2K or a symplectic pi-rotation symmetry");
  if (is_grouped_symplectic(name)) {
    if (model.jz || model.jperp) throw std::invalid_argument("Grouped symplectic models use exchange instead of jz and jperp");
    if (name == "SP2KGSU2" && (model.anisotropy || model.field || model.quartic))
      throw std::invalid_argument("SP2KGSU2 requires anisotropy=0, B=0 and D4=0");
    if (model.exchange.size() != P.sp_groups.size() || !std::all_of(model.exchange.begin(),model.exchange.end(),[](double x) { return std::isfinite(x); }))
      throw std::invalid_argument("Expected one finite exchange per symplectic group");
    return write_grouped_kondo_seed(out,P,nmax,model);
  }
  if (!model.exchange.empty()) throw std::invalid_argument("Group exchanges require grouped symplectic symmetry");
  SP2K::SP2KImpurity impurity;
  impurity.channels = model.channels;
  impurity.sectors.push_back({tS,{},1,SP2K::Matrix::Zero(1,1)});
  if (!model.bath_only) {
    impurity.field = model.field;
    impurity.anisotropy = model.anisotropy;
    impurity.quartic = model.quartic;
    impurity.exchange.push_back({"",model.jz,model.jperp});
    const bool axial = name == "SP2KSZ";
    const string_token requested(P.ops.value());
    const bool channel = !axial && requested.find("Channel_imp");
    const bool exchange = !axial && requested.find("X_imp");
    if (channel) {
      if (model.channels < 2) throw std::invalid_argument("Channel_imp requires at least two channels");
      // The highest component of the triplet is sqrt(2) f1_up^+ f2_up^+.
      // Coupling to S gives the composite pair with coefficient sigma/2.
      impurity.products.push_back({"Triplet_0","f0","f0",2,{1,1},0,1.});
      impurity.products.push_back({"Channel_imp","S_imp","Triplet_0",0,{1,1},0,-std::sqrt(3.)/2.});
    }
    if (!axial && requested.find("Potential_0"))
      impurity.products.push_back({"Potential_0","f0","f0",0,{2},0,0.5});
    if (exchange) {
      // The symplectic singlet uses the staggered Nambu convention at site zero.
      const double scale = (model.channels%2 ? -1. : 1.) * std::sqrt(double(model.channels))/2.;
      impurity.products.push_back({"Spin_0","f0","f0",2,{},0,scale});
      impurity.products.push_back({"X_imp","S_imp","Spin_0",4,{},0,std::sqrt(2./3.)});
    }
    std::istringstream names(P.ops.value()+((channel || exchange) && !requested.find("S_imp") ? " S_imp" : ""));
    for (std::string op; names >> op;) {
      if (!axial && (op == "f0" || op == "T_imp" || op == "Channel_imp" || op == "Potential_0" || op == "X_imp")) continue;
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
