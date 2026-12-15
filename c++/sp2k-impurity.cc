#include "sp2k-impurity.hpp"
#include "sp2k-spin.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace NRG::SP2K {

double spin_casimir(const int spin) {
  const double j = 0.5*spin;
  return j*(j+1.);
}

// tr_fund(T^A T^B) = delta_AB/2; C2(omega_1) = (2k+1)/4.
double sp_casimir(const Weight &weight, const int rank) {
  double result = 0.;
  for (int i = 0; i < rank; ++i) result += weight[i]*(double(weight[i])+2*(rank-i));
  return result/4.;
}

SP2KImpurity fundamental_kondo(const int channels, const double jsp) {
  if (channels < 1 || channels > Symplectic::max_rank) throw std::invalid_argument("Invalid fundamental Kondo rank");
  if (!std::isfinite(jsp)) throw std::invalid_argument("jsp must be finite");
  SP2KImpurity model;
  model.channels = channels;
  model.sectors.push_back({0,{1},1,Matrix::Zero(1,1)});
  model.symplectic_exchange = jsp;
  // For a tensor of dimension d on the fundamental, a unit reduced
  // element gives tr(O^dagger O) = 2k/d per component. Use trace norm 1/2.
  const auto add = [&](const std::string &name, const Weight &weight, int d) {
    auto &op = model.tensors[name] = {0,weight,1,{}};
    op.blocks[{0,0,0}] = Matrix::Constant(1,1,std::sqrt(d/(4.*channels)));
  };
  add("G_imp",{2},channels*(2*channels+1));
  if (channels > 1) add("C_imp",{1,1},(channels-1)*(2*channels+1));
  return model;
}

SP2KImpurity anderson_hund(const int channels, const double jh, const double hybridization) {
  if (!std::isfinite(jh) || !std::isfinite(hybridization)) throw std::invalid_argument("JH and V must be finite");
  Symplectic::Coefficients coeff(channels);
  SP2KImpurity model;
  model.channels = channels;
  auto &d = model.tensors["d"] = {1,{1},-1,{}};
  auto &s2 = model.tensors["S2_imp"] = {0,{},1,{}};
  for (int a = 0; a <= channels; ++a) {
    const auto i = size_t(a);
    const int spin = channels-a; // doubled; physical charge parity is (-1)^(2S)
    const double ss = spin_casimir(spin);
    model.sectors.push_back({spin,Symplectic::fundamental_weight(a),spin%2 ? -1 : 1,Matrix::Constant(1,1,-jh*ss)});
    s2.blocks[{i,i,0}] = Matrix::Constant(1,1,ss);
    for (const int b : {a-1,a+1})
      if (0 <= b && b <= channels)
        d.blocks[{size_t(b),i,0}] = Matrix::Constant(1,1,shell_creation(coeff,channels,b,a,-1));
  }
  // The full Nambu contraction includes both orientations of the physical hopping.
  model.contractions.push_back({"d","f0",hybridization/2.});
  // (n1-n2)/2 has trace norm squared 1 in the fundamental, twice that
  // of a conventionally normalized Sp generator (product coefficient 1/2).
  if (channels >= 2) model.products.push_back({"Orb_imp","d","d",0,{2},0,1./std::sqrt(2.)});
  return model;
}

namespace {

void check_matrix(const Matrix &m, const bool complex_data, const std::string &name) {
  if (!m.allFinite()) throw std::invalid_argument("Nonfinite matrix for " + name);
  if (!complex_data && !m.imag().isZero(0.)) throw std::invalid_argument("Complex entries require options=COMPLEX: " + name);
}

void check_labels(const int spin, const Weight &weight, const int parity, const int rank) {
  if (spin < 0 || spin > std::numeric_limits<int>::max()/4 || (parity != 1 && parity != -1))
    throw std::invalid_argument("Invalid SP2K spin or fermion parity");
  int previous = std::numeric_limits<int>::max()/32;
  for (int i = 0; i < Symplectic::max_rank; ++i) {
    if (weight[i] < 0 || weight[i] > previous || (i >= rank && weight[i] != 0))
      throw std::invalid_argument("Invalid SP2K highest weight");
    previous = weight[i];
  }
}

} // namespace

void validate(const SP2KImpurity &model, const bool axial, const bool complex_data) {
  if (!model.channels || model.channels > Symplectic::max_rank || model.sectors.empty())
    throw std::invalid_argument("Invalid SP2K rank or empty impurity");
  const int rank = int(model.channels);
  Symplectic::Coefficients coefficients(rank);
  size_t states = 0;
  for (const auto &s : model.sectors) {
    check_labels(s.spin,s.weight,s.parity,rank);
    check_matrix(s.h,complex_data,"impurity Hamiltonian");
    if (!s.h.rows() || s.h.rows() != s.h.cols() || !s.h.isApprox(s.h.adjoint(),1e-12))
      throw std::invalid_argument("Expected a nonempty Hermitian impurity block");
    const auto copies = size_t(s.h.rows());
    const auto dim = coefficients.dimension(s.weight);
    const auto limit = std::numeric_limits<size_t>::max() >> (2*rank);
    if (dim > (limit-states)/copies/size_t(s.spin+1)) throw std::overflow_error("SP2K seed state count overflow");
    states += dim*copies*(s.spin+1);
  }
  for (const auto x : {model.field,model.anisotropy,model.quartic,model.symplectic_exchange})
    if (!std::isfinite(x)) throw std::invalid_argument("Nonfinite SP2K coupling");
  if (!axial && (model.field != 0. || model.anisotropy != 0. || model.quartic != 0.))
    throw std::invalid_argument("SP2KSU2 requires anisotropy=0, B=0 and D4=0");
  std::vector<Sector> sites;
  for (int a = 0; a <= rank; ++a)
    sites.push_back({rank-a,Symplectic::fundamental_weight(a),a%2 ? -1 : 1,Matrix::Zero(1,1)});
  const auto check_tensor = [&](const std::string &name, const Tensor &tensor, const std::vector<Sector> &sectors) {
    check_labels(tensor.spin,tensor.weight,tensor.parity,rank);
    if (tensor.component < -tensor.spin || tensor.component > tensor.spin || (tensor.spin-tensor.component)%2)
      throw std::invalid_argument("Invalid spin component for " + name);
    if (!Symplectic::valid_name(name) || name == "total" || name == "f0" || name == "T_imp")
      throw std::invalid_argument("Invalid or reserved SP2K tensor name: " + name);
    for (const auto &[key, matrix] : tensor.blocks) {
      if (key.bra >= sectors.size() || key.ket >= sectors.size()) throw std::invalid_argument("Unknown sector for " + name);
      const auto &a = sectors[key.bra], &b = sectors[key.ket];
      check_matrix(matrix,complex_data,name);
      if (matrix.rows() != a.h.rows() || matrix.cols() != b.h.rows() || a.parity*b.parity != tensor.parity ||
          tensor.spin < std::abs(a.spin-b.spin) || tensor.spin > a.spin+b.spin || (a.spin+b.spin+tensor.spin)%2)
        throw std::invalid_argument("Invalid dimensions, spin or grading for " + name);
      if (tensor.weight[0] > a.weight[0]+b.weight[0]) throw std::invalid_argument("Forbidden symplectic tensor block: " + name);
      const auto product = coefficients.fuse(b.weight,tensor.weight);
      if (key.copy < 0 || !product.contains(a.weight) || key.copy >= product.at(a.weight))
        throw std::invalid_argument("Forbidden symplectic tensor block: " + name);
    }
  };
  for (const auto &[name,tensor] : model.tensors) check_tensor(name,tensor,model.sectors);
  for (const auto &[name,tensor] : model.site_tensors) check_tensor(name,tensor,sites);
  if (!model.products.empty()) {
    if (axial) throw std::invalid_argument("Coupled tensor products require SP2KSU2");
    using Labels = std::pair<int,Weight>;
    std::map<std::string,Labels> labels{{"f0",{1,{1}}},{"T_imp",{1,{1}}}};
    for (const auto &[name,t] : model.tensors) labels.emplace(name,Labels{t.spin,t.weight});
    for (const auto &p : model.products) {
      if (!labels.contains(p.left) || !labels.contains(p.right)) throw std::invalid_argument("Unknown operand in product " + p.name);
      if (!Symplectic::valid_name(p.name) || p.name == "total" || !labels.emplace(p.name,Labels{p.spin,p.weight}).second)
        throw std::invalid_argument("Invalid or duplicate product name: " + p.name);
      const auto &[j,a] = labels.at(p.left);
      const auto &[l,b] = labels.at(p.right);
      check_labels(p.spin,p.weight,1,rank);
      if (p.spin < std::abs(j-l) || p.spin > j+l || (j+l+p.spin)%2)
        throw std::invalid_argument("Forbidden spin in product " + p.name);
      const auto fusion = coefficients.fuse(a,b);
      if (!fusion.contains(p.weight) || p.copy < 0 || p.copy >= fusion.at(p.weight))
        throw std::invalid_argument("Forbidden symplectic coupling in product " + p.name);
      if (!std::isfinite(p.coefficient.real()) || !std::isfinite(p.coefficient.imag()) || (!complex_data && p.coefficient.imag() != 0.))
        throw std::invalid_argument("Invalid product coefficient; complex values require options=COMPLEX");
    }
  }
  for (const auto &term : model.contractions) {
    if (!model.tensors.contains(term.impurity) || (term.site != "f0" && !model.site_tensors.contains(term.site)))
      throw std::invalid_argument("Unknown tensor in SP2K contraction: " + term.impurity + ", " + term.site);
    const auto &op = model.tensors.at(term.impurity);
    const Tensor electron{1,{1},-1,{},1};
    const auto &site = term.site == "f0" ? electron : model.site_tensors.at(term.site);
    if (op.spin != site.spin || op.weight != site.weight || op.parity != site.parity)
      throw std::invalid_argument("Mismatched tensor representations in SP2K contraction");
    if (!std::isfinite(term.coefficient.real()) || !std::isfinite(term.coefficient.imag()) || (!complex_data && term.coefficient.imag() != 0.))
      throw std::invalid_argument("Invalid contraction coefficient; complex values require options=COMPLEX");
  }
  for (const auto &x : model.exchange) {
    if (!std::isfinite(x.jz) || !std::isfinite(x.jperp) || (!axial && x.jz != x.jperp))
      throw std::invalid_argument("Expected finite exchange and jz=jperp for SP2KSU2");
    if (!x.name.empty()) {
      if (!model.tensors.contains(x.name)) throw std::invalid_argument("Unknown spin vector: " + x.name);
      const auto &op = model.tensors.at(x.name);
      if (op.spin != 2 || op.weight != Weight{} || op.parity != 1)
        throw std::invalid_argument("Spin exchange requires an even spin vector: " + x.name);
      for (const auto &[key,m] : op.blocks) {
        const auto reverse = op.blocks.find({key.ket,key.bra,0});
        const int a = model.sectors[key.bra].spin, b = model.sectors[key.ket].spin;
        const double factor = (a == b ? 1. : -1.) * std::sqrt((b+1.)/(a+1.));
        if (reverse == op.blocks.end() || !m.isApprox(factor*reverse->second.adjoint(),1e-12))
          throw std::invalid_argument("Non-Hermitian spin vector: " + x.name);
      }
    }
  }
}

} // namespace NRG::SP2K
