#include "sp2k-impurity.hpp"
#include "sp2k-kondo.hpp"

#include "core.hpp"
#include "sym-SP2K-impl.hpp"
#include "sym-SP2KG-impl.hpp"
#include "instantiate/seed_eigenvectors.hpp"

#include <algorithm>
#include <iomanip>
#include <set>
#include <sstream>

namespace NRG::SP2K {
namespace {

using SU2Shell::clebsch_gordan;

// Different SU(2) multiplets can share an axial sector. Keep their slices
// distinct from the outer multiplicity of the subsequent site fusion.
struct Slice {
  size_t sector, offset;
};
struct Space {
  size_t dim = 0;
  std::vector<Slice> slices;
};
using Basis = std::map<Invar, Space>;

template<scalar S>
Basis impurity_basis(const SP2KImpurity &model, const SymmetrySP2K<S> &symmetry) {
  Basis basis;
  for (const auto i : range0(model.sectors.size())) {
    const auto &s = model.sectors[i];
    for (int label = symmetry.isfield() ? -s.spin : s.spin; label <= s.spin; label += 2) {
      auto &space = basis[symmetry.sector(label,s.weight)];
      space.slices.push_back({i,space.dim});
      space.dim += s.h.rows();
    }
  }
  return basis;
}

// Spin part of sum_q A_q B_q^dagger. For SU(2), evaluate in the stretched
// child; for U(1) use the actual projections on both sides.
double spin_product(const bool axial, const int total, const int a, const int b, const int ja, const int jb,
                    const int ma, const int mb, const int rank, const double longitudinal, const double transverse) {
  double result = 0.;
  for (int u = axial ? ma : -ja; u <= (axial ? ma : ja); u += 2)
    for (int v = axial ? mb : -jb; v <= (axial ? mb : jb); v += 2) {
      const auto q = v-u;
      if (std::abs(q) > rank) continue;
      const double cg = axial ? 1. : clebsch_gordan(a,total-u,ja,u,total,total)*clebsch_gordan(b,total-v,jb,v,total,total);
      if (cg != 0.)
        result += cg * clebsch_gordan(b,total-v,rank,q,a,total-u) * clebsch_gordan(ja,u,rank,q,jb,v) * (q ? transverse : longitudinal);
    }
  return result;
}

// The bra and ket of the site operator are reversed because it enters
// adjointed. In the centre gauge the odd site operator acts on the ket
// with the ancestor string, just as in the Wilson hopping.
template<scalar S>
void add_contractions(Matrix &h, const SP2KImpurity &model, const SymmetrySP2K<S> &symmetry, const Basis &basis,
                      const Invar &child, const SubspaceDimensions &layout) {
  const int k = int(model.channels);
  const auto w = symmetry.weight(child);
  for (const auto &term : model.contractions) {
    const auto &op = model.tensors.at(term.impurity);
    for (const auto i : range0(layout.combs())) {
      const auto out = layout.row(i);
      const auto left = symmetry.site(out.local);
      for (const auto j : range0(layout.combs())) {
        const auto in = layout.row(j);
        const auto right = symmetry.site(in.local);
        const auto bra = symmetry.branch(out), ket = symmetry.branch(in);
        const int sign = op.parity == -1 ? Symplectic::fermion_sign(ket.ancestor) : 1;
        for (const auto &[a,offset] : basis.at(out.ancestor).slices)
          for (const auto &[b,start] : basis.at(in.ancestor).slices) {
            const auto &s = model.sectors[a], &t = model.sectors[b];
            const double spin = spin_product(symmetry.isfield(),symmetry.spin(child),s.spin,t.spin,k-left.irrep,k-right.irrep,
                                             left.spin,right.spin,op.spin,1.,1.);
            if (spin == 0.) continue;
            for (auto it = op.blocks.lower_bound({a,b,0}); it != op.blocks.end() && it->first.bra == a && it->first.ket == b; ++it) {
              const auto row = layout.offset(i)+offset, col = layout.offset(j)+start;
              const auto add = [&](const int copy, const std::complex<double> site) {
                const double sp = symmetry.sp_coefficients().contract(w,bra,ket,op.weight,it->first.copy,copy);
                const Matrix m = (term.coefficient*std::conj(site)*(sign*spin*sp))*it->second;
                h.block(row,col,m.rows(),m.cols()) += m;
                h.block(col,row,m.cols(),m.rows()) += m.adjoint();
              };
              if (term.site == "f0") {
                if (std::abs(left.irrep-right.irrep) == 1) add(0,symmetry.seed_creation(in.local,out.local));
              } else {
                for (const auto &[key,block] : model.site_tensors.at(term.site).blocks)
                  if (key.bra == size_t(right.irrep) && key.ket == size_t(left.irrep)) add(key.copy,block(0,0));
              }
            }
          }
      }
    }
  }
}

template<scalar S>
Matrix hamiltonian(const SP2KImpurity &model, const SymmetrySP2K<S> &symmetry, const Basis &basis, const Invar &child,
                   const SubspaceDimensions &layout) {
  const bool axial = symmetry.isfield();
  const int k = int(model.channels), total = symmetry.spin(child);
  Matrix h = Matrix::Zero(layout.total(),layout.total());
  for (const auto i : range0(layout.combs())) {
    const auto row = layout.row(i);
    const auto site = symmetry.site(row.local);
    const int j = k-site.irrep;
    const double m = site.spin/2.;
    const double M = symmetry.spin(row.ancestor)/2.;
    for (const auto &[a, offset] : basis.at(row.ancestor).slices) {
      const auto &s = model.sectors[a];
      const auto pos = layout.offset(i)+offset;
      auto block = h.block(pos,pos,s.h.rows(),s.h.rows());
      block = s.h;
      if (axial) block.diagonal().array() += model.anisotropy*M*M + model.field*M + model.quartic*M*M*M*M;
      if (model.symplectic_exchange != 0.)
        block.diagonal().array() += (model.symplectic_exchange/2.)*(sp_casimir(symmetry.weight(child),k)-sp_casimir(s.weight,k)
                                                                    -sp_casimir(Symplectic::fundamental_weight(site.irrep),k));
      for (const auto &x : model.exchange) {
        if (!x.name.empty()) continue;
        block.diagonal().array() += axial ? x.jz*M*m : (x.jz/2.)*(spin_casimir(total)-spin_casimir(j)-spin_casimir(s.spin));
      }
      for (const auto p : range0(layout.combs())) {
        const auto other = layout.row(p);
        const auto local = symmetry.site(other.local);
        if (site.irrep != local.irrep || row.copy != other.copy) continue;
        for (const auto &[b, start] : basis.at(other.ancestor).slices) {
          const auto &t = model.sectors[b];
          auto target = h.block(pos,layout.offset(p)+start,s.h.rows(),t.h.rows());
          for (const auto &x : model.exchange) {
            if (x.name.empty()) {
              if (!axial || a != b || local.spin != site.spin-2) continue;
              const double value = (x.jperp/2.)*std::sqrt((spin_casimir(s.spin)-M*(M+1.))*(spin_casimir(j)-m*(m-1.)));
              target.diagonal().array() += value;
              h.block(layout.offset(p)+start,pos,t.h.rows(),s.h.rows()).diagonal().array() += value;
            } else {
              const auto &blocks = model.tensors.at(x.name).blocks;
              if (const auto it = blocks.find({a,b,0}); it != blocks.end()) {
                const double factor = spin_product(axial,total,s.spin,t.spin,j,j,site.spin,local.spin,2,x.jz,x.jperp);
                target += (factor*std::sqrt(spin_casimir(j)))*it->second;
              }
            }
          }
        }
      }
    }
  }
  add_contractions(h,model,symmetry,basis,child,layout);
  if (!h.allFinite() || !h.isApprox(h.adjoint(),1e-11)) throw std::invalid_argument("Nonfinite or non-Hermitian SP2K seed Hamiltonian");
  h.triangularView<::Eigen::StrictlyLower>().setZero();
  h.diagonal() = h.diagonal().real().cast<std::complex<double>>();
  return h;
}

template<scalar S>
Matrix_traits<S> convert(const Matrix &m) {
  if constexpr (std::is_same_v<S,double>) return m.real();
  else return m;
}

template<scalar S>
SpTensor<S> bare_tensor(const Tensor &tensor, const SP2KImpurity &model, const SymmetrySP2K<S> &symmetry, const Basis &basis) {
  SpTensor<S> bare{symmetry.isfield() ? tensor.component : tensor.spin,tensor.weight,tensor.parity,{}};
  bare.copies.resize(1);
  for (const auto &[label,space] : basis) {
    for (const auto &[a,offset] : space.slices) {
      for (const auto &[key,matrix] : tensor.blocks) {
        if (key.bra != a) continue;
        const auto &ket = model.sectors[key.ket];
        const int M = symmetry.spin(label);
        const auto other = symmetry.sector(symmetry.isfield() ? M-tensor.component : ket.spin,ket.weight);
        if (!basis.contains(other)) continue;
        for (const auto &[b,start] : basis.at(other).slices) {
          if (b != key.ket) continue;
          if (bare.copies.size() <= size_t(key.copy)) bare.copies.resize(key.copy+1);
          auto &block = bare.copies[key.copy][{label,other}];
          if (!block.size()) block = zero_matrix<S>(space.dim,basis.at(other).dim);
          const double cg = symmetry.isfield() ? clebsch_gordan(ket.spin,M-tensor.component,tensor.spin,tensor.component,model.sectors[a].spin,M) : 1.;
          block.block(offset,start,matrix.rows(),matrix.cols()) = cg*convert<S>(matrix);
        }
      }
    }
  }
  return bare;
}

template<scalar S>
void write_blocks(std::ostream &out, const std::string &tag, const MatrixElements<S> &blocks) {
  if (!tag.empty()) out << tag << '\n';
  out << blocks.size() << '\n';
  for (const auto &[sectors, matrix] : blocks) {
    out << sectors.first << ' ' << sectors.second << '\n';
    for (::Eigen::Index i = 0; i < matrix.rows(); ++i) {
      for (::Eigen::Index j = 0; j < matrix.cols(); ++j) out << matrix(i,j) << ' ';
      out << '\n';
    }
  }
}

template<scalar S>
bool hermitian(const MatrixElements<S> &blocks, const bool axial, const bool coupled_spin = false) {
  // A spin product can have entire blocks that cancel to roundoff.
  // Use the tensor's own scale there, even for a weak probe.
  double scale = 0.;
  if (coupled_spin)
    for (const auto &entry : blocks) scale = std::max(scale,entry.second.norm());
  for (const auto &[pair,m] : blocks) {
    const auto &[bra,ket] = pair;
    const auto reverse = blocks.find({ket,bra});
    const auto a = bra.getqn(0), b = ket.getqn(0);
    const double factor = axial ? 1. : ((std::abs(a-b)/2)%2 ? -1. : 1.)*std::sqrt(double(b)/a);
    if (reverse == blocks.end()) return false;
    const auto adjoint = factor*reverse->second.adjoint();
    if (coupled_spin ? (m-adjoint).norm() > 1e-12*std::min(scale,1.+m.norm()) : !m.isApprox(adjoint,1e-12)) return false;
  }
  return true;
}

// Project <J,J|A B|K,M> onto the coupled tensor. All spin labels are doubled.
double compose_spin(const int J, const int I, const int K, const int a, const int b, const int c) {
  double result = 0.;
  for (int u = -a; u <= a; u += 2)
    for (int v = -b; v <= b; v += 2) {
      const int M = J-u-v;
      result += clebsch_gordan(I,J-u,a,u,J,J) * clebsch_gordan(K,M,b,v,I,J-u)
              * clebsch_gordan(a,u,b,v,c,u+v) * clebsch_gordan(K,M,c,u+v,J,J);
    }
  return result;
}

template<scalar S>
SpTensor<S> compose(const SymmetrySP2K<S> &symmetry, const SpTensor<S> &a, const SpTensor<S> &b, const TensorProduct &p) {
  const auto &coeff = symmetry.sp_coefficients();
  SpTensor<S> result{p.spin,p.weight,a.parity*b.parity,{}};
  // The matrices already contain their fermionic strings. Multiply in
  // the specified order, summing coherently over intermediate multiplets.
  S scale = p.coefficient.real();
  if constexpr (is_complex<S>::value) scale = p.coefficient;
  for (const auto i : range0(a.copies.size())) for (const auto j : range0(b.copies.size())) {
    for (const auto &[out,x] : a.copies[i]) for (const auto &[in,y] : b.copies[j]) {
      if (out.second != in.first) continue;
      const auto &bra = out.first, &mid = out.second, &ket = in.second;
      const int J = symmetry.spin(bra), K = symmetry.spin(ket);
      if (p.spin < std::abs(J-K) || p.spin > J+K || (J+K+p.spin)%2) continue;
      const double spin = compose_spin(J,symmetry.spin(mid),K,a.spin,b.spin,p.spin);
      if (spin == 0.) continue;
      const auto w = symmetry.weight(bra), v = symmetry.weight(ket);
      const auto fusion = coeff.fuse(v,p.weight);
      if (!fusion.contains(w)) continue;
      const auto count = size_t(fusion.at(w));
      if (result.copies.size() < count) result.copies.resize(count);
      for (const auto d : range0(count)) {
        const double sp = coeff.compose(w,symmetry.weight(mid),v,{a.weight,int(i)},{b.weight,int(j)},{p.weight,int(d)},p.copy);
        auto &target = result.copies[d][{bra,ket}];
        if (!target.size()) target = zero_matrix<S>(x.rows(),y.cols());
        target.noalias() += (scale*(spin*sp)) * (x*y);
      }
    }
  }
  return result;
}

template<scalar S>
void write_tensor(std::ostream &out, const std::string &name, const SpTensor<S> &tensor, const size_t channels) {
  out << "r" << name << '\n' << tensor.spin << ' ' << tensor.parity;
  for (const auto i : range0(channels))
    out << ' ' << tensor.weight[i] - (i+1 < channels ? tensor.weight[i+1] : 0);
  out << ' ' << tensor.copies.size() << '\n';
  for (const auto &copy : tensor.copies) write_blocks(out,"",copy);
}

template<scalar S>
double write_seed(std::ostream &out, const Params &P, const Step &step, const DiagInfo<S> &seed, const Opch<S> &edge) {
  const auto ground = seed.find_Egs();
  const auto scale = P.absolute || !P.data_has_rescaled_energies ? 1. : step.scale();
  if (!std::isfinite(ground) || !(scale > 0.) || !std::isfinite(scale))
    throw std::invalid_argument("Nonfinite SP2K seed energy or invalid Wilson scale");
  out << std::setprecision(std::numeric_limits<double>::max_digits10);
  out << "#!9\n# symtype " << P.symtype.value() << "\n# sp_convention " << Symplectic::convention << '\n';
  if (is_grouped_symplectic(P.symtype.value())) {
    out << "# sp_groups";
    for (int k : P.sp_groups) out << ' ' << k;
    out << '\n';
  }
  if constexpr (is_complex<S>::value) out << "# COMPLEX\n";
  out << P.channels << ' ' << P.Nmax << ' ' << seed.size() << "\n# SCALE " << step.scale() << '\n';
  for (const auto &[sector, eig] : seed) {
    out << sector << '\n' << eig.getnrstored() << '\n';
    for (const auto e : eig.values.all_rel()) out << (e-ground)/scale << ' ';
    out << '\n';
  }
  for (const auto g : range0(edge.size())) write_blocks(out,"f "+std::to_string(g)+" 0",edge[g][0]);
  return ground;
}

// [H_0, f0^dagger] before Wilson rescaling, in physical energy units.
template<scalar S>
MatrixElements<S> scattering_vertex(const DiagInfo<S> &seed, MatrixElements<S> vertex) {
  for (auto &[sectors, matrix] : vertex) {
    const auto &bra = seed.at(sectors.first).values.all_rel();
    const auto &ket = seed.at(sectors.second).values.all_rel();
    for (const auto i : range0(bra.size()))
      for (const auto j : range0(ket.size()))
        matrix(i,j) *= bra[i]-ket[j];
  }
  return vertex;
}

// Physical x,y,z operators, expressed in the basis of the chosen rotation
// axis. The same proper rotation must be used for the impurity and bath.
std::array<Matrix,3> spin_components(const int twice_spin, const std::string &name) {
  const int dim = twice_spin+1;
  Matrix raise = Matrix::Zero(dim,dim), z = Matrix::Zero(dim,dim);
  for (int i = 0; i < dim; ++i) {
    z(i,i) = i-twice_spin/2.;
    if (i < twice_spin) raise(i+1,i) = std::sqrt(double(i+1)*(twice_spin-i));
  }
  Matrix x = (raise+raise.adjoint())/2., y = std::complex<double>(0,-0.5)*(raise-raise.adjoint());
  if (name == "SP2KX4") return {z,y,-x};
  if (name == "SP2KY4") return {y,z,x};
  return {x,y,z};
}

template<scalar S>
void spin_mixed(std::ostream &out, Params &P, size_t nmax, const SP2KKondo &model) {
  const auto name = P.symtype.value();
  const auto base = set_symmetry<S>(P,name,model.channels);
  const auto &sym = dynamic_cast<const SymmetrySP2K<S> &>(*base);
  const int t = model.bath_only ? 0 : model.twice_spin;
  const auto spin = spin_components(t,name);
  const Matrix zz = spin[2]*spin[2], rhombic = spin[0]*spin[0]-spin[1]*spin[1];
  Matrix local = model.field*spin[2] + model.bx*spin[0] + model.by*spin[1] + model.anisotropy*zz + model.quartic*(zz*zz) + model.rhombic*rhombic;
  if (!model.bath_only && !model.spin_matrix.empty()) {
    if (model.spin_matrix.size() != size_t(t+1)*size_t(t+1)) throw std::invalid_argument("spinmatrix requires (2S+1)^2 row-major entries");
    for (int i = 0; i <= t; ++i)
      for (int j = 0; j <= t; ++j) {
        const auto v = model.spin_matrix[size_t(i)*(t+1)+j];
        if (v != std::conj(model.spin_matrix[size_t(j)*(t+1)+i])) throw std::invalid_argument("spinmatrix must be Hermitian");
        local(i,j) += v;
      }
  }
  const auto validate_local = [&](const Matrix &m, const std::string &what) {
    if (!m.allFinite()) throw std::invalid_argument("Nonfinite " + what);
    if constexpr (!is_complex<S>::value)
      if (!m.imag().isZero(0.)) throw std::invalid_argument(what + " requires options=COMPLEX in this spin basis");
    if (is_sp_rotation(name))
      for (int i = 0; i <= t; ++i)
        for (int j = 0; j <= t; ++j)
          if ((i-j)%2 && m(i,j) != std::complex<double>{})
            throw std::invalid_argument(what + " breaks the selected pi rotation: " + name);
  };
  validate_local(local,"local spin Hamiltonian");
  std::map<std::string,Matrix> probes;
  std::istringstream names(P.ops.value());
  for (std::string op; names >> op;) {
    if (op == "Sx_imp") probes[op] = spin[0];
    else if (op == "Sy_imp") probes[op] = spin[1];
    else if (op == "Sz_imp") probes[op] = spin[2];
    else if (op == "Qzz_imp") probes[op] = zz-(spin_casimir(t)/3.)*Matrix::Identity(t+1,t+1);
    else if (op == "Rhombic_imp") probes[op] = rhombic;
    else throw std::invalid_argument("Unknown " + name + " operator: " + op);
    validate_local(probes.at(op),op);
  }

  P.Nmax = nmax;
  Step step(P);
  step.set(-1);
  DiagInfo<S> impurity, seed;
  std::map<Invar,std::vector<int>> indices;
  for (int i = 0; i <= t; ++i) indices[sym.sector(2*i-t,{})].push_back(i);
  std::map<std::string,MatrixElements<S>> bare;
  for (const auto &[label, rows] : indices) {
    impurity.emplace(label,Eigen<S>(std::vector<double>(rows.size()),1.));
    for (const auto &[op,m] : probes) {
      auto block = zero_matrix<S>(rows.size());
      for (const auto i : range0(rows.size()))
        for (const auto j : range0(rows.size())) block(i,j) = MatrixChain::value_as<S>(m(rows[i],rows[j]));
      bare[op][{label,label}] = std::move(block);
    }
  }
  const SubspaceStructure structure(impurity,sym);
  DiagParams dp(P,1.);
  dp.diag = "default";
  const auto correction = P.discretization_correction();
  for (const auto &[sector,layout] : structure) {
    // The impurity is an Sp singlet: all rows in a seed sector have the
    // same bath irrep and local spin j=(k-a)/2, with explicit projections.
    const int two_j = int(model.channels)-sym.site(layout.row(0).local).irrep;
    const auto bath = spin_components(two_j,name);
    auto h = zero_matrix<S>(layout.total());
    for (const auto i : range0(layout.combs())) {
      const auto a = layout.row(i);
      const int u = (sym.site(a.local).spin+two_j)/2;
      const auto &bra = indices.at(a.ancestor);
      for (const auto j : range0(layout.combs())) {
        const auto b = layout.row(j);
        const int v = (sym.site(b.local).spin+two_j)/2;
        const auto &ket = indices.at(b.ancestor);
        for (const auto p : range0(bra.size()))
          for (const auto q : range0(ket.size())) {
            const int m = bra[p], n = ket[q];
            const auto exchange = correction*(model.jz*spin[2](m,n)*bath[2](u,v)
                + model.jperp*(spin[0](m,n)*bath[0](u,v)+spin[1](m,n)*bath[1](u,v)));
            h(layout.offset(i)+p,layout.offset(j)+q) = MatrixChain::value_as<S>(exchange + (u == v ? local(m,n) : 0.));
          }
      }
    }
    if (!h.allFinite()) throw std::invalid_argument("Nonfinite spin Hamiltonian");
    h.template triangularView<::Eigen::StrictlyLower>().setZero();
    auto raw = diagonalise(h,dp,-1);
    Spawn::canonicalize_seed_eigenvectors(raw.vec);
    seed.emplace(sector,Eigen<S>(std::move(raw),step));
  }
  split_in_blocks(seed,structure);
  const auto ground = write_seed(out,P,step,seed,sym.chain_end(1,seed,structure));
  for (const auto &[op,blocks] : bare) write_blocks(out,"s"+op,sym.recalc_singlet(seed,structure,blocks,1));
  out << "e\n" << ground << '\n';
}

template<scalar S>
void grouped(std::ostream &out, Params &P, const size_t nmax, const SP2KKondo &model) {
  const auto base = set_symmetry<S>(P,P.symtype.value(),model.channels);
  const auto &sym = dynamic_cast<const SymmetrySP2KG<S> &>(*base);
  const bool axial = sym.isfield();
  const auto &groups = P.sp_groups;
  const auto count = groups.size();
  const int t = model.bath_only ? 0 : model.twice_spin;
  const auto suffix = [](size_t g) { return std::string(1,char('A'+g)); };
  std::set<std::string> valid{axial ? "Sz_imp" : "S_imp",axial ? "Qzz_imp" : "Q_imp"};
  if (count == 2) valid.insert("Channel_imp");
  for (const auto g : range0(count))
    for (const auto prefix : {"E_","f0_","T_imp_"}) valid.insert(prefix+suffix(g));
  std::istringstream names(P.ops.value());
  for (std::string op; names >> op;)
    if (!valid.contains(op)) throw std::invalid_argument("Unknown " + P.symtype.value() + " operator: " + op);
  const string_token requested(P.ops.value());
  P.Nmax = nmax;
  Step step(P);
  step.set(-1);
  InvType labels(model.channels+1,0);
  labels[0] = t+1;
  const Invar moment(labels);
  DiagInfo<S> impurity, seed;
  for (int m = axial ? -t : t; m <= t; m += 2) {
    labels[0] = m+1;
    impurity.emplace(Invar(labels),Eigen<S>(std::vector<double>{0.},1.));
  }
  const SubspaceStructure structure(impurity,sym);
  DiagParams dp(P,1.);
  dp.diag = "default";
  const auto correction = P.discretization_correction();
  std::map<std::string,MatrixElements<S>> scalars;
  for (const auto &[sector,layout] : structure) {
    const int total = sym.spin(sector);
    auto h = zero_matrix<S>(layout.total());
    std::vector<Matrix_traits<S>> exchange(count,h);
    // Each group spin is a vector on the coupled shell. Unequal J_g
    // mix different intermediate spins, even at fixed total spin.
    for (const auto i : range0(layout.combs())) {
      if (axial) {
        const double m = sym.spin(layout.row(i).ancestor)/2.;
        h(i,i) = model.field*m + model.anisotropy*m*m + model.quartic*m*m*m*m;
      }
      for (const auto j : range0(layout.combs())) {
        const auto a = layout.row(i).local, b = layout.row(j).local;
        const auto spin = std::sqrt(spin_casimir(t))*spin_product(axial,total,t,t,sym.site_spin(a),sym.site_spin(b),
                                                                 sym.site_projection(a),sym.site_projection(b),2,1.,1.);
        for (const auto g : range0(count)) {
          exchange[g](i,j) = spin*sym.group_spin(g,b,a);
          h(i,j) += correction*model.exchange[g]*exchange[g](i,j);
        }
      }
    }
    if (!h.allFinite() || (h-h.adjoint()).norm() > 1e-11*(1.+h.norm()))
      throw std::invalid_argument("Invalid grouped Kondo Hamiltonian");
    h.template triangularView<::Eigen::StrictlyLower>().setZero();
    auto raw = diagonalise(h,dp,-1);
    Spawn::canonicalize_seed_eigenvectors(raw.vec);
    const auto save = [&, &key = sector](const std::string &name, const Matrix_traits<S> &m) {
      if (requested.find(name)) scalars[name][{key,key}] = raw.vec*m*raw.vec.adjoint();
    };
    for (const auto g : range0(count)) save("E_"+suffix(g),exchange[g]);
    if (axial && (requested.find("Sz_imp") || requested.find("Qzz_imp"))) {
      auto sz = zero_matrix<S>(layout.total());
      auto qzz = zero_matrix<S>(layout.total());
      for (const auto i : range0(layout.combs())) {
        const double m = sym.spin(layout.row(i).ancestor)/2.;
        sz(i,i) = m;
        qzz(i,i) = m*m-spin_casimir(t)/3.;
      }
      save("Sz_imp",sz);
      save("Qzz_imp",qzz);
    }
    if (requested.find("Channel_imp")) {
      const auto norm = std::sqrt(double(groups[0]*groups[1])*model.channels);
      save("Channel_imp",(double(groups[1])*exchange[0]-double(groups[0])*exchange[1])/norm);
    }
    seed.emplace(sector,Eigen<S>(std::move(raw),step));
  }
  split_in_blocks(seed,structure);
  const auto edge = sym.chain_end(1,seed,structure);
  const auto ground = write_seed(out,P,step,seed,edge);
  for (const auto &[name,blocks] : scalars) write_blocks(out,"s"+name,blocks);
  for (const int k : {1,2}) {
    const std::string name = k == 1 ? "S_imp" : "Q_imp";
    if (!requested.find(name)) continue;
    MatrixElements<S> bare;
    if (t >= k) {
      const double stretched = k == 1 ? t/2. : (t/2.)*(t-1)/3.;
      bare[{moment,moment}] = Matrix_traits<S>::Constant(1,1,stretched/clebsch_gordan(t,t,2*k,0,t,t));
    }
    if (k == 1) write_blocks(out,"t"+name,sym.recalc_triplet(seed,structure,bare));
    else write_blocks(out,"5"+name,sym.recalc_quintet(seed,structure,bare));
  }
  size_t offset = 0;
  for (const auto g : range0(count)) {
    for (const auto prefix : {"f0_","T_imp_"}) {
      const auto name = prefix+suffix(g);
      if (!requested.find(name)) continue;
      out << 'r' << name << "\n1 -1";
      for (const auto i : range0(model.channels)) out << ' ' << int(i == offset);
      out << " 1\n";
      if (name.starts_with("f0_")) write_blocks(out,"",edge[g][0]);
      else write_blocks(out,"",scattering_vertex(seed,edge[g][0]));
    }
    offset += groups[g];
  }
  out << "e\n" << ground << '\n';
}

// The couplings to site zero with the correction A_Lambda of the discretization: a factor sqrt(A_Lambda) per bath
// operator. Even site tensors are taken as bilinear in f0, like the exchange, and odd ones as linear, like the hopping.
SP2KImpurity corrected(SP2KImpurity model, const double correction) {
  for (auto &x : model.exchange) {
    x.jz *= correction;
    x.jperp *= correction;
  }
  model.symplectic_exchange *= correction;
  for (auto &term : model.contractions) term.coefficient *= model.tensors.at(term.impurity).parity == -1 ? std::sqrt(correction) : correction;
  return model;
}

template<scalar S>
void build(std::ostream &out, Params &P, const size_t nmax, const SP2KImpurity &model) {
  const auto name = P.symtype.value();
  const auto base = set_symmetry<S>(P,name,model.channels);
  const auto &symmetry = dynamic_cast<const SymmetrySP2K<S> &>(*base);
  P.Nmax = nmax;
  const auto basis = impurity_basis(model,symmetry);
  DiagInfo<S> impurity;
  for (const auto &[label, space] : basis) impurity.emplace(label,Eigen<S>(std::vector<double>(space.dim),1.));
  const SubspaceStructure structure(impurity,symmetry);
  DiagInfo<S> seed;
  DiagParams dp(P,1.);
  dp.diag = "default";
  Step step(P);
  step.set(-1);
  for (const auto &[sector, layout] : structure) {
    auto h = convert<S>(hamiltonian(model,symmetry,basis,sector,layout));
    auto raw = diagonalise(h,dp,-1);
    Spawn::canonicalize_seed_eigenvectors(raw.vec);
    seed.emplace(sector,Eigen<S>(std::move(raw),step));
  }
  split_in_blocks(seed,structure);
  const auto edge = symmetry.chain_end(1,seed,structure);
  const auto ground = write_seed(out,P,step,seed,edge);
  const string_token requested(P.ops.value());
  std::set<std::string> operands;
  for (auto it = model.products.rbegin(); it != model.products.rend(); ++it)
    if (requested.find(it->name) || operands.contains(it->name)) {
      operands.insert(it->left);
      operands.insert(it->right);
    }
  std::map<std::string,SpTensor<S>> tensors;
  if (requested.find("f0")) write_blocks(out,"df0",edge[0][0]);
  if (operands.contains("f0")) tensors["f0"] = {1,{1},-1,{edge[0][0]}};
  if (requested.find("T_imp") || operands.contains("T_imp")) {
    auto vertex = scattering_vertex(seed,edge[0][0]);
    if (requested.find("T_imp")) write_blocks(out,"dT_imp",vertex);
    if (operands.contains("T_imp")) tensors["T_imp"] = {1,{1},-1,{vertex}};
  }
  for (const auto &[op,tensor] : model.tensors) {
    if (!requested.find(op) && !operands.contains(op)) continue;
    auto bare = bare_tensor(tensor,model,symmetry,basis);
    const auto &blocks = bare.copies.front();
    if (operands.contains(op)) tensors[op] = symmetry.recalc_sp_tensor(seed,structure,bare);
    if (!requested.find(op)) continue;
    if (bare.weight == Weight{} && bare.parity == 1 && hermitian(blocks,symmetry.isfield())) {
      if (!bare.spin) {
        write_blocks(out,"s"+op,symmetry.recalc_singlet(seed,structure,blocks,1));
        continue;
      }
      if (!symmetry.isfield() && (bare.spin == 2 || bare.spin == 4)) {
        write_blocks(out,(bare.spin == 2 ? "t" : "5")+op,symmetry.recalc_spin_tensor(seed,structure,blocks,bare.spin/2));
        continue;
      }
    }
    if (!symmetry.isfield() && bare.spin == 1 && bare.weight == Weight{1} && bare.parity == -1) {
      write_blocks(out,"d"+op,symmetry.recalc_doublet(seed,structure,blocks));
      continue;
    }
    if (!tensors.contains(op)) tensors[op] = symmetry.recalc_sp_tensor(seed,structure,bare);
    write_tensor(out,op,tensors.at(op),model.channels);
  }
  for (const auto &p : model.products) {
    if (!requested.find(p.name) && !operands.contains(p.name)) continue;
    auto &t = tensors[p.name];
    t = compose(symmetry,tensors.at(p.left),tensors.at(p.right),p);
    if (!requested.find(p.name)) continue;
    // Use the same families as elementary tensors so mixed correlators
    // (e.g. a coupled spinor with T_imp) use the same spectral trace.
    const bool spin = t.weight == Weight{} && t.parity == 1 && (t.spin == 0 || t.spin == 2 || t.spin == 4);
    const bool doublet = t.spin == 1 && t.weight == Weight{1} && t.parity == -1;
    if ((spin || doublet) && t.copies.empty()) t.copies.resize(1);
    if (doublet) {
      write_blocks(out,"d"+p.name,t.copies.front());
    } else if (spin && hermitian(t.copies.front(),false,t.spin != 0)) {
      write_blocks(out,(t.spin == 0 ? "s" : t.spin == 2 ? "t" : "5")+p.name,t.copies.front());
    } else {
      write_tensor(out,p.name,t,model.channels);
    }
  }
  out << "e\n" << ground << '\n';
}

} // namespace

void SP2KSeedBuilder::write(std::ostream &out, Params &P, const size_t nmax, const bool complex_data) const {
  if (P.symtype != "SP2KSU2" && P.symtype != "SP2KSZ") throw std::invalid_argument("Use symtype=SP2KSU2 or SP2KSZ for a symplectic impurity");
  validate_symplectic_options(P);
  validate(model,P.symtype == "SP2KSZ",complex_data);
  std::istringstream names(P.ops.value());
  for (std::string op; names >> op;) {
    if (P.symtype == "SP2KSU2" && (op == "f0" || op == "T_imp")) continue;
    if (!model.tensors.contains(op) && std::none_of(model.products.begin(),model.products.end(),[&](const auto &p) { return p.name == op; }))
      throw std::invalid_argument("Unknown " + P.symtype.value() + " impurity operator: " + op);
  }
  const auto discretized = corrected(model,P.discretization_correction());
  if (complex_data) build<std::complex<double>>(out,P,nmax,discretized);
  else build<double>(out,P,nmax,discretized);
}

} // namespace NRG::SP2K

namespace NRG {

void write_spin_mixed_kondo_seed(std::ostream &out, Params &P, const size_t nmax, const SP2KKondo &model) {
  validate_symplectic_options(P);
  if (model.complex_data) SP2K::spin_mixed<std::complex<double>>(out,P,nmax,model);
  else SP2K::spin_mixed<double>(out,P,nmax,model);
}

void write_grouped_kondo_seed(std::ostream &out, Params &P, const size_t nmax, const SP2KKondo &model) {
  validate_symplectic_options(P);
  if (model.complex_data) SP2K::grouped<std::complex<double>>(out,P,nmax,model);
  else SP2K::grouped<double>(out,P,nmax,model);
}

} // namespace NRG
