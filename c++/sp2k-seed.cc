#include "sp2k-impurity.hpp"

#include "core.hpp"
#include "sym-SP2K-impl.hpp"
#include "instantiate/seed_eigenvectors.hpp"

#include <iomanip>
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
bool hermitian(const MatrixElements<S> &blocks, const bool axial) {
  for (const auto &[pair,m] : blocks) {
    const auto &[bra,ket] = pair;
    const auto reverse = blocks.find({ket,bra});
    const auto a = bra.getqn(0), b = ket.getqn(0);
    const double factor = axial ? 1. : ((std::abs(a-b)/2)%2 ? -1. : 1.)*std::sqrt(double(b)/a);
    if (reverse == blocks.end() || !m.isApprox(factor*reverse->second.adjoint(),1e-12)) return false;
  }
  return true;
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
  const auto ground = seed.find_Egs();
  const auto scale = P.absolute || !P.data_has_rescaled_energies ? 1. : step.scale();
  if (!std::isfinite(ground) || !(scale > 0.) || !std::isfinite(scale))
    throw std::invalid_argument("Nonfinite SP2K seed energy or invalid Wilson scale");

  out << std::setprecision(std::numeric_limits<double>::max_digits10);
  out << "#!9\n# symtype " << name << "\n# sp_convention " << Symplectic::convention << '\n';
  if constexpr (is_complex<S>::value) out << "# COMPLEX\n";
  out << model.channels << ' ' << nmax << ' ' << seed.size() << "\n# SCALE " << step.scale() << '\n';
  for (const auto &[sector, eig] : seed) {
    out << sector << '\n' << eig.getnrstored() << '\n';
    for (const auto e : eig.values.all_rel()) out << (e-ground)/scale << ' ';
    out << '\n';
  }
  write_blocks(out,"f 0 0",edge[0][0]);
  const string_token requested(P.ops.value());
  if (requested.find("f0")) write_blocks(out,"df0",edge[0][0]);
  if (requested.find("T_imp")) {
    // [H_0, f0^dagger] before Wilson rescaling, in physical energy units.
    auto vertex = edge[0][0];
    for (auto &[sectors, matrix] : vertex) {
      const auto &bra = seed.at(sectors.first).values.all_rel();
      const auto &ket = seed.at(sectors.second).values.all_rel();
      for (const auto i : range0(bra.size()))
        for (const auto j : range0(ket.size()))
          matrix(i,j) *= bra[i]-ket[j];
    }
    write_blocks(out,"dT_imp",vertex);
  }
  for (const auto &[op,tensor] : model.tensors) {
    if (!requested.find(op)) continue;
    auto bare = bare_tensor(tensor,model,symmetry,basis);
    const auto &blocks = bare.copies.front();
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
    const auto reduced = symmetry.recalc_sp_tensor(seed,structure,bare);
    out << "r" << op << '\n' << reduced.spin << ' ' << reduced.parity;
    for (const auto i : range0(model.channels))
      out << ' ' << reduced.weight[i] - (i+1 < model.channels ? reduced.weight[i+1] : 0);
    out << ' ' << reduced.copies.size() << '\n';
    for (const auto &copy : reduced.copies) write_blocks(out,"",copy);
  }
  out << "e\n" << ground << '\n';
}

} // namespace

void SP2KSeedBuilder::write(std::ostream &out, Params &P, const size_t nmax, const bool complex_data) const {
  if (!is_symplectic(P.symtype.value())) throw std::invalid_argument("Use symtype=SP2KSU2 or SP2KSZ for a symplectic impurity");
  validate_symplectic_options(P);
  validate(model,P.symtype == "SP2KSZ",complex_data);
  std::istringstream names(P.ops.value());
  for (std::string op; names >> op;) {
    if (P.symtype == "SP2KSU2" && (op == "f0" || op == "T_imp")) continue;
    if (!model.tensors.contains(op)) throw std::invalid_argument("Unknown " + P.symtype.value() + " impurity operator: " + op);
  }
  if (complex_data) build<std::complex<double>>(out,P,nmax,model);
  else build<double>(out,P,nmax,model);
}

} // namespace NRG::SP2K
