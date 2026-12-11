#include "spin1-kondo.hpp"

#include "core.hpp"
#include "sym-SP2K-impl.hpp"
#include "instantiate/seed_eigenvectors.hpp"

#include <iomanip>

namespace NRG {
namespace {

double casimir(const int twospin) {
  const double j = 0.5*twospin;
  return j*(j+1.);
}

void seed_hamiltonian(Matrix_traits<double> &h, const SymmetrySP2K<double> &symmetry, const Invar &child,
                      const SubspaceDimensions &layout, const Spin1Kondo &model) {
  if (model.bath_only) return;
  if (!symmetry.isfield()) {
    const int local = symmetry.site(layout.row(0).local).spin;
    h(0,0) = (model.jz/2.)*(casimir(symmetry.spin(child))-casimir(local)-2.);
    return;
  }
  for (const auto i : range0(layout.combs())) {
    const auto row = layout.row(i);
    const auto site = symmetry.site(row.local);
    const double M = symmetry.spin(row.ancestor)/2.;
    const double m = site.spin/2.;
    const double j = (model.channels-site.irrep)/2.;
    h(i,i) = model.jz*M*m + model.anisotropy*M*M + model.field*M;
    for (auto k = i+1; k < layout.combs(); ++k) {
      const double next = symmetry.spin(layout.ancestor(k))/2.;
      if (next == M+1)
        h(i,k) = (model.jperp/2.)*std::sqrt((2.-M*(M+1.))*(j*(j+1.)-m*(m-1.)));
    }
  }
}

} // namespace

void write_spin1_kondo_seed(std::ostream &out, Params &P, const size_t nmax, const Spin1Kondo &model) {
  const auto name = P.symtype.value();
  if (!is_symplectic(name)) throw std::invalid_argument("Use symtype=SP2KSU2 or SP2KSZ with --spin1-kondo");
  validate_symplectic_options(P);
  if (!std::isfinite(model.jz) || !std::isfinite(model.jperp) || !std::isfinite(model.anisotropy) || !std::isfinite(model.field))
    throw std::invalid_argument("The spin-1 Kondo couplings must be finite");
  if (name == "SP2KSU2" && !model.bath_only && (model.jz != model.jperp || model.anisotropy != 0. || model.field != 0.))
    throw std::invalid_argument("SP2KSU2 requires jz=jperp, anisotropy=0 and B=0. Use SP2KSZ for axial anisotropy or field.");
  if (model.bath_only && (!P.ops.value().empty() || !P.specs.value().empty() || !P.spect.value().empty()))
    throw std::invalid_argument("--bath-only has no impurity spin operators");
  const auto base = set_symmetry<double>(P,name,model.channels);
  P.Nmax = nmax;
  const auto &symmetry = dynamic_cast<const SymmetrySP2K<double> &>(*base);
  DiagInfo<double> impurity;
  if (!model.bath_only && symmetry.isfield()) {
    for (const int m : {-2,0,2}) impurity.emplace(symmetry.sector(m,{}),Eigen<double>(std::vector{0.},1.));
  } else {
    impurity.emplace(symmetry.sector(model.bath_only ? 0 : 2,{}),Eigen<double>(std::vector{0.},1.));
  }
  const SubspaceStructure structure(impurity,symmetry);
  DiagInfo<double> seed;
  DiagParams dp(P,1.);
  dp.diag = "dsyevd";
  Step step(P);
  step.set(-1);
  for (const auto &[sector, layout] : structure) {
    auto h = zero_matrix<double>(layout.total());
    seed_hamiltonian(h,symmetry,sector,layout,model);
    auto raw = diagonalise(h,dp,-1);
    Spawn::canonicalize_seed_eigenvectors(raw.vec);
    seed.emplace(sector,Eigen<double>(std::move(raw),step));
  }
  split_in_blocks(seed,structure);
  const auto edge = symmetry.chain_end(1,seed,structure);
  const auto ground = seed.find_Egs();
  const auto scale = P.absolute || !P.data_has_rescaled_energies ? 1. : step.scale();
  if (!std::isfinite(ground) || !(scale > 0.) || !std::isfinite(scale))
    throw std::invalid_argument("Nonfinite spin-1 Kondo seed energy or invalid Wilson scale");

  out << std::setprecision(std::numeric_limits<double>::max_digits10);
  out << "#!9\n# symtype " << name << "\n# sp_convention " << Symplectic::convention << '\n';
  if (model.complex_data) out << "# COMPLEX\n";
  out << model.channels << ' ' << nmax << ' ' << seed.size() << "\n# SCALE " << step.scale() << '\n';
  for (const auto &[sector, eig] : seed) {
    out << sector << '\n' << eig.getnrstored() << '\n';
    for (const auto e : eig.values.all_rel()) out << (e-ground)/scale << ' ';
    out << '\n';
  }
  const auto write_blocks = [&](const std::string &tag, const MatrixElements<double> &blocks) {
    out << tag << '\n' << blocks.size() << '\n';
    for (const auto &[sectors, matrix] : blocks) {
      out << sectors.first << ' ' << sectors.second << '\n';
      for (::Eigen::Index i = 0; i < matrix.rows(); ++i) {
        for (::Eigen::Index j = 0; j < matrix.cols(); ++j) {
          if (model.complex_data) out << '(' << matrix(i,j) << ",0) ";
          else out << matrix(i,j) << ' ';
        }
        out << '\n';
      }
    }
  };
  write_blocks("f 0 0", edge[0][0]);
  const string_token requested(P.ops.value());
  for (const std::string op : {"S_imp", "Q_imp"}) {
    if (!requested.find(op)) continue;
    const auto s = symmetry.sector(2,{});
    const int rank = op == "S_imp" ? 1 : 2;
    // Fix T^(rank)_0 on the bare |1,1> impurity to Sz or Sz^2-2/3.
    const double rme = (rank == 1 ? 1. : 1./3.) / SU2Shell::clebsch_gordan(2,2,2*rank,0,2,2);
    MatrixElements<double> bare;
    bare[{s,s}] = Matrix_traits<double>::Constant(1,1,rme);
    write_blocks((rank == 1 ? "t" : "5")+op, symmetry.recalc_spin_tensor(seed,structure,bare,rank));
  }
  for (const std::string op : {"Sz_imp", "Qzz_imp"}) {
    if (!requested.find(op)) continue;
    MatrixElements<double> bare;
    for (const auto &sector : impurity.subspaces()) {
      const double m = symmetry.spin(sector)/2.;
      bare[{sector,sector}] = Matrix_traits<double>::Constant(1,1, op == "Sz_imp" ? m : m*m - 2./3.);
    }
    write_blocks("s"+op, symmetry.recalc_singlet(seed,structure,bare,1));
  }
  out << "e\n" << ground << '\n';
}

} // namespace NRG
