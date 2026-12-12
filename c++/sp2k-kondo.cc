#include "sp2k-kondo.hpp"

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
                      const SubspaceDimensions &layout, const SP2KKondo &model) {
  if (model.bath_only) return;
  const double S2 = casimir(model.twice_spin);
  if (!symmetry.isfield()) {
    const int local = symmetry.site(layout.row(0).local).spin;
    h(0,0) = (model.jz/2.)*(casimir(symmetry.spin(child))-casimir(local)-S2);
    return;
  }
  for (const auto i : range0(layout.combs())) {
    const auto row = layout.row(i);
    const auto site = symmetry.site(row.local);
    const double M = symmetry.spin(row.ancestor)/2.;
    const double m = site.spin/2.;
    const double j = (model.channels-site.irrep)/2.;
    h(i,i) = model.jz*M*m + model.anisotropy*M*M + model.field*M + model.quartic*M*M*M*M;
    for (auto k = i+1; k < layout.combs(); ++k) {
      const double next = symmetry.spin(layout.ancestor(k))/2.;
      if (next == M+1)
        h(i,k) = (model.jperp/2.)*std::sqrt((S2-M*(M+1.))*(j*(j+1.)-m*(m-1.)));
    }
  }
}

} // namespace

void write_sp2k_kondo_seed(std::ostream &out, Params &P, const size_t nmax, const SP2KKondo &model) {
  const auto name = P.symtype.value();
  if (!is_symplectic(name)) throw std::invalid_argument("Use symtype=SP2KSU2 or SP2KSZ with --sp2k-kondo");
  validate_symplectic_options(P);
  const int tS = model.bath_only ? 0 : model.twice_spin;
  // Leave room for Wilson sites and sums of doubled labels in the Clebsch-Gordan coefficients.
  if (tS < 0 || tS > std::numeric_limits<int>::max()/4) throw std::invalid_argument("Impurity spin outside the supported label range");
  if (!std::isfinite(model.jz) || !std::isfinite(model.jperp) || !std::isfinite(model.anisotropy) ||
      !std::isfinite(model.field) || !std::isfinite(model.quartic))
    throw std::invalid_argument("The Kondo couplings must be finite");
  if (name == "SP2KSU2" && !model.bath_only && (model.jz != model.jperp || model.anisotropy != 0. || model.field != 0. || model.quartic != 0.))
    throw std::invalid_argument("SP2KSU2 requires jz=jperp, anisotropy=0, B=0 and D4=0. Use SP2KSZ for axial anisotropy or field.");
  if (model.bath_only && (!P.ops.value().empty() || !P.specs.value().empty() || !P.spect.value().empty() ||
                          !P.specd.value().empty() || !P.specgt.value().empty()))
    throw std::invalid_argument("--bath-only has no impurity spin operators or local fermion responses");
  const auto base = set_symmetry<double>(P,name,model.channels);
  P.Nmax = nmax;
  const auto &symmetry = dynamic_cast<const SymmetrySP2K<double> &>(*base);
  DiagInfo<double> impurity;
  for (int label = symmetry.isfield() ? -tS : tS; label <= tS; label += 2)
    impurity.emplace(symmetry.sector(label,{}),Eigen<double>(std::vector{0.},1.));
  const SubspaceStructure structure(impurity,symmetry);
  DiagInfo<double> seed;
  DiagParams dp(P,1.);
  dp.diag = "dsyevd";
  Step step(P);
  step.set(-1);
  for (const auto &[sector, layout] : structure) {
    auto h = zero_matrix<double>(layout.total());
    seed_hamiltonian(h,symmetry,sector,layout,model);
    if (!h.allFinite()) throw std::invalid_argument("Nonfinite Kondo seed Hamiltonian");
    auto raw = diagonalise(h,dp,-1);
    Spawn::canonicalize_seed_eigenvectors(raw.vec);
    seed.emplace(sector,Eigen<double>(std::move(raw),step));
  }
  split_in_blocks(seed,structure);
  const auto edge = symmetry.chain_end(1,seed,structure);
  const auto ground = seed.find_Egs();
  const auto scale = P.absolute || !P.data_has_rescaled_energies ? 1. : step.scale();
  if (!std::isfinite(ground) || !(scale > 0.) || !std::isfinite(scale))
    throw std::invalid_argument("Nonfinite Kondo seed energy or invalid Wilson scale");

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
  if (requested.find("f0")) write_blocks("df0", edge[0][0]);
  if (requested.find("T_imp")) {
    // At site zero H = H_K. Form [H_K, f0^dagger] in physical units,
    // before Wilson rescaling, and propagate it as a local fermion.
    auto vertex = edge[0][0];
    for (auto &[sectors, matrix] : vertex) {
      const auto &bra = seed.at(sectors.first).values.all_rel();
      const auto &ket = seed.at(sectors.second).values.all_rel();
      for (const auto i : range0(bra.size()))
        for (const auto j : range0(ket.size()))
          matrix(i,j) *= bra[i]-ket[j];
    }
    write_blocks("dT_imp", vertex);
  }
  for (const std::string op : {"S_imp", "Q_imp"}) {
    if (!requested.find(op)) continue;
    const int rank = op == "S_imp" ? 1 : 2;
    MatrixElements<double> bare;
    // Fix T^(rank)_0 on |S,S> to Sz or Sz^2-S(S+1)/3. For rank > 2S
    // the whole tensor is zero, including the stretched-state CG coefficient.
    if (rank <= tS) {
      const auto s = symmetry.sector(tS,{});
      const double stretched = rank == 1 ? tS/2. : (tS/2.)*(tS-1)/3.;
      const double rme = stretched / SU2Shell::clebsch_gordan(tS,tS,2*rank,0,tS,tS);
      bare[{s,s}] = Matrix_traits<double>::Constant(1,1,rme);
    }
    write_blocks((rank == 1 ? "t" : "5")+op, symmetry.recalc_spin_tensor(seed,structure,bare,rank));
  }
  for (const std::string op : {"Sz_imp", "Qzz_imp"}) {
    if (!requested.find(op)) continue;
    MatrixElements<double> bare;
    for (const auto &sector : impurity.subspaces()) {
      const double m = symmetry.spin(sector)/2.;
      bare[{sector,sector}] = Matrix_traits<double>::Constant(1,1, op == "Sz_imp" ? m : m*m - casimir(tS)/3.);
    }
    write_blocks("s"+op, symmetry.recalc_singlet(seed,structure,bare,1));
  }
  out << "e\n" << ground << '\n';
}

} // namespace NRG
