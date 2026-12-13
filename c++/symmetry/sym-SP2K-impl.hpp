#ifndef NRG_SYMMETRY_SP2K_HPP
#define NRG_SYMMETRY_SP2K_HPP

#include "../apply-matrix-chain.hpp"
#include "matrix.hpp"
#include "recalc.hpp"
#include "su2_shell.hpp"
#include "sp2k-spin.hpp"
#include "symplectic.hpp"

namespace NRG {

enum class SpSpin { su2, axial, none, rotation };

template<scalar SC>
class SymmetrySP2K : public Symmetry<SC> {
 public:
  struct Local {
    int irrep;
    int spin; // twice J in SU(2), twice M in U(1)
  };

  [[nodiscard]] const Local &site(const size_t i) const { return sites.at(i); }
  [[nodiscard]] const Symplectic::Coefficients &sp_coefficients() const { return coefficients; }
  [[nodiscard]] double seed_creation(const size_t out, const size_t in) const { return local_creation(out,in,1); }
  [[nodiscard]] int spin(const Invar &sector) const {
    if (mode == SpSpin::none) return 0;
    return mode == SpSpin::rotation ? sector.getqn(0) : sector.getqn(0)-1;
  }

  [[nodiscard]] Invar sector(const int spin_label, const Symplectic::Weight &weight) const {
    InvType labels;
    if (mode == SpSpin::rotation) labels.push_back((spin_label % 4 + 4) % 4);
    else if (mode != SpSpin::none) labels.push_back(spin_label+1);
    for (int i = 0; i < rank; ++i)
      labels.push_back(weight[i] - (i+1 < rank ? weight[i+1] : 0));
    return Invar(labels);
  }

  [[nodiscard]] bool isfield() const override { return mode == SpSpin::axial; }
  [[nodiscard]] bool uses_explicit_fusion() const override { return true; }
  void report_coefficients() const override {
    const auto info = coefficients.statistics();
    fmt::print("Symplectic coefficients: {:.6g} s, {} hopping factors, {} chain-end factors, largest bath irrep {}\n",
               info.recoupling_seconds,info.hopping_factors,info.end_factors,info.largest_irrep);
  }
  [[nodiscard]] bool Invar_allowed(const Invar &I) const override {
    if (mode == SpSpin::su2 && spin(I) < 0) return false;
    if (mode == SpSpin::rotation && (spin(I) < 0 || spin(I) >= 4)) return false;
    for (int i = 0; i < rank; ++i)
      if (I.getqn(i+bath_offset()) < 0) return false;
    return true;
  }

  [[nodiscard]] size_t mult(const Invar &I) const override {
    const auto dim = coefficients.dimension(weight(I));
    const size_t spin_dim = mode == SpSpin::su2 ? I.getqn(0) : 1;
    if (dim > std::numeric_limits<size_t>::max() / spin_dim)
      throw std::overflow_error("Combined spin and symplectic degeneracy exceeds the state count range");
    return dim * spin_dim;
  }

  void load() override {
    for (int a = 0; a <= rank; ++a) {
      const int j = local_spin(a);
      if (mode != SpSpin::su2)
        for (int m = -j; m <= j; m += 2) sites.push_back({a,m});
      else
        sites.push_back({a,j});
    }
  }

  [[nodiscard]] std::vector<FusionProduct> fusion_products(const Invar &ancestor) const override {
    std::vector<FusionProduct> result;
    const auto parent = weight(ancestor);
    const int j = spin(ancestor);
    int previous = -1;
    Symplectic::Product products;
    for (size_t i = 0; i < sites.size(); ++i) {
      const auto [a, local] = sites[i];
      if (a != previous) {
        products = coefficients.fuse(parent, a);
        previous = a;
      }
      const int lower = mode != SpSpin::su2 ? j+local : std::abs(j-local);
      const int upper = j+local;
      for (const auto &[child, count] : products)
        for (int spin_label = lower; spin_label <= upper; spin_label += 2) {
          const auto I = sector(spin_label, child);
          for (int copy = 0; copy < count; ++copy) result.push_back({I,i,size_t(copy)});
        }
    }
    return result;
  }

  void make_matrix(typename Symmetry<SC>::Matrix &h, const Step &step, const SubspaceDimensions &layout, const Invar &child,
                   const InvarVec &ancestors, const Opch<SC> &opch, const Coef<SC> &coef) const override {
    const auto n = step.getnn();
    const auto hopping = coef.matrix_chain ? MatrixChain::value_as<SC>(std::conj(coef.matrix_chain->hopping[n](0, 0))) : coef.xi(n, 0);
    if (coef.matrix_chain && isfield()) {
      const auto field = coef.matrix_chain->onsite[n+1](0, 0).real();
      if (field != 0)
        for (const auto i : range0(layout.combs()))
          this->diag_offdiag_function(step, i+1, i+1, SC(field * site(layout.row(i).local).spin), h, layout);
    }
    if (hopping == SC{}) return;
    const int parity = is_even(step.getnn()+1) ? 1 : -1;
    const auto w = weight(child);
    const auto &edges = opch[0][0];
    const Invar first_ket(std::numeric_limits<int>::min());
    const int J = spin(child);
    // All rows of an ancestor are consecutive. Visit only ancestor pairs
    // with a nonzero chain-end operator block in the chosen orientation.
    for (auto first = ancestors.begin(); first != ancestors.end();) {
      const auto last = std::upper_bound(first,ancestors.end(),*first);
      for (auto edge = edges.lower_bound({*first,first_ket}); edge != edges.end() && edge->first.first == *first; ++edge) {
        const auto [in_first,in_last] = std::equal_range(ancestors.begin(),ancestors.end(),edge->first.second);
        for (auto out_row = first; out_row != last; ++out_row) {
          const auto i = size_t(out_row-ancestors.begin());
          const auto bra = layout.row(i);
          for (auto in_row = in_first; in_row != in_last; ++in_row) {
            const auto j = size_t(in_row-ancestors.begin());
            const auto ket = layout.row(j);
            if (std::abs(site(bra.local).irrep-site(ket.local).irrep) == 1)
              add_hopping(h,step,layout,ancestors,opch,i,j,w,J,bra,ket,parity,hopping);
          }
        }
      }
      first = last;
    }
  }

  Opch<SC> recalc_chain_end(const Step &step, const DiagInfo<SC> &diag, const SubspaceStructure &structure) const override {
    const int parity = is_even(step.getnn()+1) ? 1 : -1;
    return chain_end(parity, diag, structure);
  }

  // <J M|T_q|K M'> = <K M'; k q|J M> R(J,K). For one fixed component,
  // the spin trace of the squared CG is (2J+1)/(2k+1); the bath is a spectator.
  double dynamicsusceptibility_factor(const Invar &, const Invar &bra) const override { return mult(bra)/3.; }

  // One electron spin and channel, out of 2 spin and 2k Nambu components.
  double specdens_factor(const Invar &, const Invar &bra) const override { return mult(bra)/(4.*rank); }

  MatrixElements<SC> recalc_doublet(const DiagInfo<SC> &diag, const SubspaceStructure &layout, const MatrixElements<SC> &old) const override {
    auto result = recalc_impurity(diag, layout, old, 1, {1}, -1);
    coefficients.release_weight_spaces();
    return result;
  }

  MatrixElements<SC> recalc_triplet(const DiagInfo<SC> &diag, const SubspaceStructure &layout, const MatrixElements<SC> &old) const override {
    return recalc_spin_tensor(diag, layout, old, 1);
  }
  MatrixElements<SC> recalc_quintet(const DiagInfo<SC> &diag, const SubspaceStructure &layout, const MatrixElements<SC> &old) const override {
    return recalc_spin_tensor(diag, layout, old, 2);
  }

  MatrixElements<SC> recalc_spin_tensor(const DiagInfo<SC> &diag, const SubspaceStructure &structure,
                                        const MatrixElements<SC> &old, const int tensor_rank) const {
    return recalc_impurity(diag, structure, old, 2*tensor_rank, {}, 1);
  }

  SpTensor<SC> recalc_sp_tensor(const DiagInfo<SC> &diag, const SubspaceStructure &structure, const SpTensor<SC> &old) const override {
    SpTensor<SC> result{old.spin,old.weight,old.parity,{}};
    for (const auto d : range0(old.copies.size()))
      recalc_copy(diag,structure,old.copies[d],old.spin,old.weight,old.parity,int(d),result.copies);
    coefficients.release_weight_spaces();
    return result;
  }

 private:
  // The legacy spin and electron families have exactly one embedding.
  MatrixElements<SC> recalc_impurity(const DiagInfo<SC> &diag, const SubspaceStructure &structure, const MatrixElements<SC> &old,
                                     const int k, const Symplectic::Weight &mu, const int parity) const {
    std::vector<MatrixElements<SC>> copies(1);
    recalc_copy(diag,structure,old,k,mu,parity,0,copies);
    return std::move(copies.front());
  }

  void recalc_copy(const DiagInfo<SC> &diag, const SubspaceStructure &structure, const MatrixElements<SC> &old,
                   const int k, const Symplectic::Weight &mu, const int parity, const int d, std::vector<MatrixElements<SC>> &result) const {
    if (old.empty()) return;
    const auto op = sector(k,mu);
    const bool singlet = mu == Symplectic::Weight{};
    const bool fundamental = mu == Symplectic::Weight{1};
    // The bath string uses the Sp centre. If the physical grade differs,
    // changing the impurity sector changes the bath gauge by (-1)^a.
    const bool string = parity != Symplectic::fermion_sign(mu);
    std::map<std::array<int,5>, double> spin_factors;
    const Invar first_ket(std::numeric_limits<int>::min());
    for (const auto &[bra, eig] : diag) {
      if (!eig.getnrstored()) continue;
      const auto J = spin(bra);
      const auto &left = structure.at(bra);
      const auto w = weight(bra);
      // All Sp irreps are self-dual: the reverse fusion has the same
      // multiplicity. Project onto the forward embeddings (ket x mu -> bra).
      const auto partners = singlet ? Symplectic::Product{{w,1}} : coefficients.fuse(w,mu);
      const int first_spin = mode == SpSpin::su2 ? std::abs(J-k) : J-k;
      const int last_spin = mode == SpSpin::su2 ? J+k : J-k;
      for (const auto &[v,count] : partners) for (int K = first_spin; K <= last_spin; K += 2) {
        const auto ket = sector(K,v);
        if (!diag.size_subspace(ket)) continue;
        const auto &right = structure.at(ket);
        const auto &parents = right.ancestor_labels();
        std::vector<std::vector<Recalc<SC>>> tables(count);
        for (const auto i : range0(left.combs())) {
          const auto out = left.row(i);
          for (auto block = old.lower_bound({out.ancestor,first_ket}); block != old.end() && block->first.first == out.ancestor; ++block) {
            const auto &parent = block->first.second;
            const auto [first,last] = std::equal_range(parents.begin(),parents.end(),parent);
            for (auto it = first; it != last; ++it) {
              const auto p = size_t(it-parents.begin());
              const auto in = right.row(p);
              if (out.local != in.local || (singlet && out.copy != in.copy)) continue;
              const auto a = spin(out.ancestor), b = spin(parent), l = site(out.local).spin;
              const auto [factor, fresh] = spin_factors.try_emplace({J,K,a,b,l}, 0.);
              if (fresh) factor->second = mode == SpSpin::su2 ? SP2K::tensor_factor(k,J,K,a,b,l) : 1.;
              if (factor->second == 0.) continue;
              const double spin_factor = string && site(in.local).irrep%2 ? -factor->second : factor->second;
              for (int c = 0; c < count; ++c) {
                const double bath = singlet ? 1. : fundamental ? coefficients.propagate(w,v,branch(out),branch(in))
                                                              : coefficients.propagate(w,v,branch(out),branch(in),mu,c,d);
                if (bath != 0.) tables[c].push_back({i+1,p+1,out.ancestor,parent,spin_factor*bath});
              }
            }
          }
        }
        for (const auto c : range0(tables.size())) {
          if (tables[c].empty()) continue;
          auto matrix = this->recalc_general(diag,structure,old,bra,ket,tables[c],op);
          if (!matrix) continue;
          if (result.size() <= c) result.resize(c+1);
          auto &target = result[c][{bra,ket}];
          if (target.size()) target += *matrix;
          else target = std::move(*matrix);
        }
      }
    }
  }

 public:
  Opch<SC> chain_end(const int parity, const DiagInfo<SC> &diag, const SubspaceStructure &structure) const {
    Opch<SC> result(this->P);
    auto &operator_blocks = result[0][0];
    for (const auto &[ket, eig] : diag) {
      if (!eig.getnrstored()) continue;
      const auto ket_weight = weight(ket);
      const int j = spin(ket);
      const auto &ket_layout = structure.at(ket);
      for (const auto &product : coefficients.fuse(ket_weight, 1)) {
        const auto &bra_weight = product.first;
        for (int b = mode == SpSpin::su2 ? std::abs(j-1) : j+1; b <= j+1; b += 2) {
          const auto bra = sector(b,bra_weight);
          if (!diag.size_subspace(bra)) continue;
          const auto &bra_layout = structure.at(bra);
          RecalcFTable<SC> table;
          const auto &parents = ket_layout.ancestor_labels();
          for (const auto i : range0(bra_layout.combs())) {
            const auto out = bra_layout.row(i);
            const auto [first,last] = std::equal_range(parents.begin(),parents.end(),out.ancestor);
            for (auto it = first; it != last; ++it) {
              const auto p = size_t(it-parents.begin());
              const auto in = ket_layout.row(p);
              if (std::abs(site(out.local).irrep-site(in.local).irrep) != 1) continue;
              const double spin_factor = end_spin(b,j,out,in);
              if (std::abs(spin_factor) < 1e-14) continue;
              const auto out_branch = branch(out);
              const double factor = spin_factor * local_creation(out.local,in.local,parity) * Symplectic::fermion_sign(out_branch.ancestor)
                                  * coefficients.end(bra_weight,ket_weight,out_branch,branch(in));
              if (std::abs(factor) > 1e-14) table.push_back({i+1,p+1,factor});
            }
          }
          if (!table.empty()) operator_blocks.emplace(Twoinvar{bra,ket}, this->recalc_f(diag,bra,ket,table));
        }
      }
    }
    coefficients.release_weight_spaces();
    return result;
  }

  explicit SymmetrySP2K(const Params &P) : SymmetrySP2K(P,SpSpin::none) {}
 protected:
  SymmetrySP2K(const Params &P, SpSpin mode) : SymmetrySP2K(P, mode, make_labels(P,mode)) {}

 private:
  using Matrix = typename Symmetry<SC>::Matrix;
  const int rank;
  const SpSpin mode;
  [[nodiscard]] int bath_offset() const { return mode == SpSpin::none ? 0 : 1; }
  const Symplectic::Coefficients coefficients;
  std::vector<Local> sites;

  struct OperatorLabels { Invar singlet, fermion; };

  static OperatorLabels make_labels(const Params &P, const SpSpin mode) {
    static_assert(1 + Symplectic::max_rank <= Invar::MAX_INVDIM);
    if (P.channels == 0 || P.channels > size_t(Symplectic::max_rank))
      throw std::invalid_argument("Symplectic rank must be between 1 and " + std::to_string(Symplectic::max_rank));
    std::vector<InvarStructure> structure;
    if (mode == SpSpin::rotation) structure.push_back({"R4", mod4});
    else if (mode != SpSpin::none) structure.push_back({mode == SpSpin::axial ? "SSZ" : "SS", additive});
    for (const auto a : range1(P.channels)) structure.push_back({"a"+std::to_string(a), highest_weight});
    initInvar(structure);
    InvType labels(structure.size(),0);
    if (mode == SpSpin::su2 || mode == SpSpin::axial) labels[0] = 1;
    const Invar singlet(labels);
    if (mode != SpSpin::none) ++labels[0];
    labels[mode == SpSpin::none ? 0 : 1] = 1;
    return {singlet,Invar(labels)};
  }

  static std::vector<TDTrace> traces(const SpSpin mode) {
    if (mode == SpSpin::axial) return {td::sz("<Sz>"),td::sz_square("<Sz^2>"),{"Tchi_z", [](const Invar &I) { return SZ(I.getqn(0)); }, true}};
    if (mode == SpSpin::su2) return {td::su2_z_square("<Sz^2>","SS"),td::su2_z_square("Tchi_z","SS")};
    return {};
  }

  SymmetrySP2K(const Params &P, const SpSpin mode, const OperatorLabels &labels)
    : Symmetry<SC>(P,traces(mode),labels.singlet,labels.fermion), rank(int(P.channels)), mode(mode), coefficients(rank) {}

 public:
  [[nodiscard]] Symplectic::Weight weight(const Invar &I) const {
    Symplectic::Weight labels{};
    for (int i = 0; i < rank; ++i) labels[i] = I.getqn(i+bath_offset());
    return Symplectic::from_dynkin(labels,rank);
  }

  [[nodiscard]] Symplectic::Branch branch(const CouplingRow &row) const {
    return {weight(row.ancestor),site(row.local).irrep,int(row.copy)};
  }

 private:
  [[nodiscard]] int local_spin(const int a) const { return rank-a; }

  [[nodiscard]] double local_creation(const size_t out, const size_t in, const int parity) const {
    using SU2Shell::clebsch_gordan;
    const int a = site(in).irrep, b = site(out).irrep;
    const int j = local_spin(a), j_out = local_spin(b);
    const double fock = b > a ? 1. : parity / std::sqrt(j+1.);
    return coefficients.local_creation(b,a) * fock / clebsch_gordan(j,-j,1,1,j_out,1-j);
  }

  [[nodiscard]] double hopping_spin(const int J, const CouplingRow &out, const CouplingRow &in) const {
    using SU2Shell::clebsch_gordan;
    const auto [a,A] = site(out.local);
    const auto [b,B] = site(in.local);
    if (mode != SpSpin::su2) {
      // The old edge already selects its sectors. In a merged spin
      // sector only the local projection still has a definite increment.
      if (B != A+1) return 0.;
      return clebsch_gordan(local_spin(a),A,1,1,local_spin(b),B);
    }
    return SP2K::hopping_spin(J,A,B,spin(out.ancestor),spin(in.ancestor));
  }

  [[nodiscard]] double end_spin(const int J, const int K, const CouplingRow &out, const CouplingRow &in) const {
    using SU2Shell::clebsch_gordan;
    const auto [a,A] = site(out.local);
    const auto [b,B] = site(in.local);
    if (mode != SpSpin::su2) return clebsch_gordan(local_spin(b),B,1,1,local_spin(a),A);
    const int j = spin(out.ancestor);
    double result = 0.;
    for (int m = -B; m <= B; m += 2)
      result += clebsch_gordan(j,J-1-m,A,m+1,J,J)
              * clebsch_gordan(j,J-1-m,B,m,K,J-1)
              * clebsch_gordan(B,m,1,1,A,m+1);
    return result / clebsch_gordan(K,J-1,1,1,J,J);
  }

  void add_hopping(Matrix &h, const Step &step, const SubspaceDimensions &layout, const InvarVec &ancestors, const Opch<SC> &opch,
                   const size_t i, const size_t j, const Symplectic::Weight &child, const int spin,
                   const CouplingRow &out, const CouplingRow &in, const int parity, const SC hopping) const {
    const double spin_factor = hopping_spin(spin,out,in);
    if (std::abs(spin_factor) < 1e-14) return;
    const auto in_branch = branch(in);
    // Site order is ancestor first in the g-fermion Fock space: g_old^+
    // P_old tensor g_local. The adjoint orientation uses the other string.
    const double factor = spin_factor * local_creation(in.local,out.local,parity) * Symplectic::fermion_sign(in_branch.ancestor)
                        * coefficients.hopping(child,branch(out),in_branch);
    if (std::abs(factor) > 1e-14)
      this->offdiag_function_impl(step,i+1,j+1,0,0,hopping*factor,h,layout,ancestors,opch);
  }
};

template<scalar SC>
class SymmetrySP2KSU2 : public SymmetrySP2K<SC> {
 public:
  explicit SymmetrySP2KSU2(const Params &P) : SymmetrySP2K<SC>(P,SpSpin::su2) {}
};

template<scalar SC>
class SymmetrySP2KSZ : public SymmetrySP2K<SC> {
 public:
  explicit SymmetrySP2KSZ(const Params &P) : SymmetrySP2K<SC>(P,SpSpin::axial) {}
};

template<scalar SC>
class SymmetrySP2KZ4 : public SymmetrySP2K<SC> {
 public:
  explicit SymmetrySP2KZ4(const Params &P) : SymmetrySP2K<SC>(P,SpSpin::rotation) {}
};

// Spin coordinates at every Wilson site are quantized along the selected axis.
template<scalar SC> using SymmetrySP2KX4 = SymmetrySP2KZ4<SC>;
template<scalar SC> using SymmetrySP2KY4 = SymmetrySP2KZ4<SC>;

} // namespace NRG
#endif
