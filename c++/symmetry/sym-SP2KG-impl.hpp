#ifndef NRG_SYMMETRY_SP2KG_HPP
#define NRG_SYMMETRY_SP2KG_HPP

#include "matrix.hpp"
#include "recalc.hpp"
#include "sp2k-spin.hpp"
#include "symplectic.hpp"

#include <numeric>

namespace NRG {

// One common spin and independent type-C factors. Couple the site spins
// from left to right, then couple the ancestor to the complete site.
template<scalar S>
class SymmetrySP2KG : public Symmetry<S> {
  using Weight = Symplectic::Weight;
  using Matrix = Matrix_traits<S>;
  struct Local {
    Weight degree{}; // primitive degree in each factor
    Weight path{};   // intermediate doubled spins, including the final one
    int spin = 0;
    int projection = 0; // doubled M of the coupled shell (axial basis)
  };
  struct Group {
    int rank;
    size_t offset;
    std::unique_ptr<Symplectic::Coefficients> coeff;
    ::Eigen::MatrixXd creation; // local spinor, even Wilson site

    Weight weight(const Invar &sector) const {
      Weight labels{};
      for (int i = 0; i < rank; ++i) labels[i] = sector.getqn(1+offset+i);
      return Symplectic::from_dynkin(labels,rank);
    }
    void set(InvType &labels, const Weight &w) const {
      for (int i = 0; i < rank; ++i) labels[1+offset+i] = w[i] - (i+1 < rank ? w[i+1] : 0);
    }
  };
  std::vector<Group> groups;
  std::vector<Local> sites;
  const bool axial;

  static Invar init(const Params &P, const bool axial) {
    std::vector<InvarStructure> structure{{axial ? "SSZ" : "SS",additive}};
    for (const auto g : range0(P.sp_groups.size())) {
      const auto rank = P.sp_groups[g];
      if (rank < 1 || rank > Symplectic::max_rank || structure.size()+rank > Invar::MAX_INVDIM)
        throw std::invalid_argument("Invalid symplectic group rank");
      for (const auto i : range1(rank)) structure.push_back({"a"+std::to_string(g)+"_"+std::to_string(i),highest_weight});
    }
    if (P.sp_groups.empty() || structure.size() != P.channels+1)
      throw std::invalid_argument("Symplectic groups must sum to channels");
    initInvar(structure);
    InvType labels(structure.size(),0);
    labels[0] = 1;
    return Invar(labels);
  }

  void extend(Local site, const size_t g) {
    if (g == groups.size()) {
      for (int m = axial ? -site.spin : site.spin; m <= site.spin; m += 2) {
        site.projection = m;
        sites.push_back(site);
      }
      return;
    }
    const int left = site.spin;
    for (int a = 0; a <= groups[g].rank; ++a) {
      site.degree[g] = a;
      const int j = groups[g].rank-a;
      for (int J = std::abs(left-j); J <= left+j; J += 2) {
        site.path[g] = site.spin = J;
        extend(site,g+1);
      }
    }
  }

  // Carry a tensor from leaf g up the spin coupling tree. Distinct paths
  // with the same final spin are separate local multiplets.
  double local_tensor(const size_t g, const int k, const Local &out, const Local &in) const {
    for (const auto h : range0(groups.size()))
      if ((h != g && out.degree[h] != in.degree[h]) || (h < g && out.path[h] != in.path[h])) return 0.;
    double r = 1.;
    for (size_t h = g; h < groups.size(); ++h) {
      const int J = out.path[h], K = in.path[h];
      if (std::abs(J-K) > k || J+K < k) return 0.;
      const int b = groups[h].rank-in.degree[h];
      if (h == g) r *= SP2K::second_factor(k,J,K,groups[h].rank-out.degree[h],b,h ? in.path[h-1] : 0);
      else r *= SP2K::tensor_factor(k,J,K,out.path[h-1],in.path[h-1],b);
    }
    return r;
  }

  double creation(const size_t g, const size_t out, const size_t in, const int parity) const {
    const auto value = groups[g].creation(out,in);
    return sites[out].degree[g] < sites[in].degree[g] ? parity*value : value;
  }

  // Consecutive product copies in mixed radix, last factor fastest.
  Weight copies(const CouplingRow &row, const Invar &child) const {
    Weight result{};
    auto c = row.copy;
    for (size_t h = groups.size(); c; ) {
      const auto &group = groups.at(--h);
      const auto count = group.coeff->fuse(group.weight(row.ancestor),sites[row.local].degree[h]).at(group.weight(child));
      result[h] = int(c%count);
      c /= count;
    }
    return result;
  }

  enum class Action { hopping, end, propagate };

  double recouple(const size_t g, const Invar &bra, const Invar &ket, const CouplingRow &out, const CouplingRow &in, const Action action) const {
    const auto a = copies(out,bra), b = copies(in,ket);
    for (const auto h : range0(groups.size()))
      if (h != g && a[h] != b[h]) return 0.;
    const auto &group = groups[g];
    const Symplectic::Branch x{group.weight(out.ancestor),sites[out.local].degree[g],a[g]};
    const Symplectic::Branch y{group.weight(in.ancestor),sites[in.local].degree[g],b[g]};
    const auto w = group.weight(bra);
    if (action == Action::hopping) return group.coeff->hopping(w,x,y);
    const auto v = group.weight(ket);
    return action == Action::end ? group.coeff->end(w,v,x,y) : group.coeff->propagate(w,v,x,y);
  }

  int sign(const Invar &I) const {
    // Product of the Sp centre characters: the box count modulo two
    // is the sum of the odd-numbered Dynkin labels in each factor.
    int parity = 0;
    for (const auto &group : groups)
      for (int i = 0; i < group.rank; i += 2) parity ^= I.getqn(1+group.offset+i) & 1;
    return parity ? -1 : 1;
  }

  // For a fermion only the active factor fuses. A spin tensor has no
  // active bath factor (g == groups.size()).
  template<typename F>
  void partners(const Invar &I, const size_t g, const int k, F visit) const {
    InvType labels;
    for (const auto i : range0(this->P.channels+1)) labels.push_back(I.getqn(i));
    const auto spins = [&] {
      // In the axial basis k is the directed change of doubled projection.
      for (int j = axial ? spin(I)+k : std::abs(spin(I)-k); j <= spin(I)+k; j += 2) {
        labels[0] = j+1;
        visit(Invar(labels));
      }
    };
    if (g == groups.size()) return spins();
    const auto &group = groups[g];
    for (const auto &entry : group.coeff->fuse(group.weight(I),1)) {
      group.set(labels,entry.first);
      spins();
    }
  }

  static std::vector<TDTrace> traces(const bool axial) {
    if (axial) return {td::sz("<Sz>"),td::sz_square("<Sz^2>"),{"Tchi_z",[](const Invar &I) { return spin(I)/2.; },true}};
    return {td::su2_z_square("<Sz^2>","SS"),td::su2_z_square("Tchi_z","SS")};
  }

 protected:
  SymmetrySP2KG(const Params &P, const bool axial_)
    : Symmetry<S>(P,traces(axial_),init(P,axial_)), axial(axial_) {
    size_t offset = 0;
    for (int rank : P.sp_groups) {
      groups.push_back({rank,offset,std::make_unique<Symplectic::Coefficients>(rank),{}});
      offset += rank;
    }
  }

 public:
  static int spin(const Invar &I) { return I.getqn(0)-1; }
  bool isfield() const override { return axial; }
  bool uses_explicit_fusion() const override { return true; }
  bool Invar_allowed(const Invar &I) const override {
    if (!axial && spin(I) < 0) return false;
    for (const auto i : range1(this->P.channels))
      if (I.getqn(i) < 0) return false;
    return true;
  }
  size_t mult(const Invar &I) const override {
    size_t d = axial ? 1 : I.getqn(0);
    for (const auto &group : groups) {
      const auto n = group.coeff->dimension(group.weight(I));
      if (d > std::numeric_limits<size_t>::max()/n) throw std::overflow_error("Symplectic product dimension overflow");
      d *= n;
    }
    return d;
  }
  double dynamicsusceptibility_factor(const Invar &, const Invar &bra) const override { return mult(bra)/3.; }

  void load() override {
    extend({},0);
    for (const auto g : range0(groups.size())) {
      auto &group = groups[g];
      group.creation = ::Eigen::MatrixXd::Zero(sites.size(),sites.size());
      for (const auto i : range0(sites.size()))
        for (const auto j : range0(sites.size())) {
          const auto &out = sites[i], &in = sites[j];
          const int b = out.degree[g], a = in.degree[g];
          if (std::abs(a-b) != 1) continue;
          if (axial && out.projection != in.projection+1) continue;
          double r = local_tensor(g,1,out,in);
          if (axial) r *= SU2Shell::clebsch_gordan(in.spin,in.projection,1,1,out.spin,out.projection);
          if (r == 0.) continue;
          const int l = group.rank-a;
          // Fock order: ancestor, group 0, group 1, ... . The ancestor
          // string is applied separately when a whole site is appended.
          const int prefix = std::accumulate(in.degree.begin(),in.degree.begin()+g,0);
          const double fock = (prefix%2 ? -1. : 1.) * (b > a ? 1. : 1./std::sqrt(l+1.));
          group.creation(i,j) = r*fock*group.coeff->local_creation(b,a)/SU2Shell::clebsch_gordan(l,-l,1,1,group.rank-b,1-l);
        }
    }
  }

  int site_spin(const size_t i) const { return sites[i].spin; }
  int site_projection(const size_t i) const { return sites[i].projection; }
  double group_spin(const size_t g, const size_t i, const size_t j) const {
    const int l = groups[g].rank-sites[j].degree[g];
    if (!l || sites[i].degree != sites[j].degree) return 0.;
    return std::sqrt(l*(l+2.)/4.)*local_tensor(g,2,sites[i],sites[j]);
  }

  std::vector<FusionProduct> fusion_products(const Invar &ancestor) const override {
    std::vector<FusionProduct> result;
    InvType labels(this->P.channels+1,0);
    for (const auto i : range0(sites.size())) {
      const auto &site = sites[i];
      const auto fuse = [&](auto &self, const size_t g, const size_t count) -> void {
        if (g == groups.size()) {
          const int upper = spin(ancestor)+site.projection;
          for (int j = axial ? upper : std::abs(spin(ancestor)-site.spin); j <= upper; j += 2) {
            labels[0] = j+1;
            for (const auto copy : range0(count)) result.push_back({Invar(labels),i,copy});
          }
          return;
        }
        const auto &group = groups[g];
        for (const auto &[w,m] : group.coeff->fuse(group.weight(ancestor),site.degree[g])) {
          group.set(labels,w);
          self(self,g+1,count*m);
        }
      };
      fuse(fuse,0,1);
    }
    return result;
  }

  void make_matrix(Matrix &h, const Step &step, const SubspaceDimensions &layout, const Invar &child,
                   const InvarVec &ancestors, const Opch<S> &opch, const Coef<S> &coef) const override {
    const int parity = is_even(step.getnn()+1) ? 1 : -1;
    const Invar lower(std::numeric_limits<int>::min());
    std::map<std::array<int,4>,double> spin_factors;
    for (const auto g : range0(groups.size())) {
      const auto t = coef.xi(step.getnn(),groups[g].offset);
      if (t == S{}) continue;
      const auto &edges = opch[g][0];
      for (auto first = ancestors.begin(); first != ancestors.end();) {
        const auto last = std::upper_bound(first,ancestors.end(),*first);
        for (auto edge = edges.lower_bound({*first,lower}); edge != edges.end() && edge->first.first == *first; ++edge) {
          const auto &parent = edge->first.second;
          const auto [start,stop] = std::equal_range(ancestors.begin(),ancestors.end(),parent);
          const int string = sign(parent);
          for (auto x = first; x != last; ++x) {
            const auto i = size_t(x-ancestors.begin());
            const auto out = layout.row(i);
            for (auto y = start; y != stop; ++y) {
              const auto j = size_t(y-ancestors.begin());
              const auto in = layout.row(j);
              const auto r = creation(g,in.local,out.local,parity);
              if (r == 0.) continue;
              double angular = 1.;
              if (!axial) {
                const int A = site_spin(out.local), B = site_spin(in.local);
                const auto [it,fresh] = spin_factors.try_emplace({A,B,spin(*first),spin(parent)},0.);
                if (fresh) it->second = SP2K::hopping_spin(spin(child),A,B,spin(*first),spin(parent));
                angular = it->second;
              }
              const double factor = string*r*angular*recouple(g,child,child,out,in,Action::hopping);
              if (std::abs(factor) > 1e-14)
                this->offdiag_function_impl(step,i+1,j+1,g,0,t*factor,h,layout,ancestors,opch);
            }
          }
        }
        first = last;
      }
    }
  }

  Opch<S> recalc_chain_end(const Step &step, const DiagInfo<S> &diag, const SubspaceStructure &layout) const override {
    return chain_end(is_even(step.getnn()+1) ? 1 : -1,diag,layout);
  }

  Opch<S> chain_end(const int parity, const DiagInfo<S> &diag, const SubspaceStructure &layout) const {
    Opch<S> result(this->P);
    std::map<std::array<int,5>,double> factors;
    for (const auto g : range0(groups.size())) {
      for (const auto &[sector,eig] : diag) {
        if (!eig.getnrstored()) continue;
        const auto &right = layout.at(sector);
        const auto &parents = right.ancestor_labels();
        partners(sector,g,1,[&, &ket = sector](const Invar &bra) {
          if (!diag.size_subspace(bra)) return;
          const auto &left = layout.at(bra);
          RecalcFTable<S> table;
          for (const auto i : range0(left.combs())) {
            const auto out = left.row(i);
            const auto [first,last] = std::equal_range(parents.begin(),parents.end(),out.ancestor);
            for (auto it = first; it != last; ++it) {
              const auto j = size_t(it-parents.begin());
              const auto in = right.row(j);
              const auto r = creation(g,out.local,in.local,parity);
              if (r == 0.) continue;
              double angular = 1.;
              if (!axial) {
                const int J = spin(bra), K = spin(ket), a = site_spin(out.local), b = site_spin(in.local), l = spin(out.ancestor);
                const auto [f,fresh] = factors.try_emplace({J,K,a,b,l},0.);
                if (fresh) f->second = SP2K::second_factor(1,J,K,a,b,l);
                angular = f->second;
              }
              const double factor = r*angular*sign(out.ancestor)*recouple(g,bra,ket,out,in,Action::end);
              if (std::abs(factor) > 1e-14) table.push_back({i+1,j+1,factor});
            }
          }
          if (!table.empty()) result[g][0].emplace(Twoinvar{bra,ket},this->recalc_f(diag,bra,ket,table));
        });
      }
      groups[g].coeff->release_weight_spaces();
    }
    return result;
  }

  MatrixElements<S> recalc_triplet(const DiagInfo<S> &diag, const SubspaceStructure &layout, const MatrixElements<S> &old) const override {
    return propagate(diag,layout,old,2,groups.size());
  }
  MatrixElements<S> recalc_quintet(const DiagInfo<S> &diag, const SubspaceStructure &layout, const MatrixElements<S> &old) const override {
    return propagate(diag,layout,old,4,groups.size());
  }
  SpTensor<S> recalc_sp_tensor(const DiagInfo<S> &diag, const SubspaceStructure &layout, const SpTensor<S> &old) const override {
    const auto g = Symplectic::fundamental_group(old.weight,this->P.sp_groups);
    auto blocks = propagate(diag,layout,old.copies.at(0),1,g);
    groups[g].coeff->release_weight_spaces();
    SpTensor<S> result{1,old.weight,-1,{}};
    result.copies.push_back(std::move(blocks));
    return result;
  }

 private:
  MatrixElements<S> propagate(const DiagInfo<S> &diag, const SubspaceStructure &layout, const MatrixElements<S> &old,
                              const int k, const size_t g) const {
    MatrixElements<S> result;
    const Invar lower(std::numeric_limits<int>::min());
    InvType labels(this->P.channels+1,0);
    labels[0] = k+1;
    if (g < groups.size()) labels[1+groups[g].offset] = 1;
    const Invar op(labels);
    std::map<std::array<int,5>,double> factors;
    for (const auto &[sector,eig] : diag) {
      if (!eig.getnrstored()) continue;
      const auto &left = layout.at(sector);
      partners(sector,g,axial ? -k : k,[&, &bra = sector](const Invar &ket) {
        if (!diag.size_subspace(ket)) return;
        const auto &right = layout.at(ket);
        const auto &parents = right.ancestor_labels();
        std::vector<Recalc<S>> table;
        for (const auto i : range0(left.combs())) {
          const auto out = left.row(i);
          for (auto block = old.lower_bound({out.ancestor,lower}); block != old.end() && block->first.first == out.ancestor; ++block) {
            const auto &parent = block->first.second;
            const auto [first,last] = std::equal_range(parents.begin(),parents.end(),parent);
            for (auto it = first; it != last; ++it) {
              const auto j = size_t(it-parents.begin());
              const auto in = right.row(j);
              if (out.local != in.local) continue;
              double angular = 1.;
              if (!axial) {
                const int J = spin(bra), K = spin(ket), a = spin(out.ancestor), b = spin(parent), l = site_spin(out.local);
                const auto [f,fresh] = factors.try_emplace({J,K,a,b,l},0.);
                if (fresh) f->second = SP2K::tensor_factor(k,J,K,a,b,l);
                angular = f->second;
              }
              const double bath = g == groups.size() ? double(out.copy == in.copy) : recouple(g,bra,ket,out,in,Action::propagate);
              if (bath != 0.) table.push_back({i+1,j+1,out.ancestor,parent,angular*bath});
            }
          }
        }
        if (!table.empty()) this->recalc_table(diag,layout,old,bra,ket,op,result,[&]() -> const auto & { return table; });
      });
    }
    return result;
  }
};

template<scalar S>
class SymmetrySP2KGSU2 : public SymmetrySP2KG<S> {
 public:
  explicit SymmetrySP2KGSU2(const Params &P) : SymmetrySP2KG<S>(P,false) {}
};

template<scalar S>
class SymmetrySP2KGSZ : public SymmetrySP2KG<S> {
 public:
  explicit SymmetrySP2KGSZ(const Params &P) : SymmetrySP2KG<S>(P,true) {}
};

} // namespace NRG
#endif
