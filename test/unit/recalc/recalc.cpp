#include <gtest/gtest.h>
#include <gsl/gsl_sf_coupling.h>

#include <cmath>
#include <complex>
#include <initializer_list>
#include <filesystem>
#include <numeric>
#include <string>
#include <vector>

#include <core.hpp>
#include <recalc.hpp>
#include <su2_shell.hpp>
#include "test_common.hpp"

using namespace NRG;

#ifdef NRG_SYM_MORE
TEST(recalc, isospin_spin_trace) {
  Params P;
  for (const auto type : {"ISO", "ISO2"}) {
    const auto sym = set_symmetry<std::complex<double>>(P, type, 2);
    // Sum over both isospin projections and one Cartesian spin component.
    // The second argument is the bra, even for downward transitions.
    EXPECT_DOUBLE_EQ(sym->dynamicsusceptibility_factor(Invar(2, 2), Invar(2, 4)), 8.0 / 3.0);
    EXPECT_DOUBLE_EQ(sym->dynamicsusceptibility_factor(Invar(2, 4), Invar(2, 2)), 4.0 / 3.0);
    EXPECT_DOUBLE_EQ(sym->dynamicsusceptibility_factor(Invar(1, 2), Invar(1, 2)), 2.0 / 3.0);
  }
  const auto axial = set_symmetry<std::complex<double>>(P, "ISOSZ", 2);
  EXPECT_DOUBLE_EQ(axial->dynamicsusceptibility_factor(Invar(3, 1), Invar(3, 3)), 3.0);
  EXPECT_DOUBLE_EQ(axial->dynamicsusceptibility_factor(Invar(3, 3), Invar(3, 1)), 3.0);
}

TEST(recalc, SP2KGSU2_independent_outer_copies) {
  Params P;
  P.sp_groups = {3,3};
  const auto sym = set_symmetry<double>(P,"SP2KGSU2",6);
  const Invar parent(InvType{1,1,1,0,1,1,0});
  DiagInfo<double> previous, diag;
  previous[parent] = NRG::Eigen<double>(std::vector{0.},1.);
  const SubspaceStructure structure(previous,*sym);
  // Both Sp(6) factors have two copies of (1,1,0) in (1,1,0) x omega_2.
  // Coupling the two spin-1/2 leaves to zero gives four copies, plus
  // the spin singlet from two omega_0 leaves.
  ASSERT_EQ(structure.at(parent).combs(),5);
  size_t states = 0;
  for (const auto &[child,layout] : structure) {
    diag[child] = NRG::Eigen<double>(std::vector<double>(layout.total()),1.);
    states += sym->mult(child)*layout.total();
  }
  ASSERT_EQ(states,64u*64u*4096u);
  split_in_blocks(diag,structure);
  const auto ends = sym->recalc_chain_end(Step(P),diag,structure);
  ASSERT_EQ(ends.size(),2);
  for (const auto &end : ends) {
    // Sum over spin and Nambu components: sum_q f_q^dagger f_q = 2k I.
    auto gram = zero_matrix<double>(5);
    for (const auto &[pair,m] : end.at(0))
      if (pair.second == parent) gram.noalias() += (double(sym->mult(pair.first))/sym->mult(parent))*m.adjoint()*m;
    EXPECT_TRUE(gram.isApprox(6.*Matrix_traits<double>::Identity(5,5),1e-12)) << gram;
  }
}

TEST(recalc, SP2KSZ_scalar_is_diagonal_in_fusion_copies) {
  using S = std::complex<double>;
  Params P;
  const auto sym = set_symmetry<S>(P, "SP2KSZ", 3);
  // (1,1,0) occurs twice in (1,1,0) x omega_2. The same child also
  // receives a distinct local multiplet (omega_0) with the same axial spin.
  const Invar parent(InvType{1,1,1,0}), child(InvType{2,1,1,0});
  DiagInfo<S> previous, diag;
  previous[parent] = NRG::Eigen<S>(std::vector{0., 1.}, 1.);
  const SubspaceStructure structure(previous, *sym);
  const auto &layout = structure.at(child);
  ASSERT_EQ(layout.combs(), 3);
  ASSERT_EQ(layout.row(1).local, layout.row(2).local);
  ASSERT_NE(layout.row(1).copy, layout.row(2).copy);
  diag[child] = NRG::Eigen<S>(std::vector<double>(layout.total()), 1.);
  split_in_blocks(diag, structure);
  Matrix_traits<S> block(2, 2);
  block << 1., S(.25, .75), S(.25, -.75), -2.;
  MatrixElements<S> old;
  old[{parent,parent}] = block;
  const auto propagated = sym->recalc_singlet(diag, structure, old, 1);
  auto expected = zero_matrix<S>(layout.total());
  for (const auto i : range0(layout.combs()))
    expected.block(layout.offset(i), layout.offset(i), 2, 2) = block;
  EXPECT_TRUE(propagated.at({child,child}).isApprox(expected, 1e-14));
}

TEST(recalc, SP2KSZ_FDM_traces_each_fusion_copy_once) {
  using S = std::complex<double>;
  Params P;
  const auto sym = set_symmetry<S>(P, "SP2KSZ", 3);
  P.Nmax = 2;
  const Invar parent(InvType{1,1,1,0}), child(InvType{2,1,1,0});
  DiagInfo<S> previous, diag;
  previous[parent] = NRG::Eigen<S>(std::vector{0., 1.}, 1.);
  const SubspaceStructure structure(previous, *sym);
  const auto &layout = structure.at(child);
  ASSERT_EQ(layout.combs(), 3);
  ASSERT_NE(layout.row(1).copy, layout.row(2).copy);
  diag[child] = NRG::Eigen<S>(std::vector<double>(layout.total()), 1.);
  split_in_blocks(diag, structure);
  BackiterStore store(0, 2);
  store[0] = BackiterSubs(previous, {});
  store[1] = BackiterSubs(diag, structure);
  // Pure state coherent across the three product rows. The trace keeps
  // coherence within each two-state ancestor block, but none between rows.
  ::Eigen::VectorXcd v(6);
  v << 1., S(.2,.3), -.4, S(0.,-.7), .6, 1.;
  DensMatElements<S> rho;
  rho[child] = v * v.adjoint();
  auto expected = zero_matrix<S>(2);
  for (const auto i : range0(layout.combs())) expected += rho.at(child).block(2*i, 2*i, 2, 2);
  const auto reduced = calc_fulldensitymatrix_iterN(Step(P), diag, rho, 1, ThermoStore<S>(0,2), store, Stats<S>(P,{},0.), *sym, P);
  EXPECT_TRUE(reduced.at(parent).isApprox(expected, 1e-14));
}

TEST(recalc, SP2KSU2_stretched_spin_tensors_preserve_fusion_copies) {
  using S = std::complex<double>;
  Params P;
  const auto sym = set_symmetry<S>(P, "SP2KSU2", 3);
  const Invar parent(InvType{3,1,1,0}), child(InvType{4,1,1,0});
  DiagInfo<S> previous, diag;
  previous[parent] = NRG::Eigen<S>(std::vector{0., 1.}, 1.);
  const SubspaceStructure structure(previous, *sym);
  const auto &layout = structure.at(child);
  ASSERT_EQ(layout.combs(), 3);
  ASSERT_EQ(layout.row(1).local, 2); // omega_2 has site spin 1/2
  ASSERT_EQ(layout.row(2).local, 2);
  ASSERT_NE(layout.row(1).copy, layout.row(2).copy);
  diag[child] = NRG::Eigen<S>(std::vector<double>(layout.total()), 1.);
  split_in_blocks(diag, structure);
  Matrix_traits<S> block(2, 2);
  block << 1., S(.25, .75), S(.25, -.75), -2.;
  for (const int k : {1, 2}) {
    MatrixElements<S> old;
    old[{parent,parent}] = block;
    const auto tensor = k == 1 ? sym->recalc_triplet(diag, structure, old) : sym->recalc_quintet(diag, structure, old);
    const auto &result = tensor.at({child,child});
    // In these two rows |3/2,3/2> = |1,1>|1/2,1/2>. Compare physical
    // q=0 matrix elements using the analytic highest-weight CGs for J=1,3/2.
    const double cg_parent = k == 1 ? std::sqrt(1./2) : std::sqrt(1./10);
    const double cg_child = k == 1 ? std::sqrt(3./5) : std::sqrt(1./5);
    for (const size_t row : {1, 2}) {
      EXPECT_TRUE((cg_child * result.block(2*row, 2*row, 2, 2)).isApprox(cg_parent * block, 1e-14));
      for (const auto other : range0(layout.combs()))
        if (row != other) {
          EXPECT_TRUE(result.block(2*row, 2*other, 2, 2).isZero(1e-14));
        }
    }
  }
}
#endif

#ifdef NRG_SYM_ALL
namespace {

DiagInfo<double> one_state_diag(const std::initializer_list<Invar> sectors) {
  DiagInfo<double> diag;
  for (const auto &I : sectors)
    diag[I] = NRG::Eigen<double>(std::vector<double>{0.0}, 1.0);
  return diag;
}

SubspaceStructure empty_ancestor_subspaces(const DiagInfo<double> &diag, const Symmetry<double> &Sym) {
  const DiagInfo<double> empty_previous_shell;
  SubspaceStructure substruct;
  for (const auto &I : diag.subspaces())
    substruct[I] = SubspaceDimensions{I, Sym.ancestors(I), empty_previous_shell, Sym};
  return substruct;
}

void expect_block(const MatrixElements<double> &blocks, const Invar &I1, const Invar &Ip) {
  EXPECT_TRUE(blocks.contains(Twoinvar(I1, Ip))) << "Missing block " << I1 << " -> " << Ip;
}

std::vector<Recalc<double>> triplet_table(const bool qstz, const int ss1, const int branch) {
  const int q1 = 0, tz1 = 0;
  if (qstz) {
    if (branch == 0) return {
#include "qstz/qstz-triplets.dat"
    };
    if (branch == 1) return {
#include "qstz/qstz-tripletp.dat"
    };
    return {
#include "qstz/qstz-tripletm.dat"
    };
  }
  if (branch == 0) return {
#include "qs/qs-3ch-triplets.dat"
  };
  if (branch == 1) return {
#include "qs/qs-3ch-tripletp.dat"
  };
  return {
#include "qs/qs-3ch-tripletm.dat"
  };
}

// Combinations of the Mathematica tables for QS or QSTZ with three channels (both use the runtime tables of SU2Shell,
// whose combinations are ordered differently)
struct MathCombinations {
  std::vector<Invar> In, QN;
  explicit MathCombinations(const bool qstz = false) : In(65), QN(65) {
    if (qstz) {
#include "qstz/qstz-In2.dat"
#include "qstz/qstz-QN.dat"
    } else {
#include "qs/qs-3ch-In2.dat"
#include "qs/qs-3ch-QN.dat"
    }
  }
  [[nodiscard]] Invar ancestor(const Invar &I, const size_t i) const { auto a = I; a.combine(In.at(i)); return a; } // i: 1-based
};

// Runtime combinations (i1, ip) with the same In and QN as the Mathematica combinations (m1, mp), and with the same
// multiplet of the added sites
std::pair<size_t, size_t> runtime_pair(const SU2Shell::Shell &shell, const MathCombinations &m, const size_t m1, const size_t mp) {
  for (size_t i1 = 1; i1 <= shell.size(); ++i1) {
    if (!(shell.in(i1) == m.In[m1]) || !(shell.qn(i1) == m.QN[m1])) continue;
    for (size_t ip = 1; ip <= shell.size(); ++ip)
      if (shell.in(ip) == m.In[mp] && shell.qn(ip) == m.QN[mp] && &shell.multiplet(i1) == &shell.multiplet(ip)) return {i1, ip};
  }
  ADD_FAILURE() << "no runtime combinations for " << m1 << "," << mp;
  return {0, 0};
}

bool spin_triangle(const int a, const int b, const int c) {
  return a >= 0 && b >= 0 && c >= 0 && std::abs(a-b) <= c && c <= a+b && (a+b+c) % 2 == 0;
}

// All arguments are twice the angular momentum; contract the q=+1 component at M=S.
double triplet_cg_sum(const int s, const int sp, const int j, const int jp, const int l) {
  const auto cg = [](int a, int ma, int b, int mb, int c, int mc) {
    if (!spin_triangle(a, b, c) || ma+mb != mc || std::abs(ma) > a || std::abs(mb) > b || std::abs(mc) > c ||
        (a-ma) % 2 || (b-mb) % 2 || (c-mc) % 2) return 0.0;
    return ((a-b+mc)/2 % 2 ? -1.0 : 1.0) * std::sqrt(c+1.0) * gsl_sf_coupling_3j(a, b, c, ma, mb, -mc);
  };
  double sum = 0;
  for (int mu = -l; mu <= l; mu += 2)
    sum += cg(j, s-mu, l, mu, s, s) * cg(jp, s-2-mu, l, mu, sp, s-2) * cg(jp, s-2-mu, 2, 2, j, s-mu);
  return sum / cg(sp, s-2, 2, 2, s, s);
}

void check_triplet_coefficients(const bool qstz) {
  Params P;
  const auto Sym = set_symmetry<double>(P, qstz ? "QSTZ" : "QS", 3);
  const MathCombinations math(qstz);
  const auto ancestor = [&](const Invar &I, const size_t i1) { return math.ancestor(I, i1); };
  const auto local_qn = [&](const size_t i1) { return math.QN.at(i1); };
  for (int ss1 = 1; ss1 <= 21; ++ss1)
    for (const int branch : {0, 1, -1}) {
      const int s = ss1-1, sp = s+2*branch;
      if (!spin_triangle(s, sp, 2)) continue;
      const auto I1 = qstz ? Invar(0, ss1, 0) : Invar(0, ss1);
      const auto Ip = qstz ? Invar(0, ss1+2*branch, 0) : Invar(0, ss1+2*branch);
      size_t checked = 0;
      for (const auto &row : triplet_table(qstz, ss1, branch)) {
        SCOPED_TRACE(::testing::Message() << "ss1=" << ss1 << " branch=" << branch << " row=" << row.i1 << ',' << row.ip);
        ASSERT_GE(row.i1, 1u);
        ASSERT_LE(row.i1, Sym->nr_combs());
        ASSERT_GE(row.ip, 1u);
        ASSERT_LE(row.ip, Sym->nr_combs());
        EXPECT_EQ(row.IN1, ancestor(I1, row.i1));
        EXPECT_EQ(row.INp, ancestor(Ip, row.ip));
        const auto local = local_qn(row.i1);
        EXPECT_EQ(local, local_qn(row.ip));
        const int j = row.IN1.get("SS")-1, jp = row.INp.get("SS")-1, l = local.get("SS")-1;
        if (!spin_triangle(j, l, s) || !spin_triangle(jp, l, sp) || !spin_triangle(j, jp, 2)) continue;
        ++checked;
        [&] { // A fatal row assertion must not hide failures in subsequent rows.
          ASSERT_TRUE(std::isfinite(row.factor));
          EXPECT_NEAR(row.factor, triplet_cg_sum(s, sp, j, jp, l), 1e-12);
        }();
      }
      EXPECT_GT(checked, 0u);
    }
}

// The runtime triplet coefficients of QS with three channels against the same Clebsch-Gordan sum
TEST(recalc, QS_runtime_three_channel_triplet_coefficients) {
  const SU2Shell::Shell shell(3);
  for (int ss1 = 1; ss1 <= 21; ++ss1)
    for (const int branch : {0, 1, -1}) {
      const int s = ss1-1, sp = s+2*branch;
      if (!spin_triangle(s, sp, 2)) continue;
      size_t checked = 0;
      for (const auto &row : shell.recalc_tensor(2, s, sp, false)) {
        SCOPED_TRACE(::testing::Message() << "ss1=" << ss1 << " branch=" << branch << " row=" << row.i1 << ',' << row.ip);
        const int j = s + shell.td(row.i1), jp = sp + shell.td(row.ip), l = shell.multiplet(row.i1).twos;
        if (!spin_triangle(j, l, s) || !spin_triangle(jp, l, sp) || !spin_triangle(j, jp, 2)) continue;
        ++checked;
        EXPECT_NEAR(row.factor, triplet_cg_sum(s, sp, j, jp, l), 1e-12);
      }
      EXPECT_GT(checked, 0u);
    }
}

struct TripletEndpoint {
  const char *name;
  bool qstz;
  int ss1, branch;
  size_t i1, ip;
  double expected;
};
class TripletEndpoints : public ::testing::TestWithParam<TripletEndpoint> {};

template<typename Scalar>
void check_triplet_recalc_impl(const TripletEndpoint &e, const bool qstz, const Scalar amplitude) {
  Params P;
  const auto Sym = set_symmetry<Scalar>(P, qstz ? "QSTZ" : "QS", 3);
  const auto I1 = qstz ? Invar(0, e.ss1, 0) : Invar(0, e.ss1);
  const auto Ip = qstz ? Invar(0, e.ss1+2*e.branch, 0) : Invar(0, e.ss1+2*e.branch);
  const auto IN1 = Sym->ancestor(I1, e.i1-1), INp = Sym->ancestor(Ip, e.ip-1);
  const double factor = triplet_cg_sum(e.ss1-1, e.ss1-1+2*e.branch, IN1.get("SS")-1, INp.get("SS")-1,
                                       Sym->QN_subspace(e.i1-1).get("SS")-1);
  ASSERT_NEAR(factor, e.expected, 1e-12);
  DiagInfo<Scalar> previous, diag;
  for (const auto &I : {IN1, INp}) previous[I] = NRG::Eigen<Scalar>(std::vector<double>{0.0}, 1.0);
  SubspaceStructure substruct;
  for (const auto &I : {I1, Ip}) {
    auto &sub = substruct[I] = SubspaceDimensions{I, Sym->ancestors(I), previous, *Sym};
    ASSERT_GT(sub.total(), 0);
    diag[I] = NRG::Eigen<Scalar>(std::vector<double>(sub.total(), 0.0), 1.0); // Identity eigenvectors.
    split_in_blocks_Eigen(diag.at(I), sub);
  }
  ASSERT_EQ(substruct.at(I1).rmax(e.i1-1), 1u);
  ASSERT_EQ(substruct.at(Ip).rmax(e.ip-1), 1u);
  MatrixElements<Scalar> cold;
  cold[Twoinvar(IN1, INp)] = Matrix_traits<Scalar>::Constant(1, 1, amplitude);
  const auto result = Sym->recalc_triplet(diag, substruct, cold);
  ASSERT_TRUE(result.contains(Twoinvar(I1, Ip)));
  const auto &block = result.at(Twoinvar(I1, Ip));
  ASSERT_EQ(size1(block), substruct.at(I1).total());
  ASSERT_EQ(size2(block), substruct.at(Ip).total());
  ASSERT_TRUE(block.allFinite());
  EXPECT_NEAR(std::abs(block(substruct.at(I1).offset(e.i1-1), substruct.at(Ip).offset(e.ip-1)) - factor*amplitude), 0.0, 1e-12);
}

// The endpoints are given as combinations of the Mathematica tables; they are mapped to the runtime combinations.
SU2Shell::Shell runtime_shell(const bool qstz) {
  auto spec = SU2Shell::spin_spec(3, true);
  if (qstz) spec.abelian = {AbelianShell::number(0) + (-1.0) * AbelianShell::number(2)};
  return SU2Shell::Shell(3, spec);
}

template<typename Scalar>
void check_triplet_recalc(const TripletEndpoint &e, const Scalar amplitude) {
  const auto [i1, ip] = runtime_pair(runtime_shell(e.qstz), MathCombinations(e.qstz), e.i1, e.ip);
  ASSERT_GT(i1, 0u);
  auto mapped = e;
  mapped.i1 = i1;
  mapped.ip = ip;
  check_triplet_recalc_impl(mapped, e.qstz, amplitude);
}

TEST(recalc, QSTZ_triplet_coefficients) { check_triplet_coefficients(true); }
TEST(recalc, QS_three_channel_triplet_coefficients) { check_triplet_coefficients(false); }
TEST_P(TripletEndpoints, real_recalc) { check_triplet_recalc(GetParam(), 2.0); }
TEST_P(TripletEndpoints, complex_recalc) { check_triplet_recalc(GetParam(), std::complex<double>(0.75, -1.25)); }
INSTANTIATE_TEST_SUITE_P(recalc, TripletEndpoints, ::testing::Values(
  TripletEndpoint{"QSTZ_s_16_15_ss2", true, 2, 0, 16, 15, -2*std::sqrt(2.0)/3},
  TripletEndpoint{"QSTZ_s_19_18_ss2", true, 2, 0, 19, 18, -2*std::sqrt(2.0)/3},
  TripletEndpoint{"QSTZ_s_22_21_ss2", true, 2, 0, 22, 21, -2*std::sqrt(2.0)/3},
  TripletEndpoint{"QSTZ_s_51_50_ss2", true, 2, 0, 51, 50, -2*std::sqrt(2.0)/3},
  TripletEndpoint{"QSTZ_s_54_53_ss2", true, 2, 0, 54, 53, -2*std::sqrt(2.0)/3},
  TripletEndpoint{"QSTZ_s_57_56_ss2", true, 2, 0, 57, 56, -2*std::sqrt(2.0)/3},
  TripletEndpoint{"QSTZ_s_42_41_ss2", true, 2, 0, 42, 41, -std::sqrt(5.0/6)},
  TripletEndpoint{"QSTZ_p_42_40_ss1", true, 1, 1, 42, 40, 1.0},
  TripletEndpoint{"QS_s_42_41_ss2", false, 2, 0, 42, 41, -std::sqrt(5.0/6)},
  TripletEndpoint{"QSTZ_s_control", true, 3, 0, 16, 15, -std::sqrt(5.0/3)/2},
  TripletEndpoint{"QSTZ_p_control", true, 3, 1, 42, 40, 1/(2*std::sqrt(5.0))},
  TripletEndpoint{"QSTZ_m_control", true, 3, -1, 40, 42, 1/std::sqrt(6.0)},
  TripletEndpoint{"QS_s_control", false, 2, 0, 16, 15, -2*std::sqrt(2.0)/3}),
  [](const auto &test_case) { return test_case.param.name; });

} // namespace
#endif

TEST(recalc, split_in_blocks_Eigen) { // NOLINT
  Params P;
  auto SymSP = setup_Sym<double>(P);
  auto &Sym = *SymSP;
  auto diag = setup_diag(P, Sym);
#ifdef DISABLED_DUE_TO_ISSUES
  SubspaceStructure substruct{diag, Sym};
  substruct.dump();
#endif
}

TEST(recalc, h5save_blocks_skips_zero_width_ancestors) { // NOLINT
  Params P;
  const auto SymSP = setup_Sym<double>(P);
  auto &Sym = *SymSP;
  const auto previous = setup_diag<double>(P, Sym);
  const SubspaceStructure substruct(previous, Sym);
  DiagInfo<double> diag;

  for (const auto &[I, sub] : substruct) {
    if (sub.total() == 0) continue;
    std::vector<double> values(sub.total());
    std::iota(values.begin(), values.end(), 0.0);
    diag[I] = NRG::Eigen<double>(values, 1.0);
    split_in_blocks_Eigen(diag.at(I), sub, true);
  }

  {
    auto h5 = H5Easy::File("recalc-blocks.h5", H5Easy::File::Overwrite);
    h5save_blocks(h5, "U/", diag, substruct);
    for (const auto &[I, sub] : substruct)
      for (const auto i : range0(sub.combs())) {
        const auto path = "U/" + I.name() + "/" + sub.ancestor(i).name() + "|nr=" + std::to_string(i);
        EXPECT_EQ(h5.exist(path), sub.exists(i));
        if (sub.exists(i)) {
          const auto block = H5Easy::load<EigenMatrix<double>>(h5, path);
          EXPECT_EQ(size1(block), diag.at(I).getnrstored());
          EXPECT_EQ(size2(block), sub.rmax(i));
        }
      }
  }
  std::filesystem::remove("recalc-blocks.h5");
}

#ifdef NRG_SYM_ALL
TEST(recalc, SPSU2LR_operator_ranks) { // NOLINT
  Params P;
  const auto Sym = set_symmetry<double>(P, "SPSU2LR", 2);
  const Invar center(5, 1);
  const auto diag = one_state_diag({center, Invar(4, 1), Invar(6, 1), Invar(3, 1), Invar(7, 1)});
  const auto substruct = empty_ancestor_subspaces(diag, *Sym);
  const MatrixElements<double> old;

  const auto singlet = Sym->recalc_singlet(diag, substruct, old, 1);
  expect_block(singlet, center, center);

  const auto doublet = Sym->recalc_doublet(diag, substruct, old);
  expect_block(doublet, center, Invar(4, 1));
  expect_block(doublet, center, Invar(6, 1));

  const auto triplet = Sym->recalc_triplet(diag, substruct, old);
  expect_block(triplet, center, center);
  expect_block(triplet, center, Invar(3, 1));
  expect_block(triplet, center, Invar(7, 1));
}

TEST(recalc, SPU1LR_doublet_preserves_parity) { // NOLINT
  Params P;
  const auto Sym = set_symmetry<double>(P, "SPU1LR", 2);
  const Invar center(5, 1);
  const auto diag = one_state_diag({center, Invar(4, 1), Invar(6, 1)});
  const auto substruct = empty_ancestor_subspaces(diag, *Sym);

  const auto doublet = Sym->recalc_doublet(diag, substruct, {});
  expect_block(doublet, center, Invar(4, 1));
  expect_block(doublet, center, Invar(6, 1));
}

TEST(recalc, DBLSU2_doublet_ranks) { // NOLINT
  Params P;
  const auto Sym = set_symmetry<double>(P, "DBLSU2", 2);
  const Invar center(5, 5);
  const auto diag = one_state_diag({center, Invar(4, 5), Invar(6, 5), Invar(5, 4), Invar(5, 6)});
  const auto substruct = empty_ancestor_subspaces(diag, *Sym);

  const auto doublet = Sym->recalc_doublet(diag, substruct, {});
  expect_block(doublet, center, Invar(4, 5));
  expect_block(doublet, center, Invar(6, 5));
  expect_block(doublet, center, Invar(5, 4));
  expect_block(doublet, center, Invar(5, 6));
}

TEST(recalc, QSZTZ_triplet_components) { // NOLINT
  Params P;
  const auto Sym = set_symmetry<double>(P, "QSZTZ", 3);
  const Invar center(0, 5, 0);
  const auto diag = one_state_diag({center, Invar(0, 3, 0), Invar(0, 7, 0)});
  const auto substruct = empty_ancestor_subspaces(diag, *Sym);

  const auto triplet = Sym->recalc_triplet(diag, substruct, {});
  expect_block(triplet, center, center);
  expect_block(triplet, center, Invar(0, 3, 0));
  expect_block(triplet, center, Invar(0, 7, 0));
}

TEST(recalc, corrected_spectral_factors) { // NOLINT
  Params P;
  auto Sym = set_symmetry<double>(P, "SPSU2LR", 2);
  EXPECT_DOUBLE_EQ(Sym->dynamicsusceptibility_factor(Invar(3, 1), Invar(5, 1)), 5.0 / 3.0);
  EXPECT_DOUBLE_EQ(Sym->specdens_factor(Invar(3, 1), Invar(4, 1)), 2.0);

  Sym = set_symmetry<double>(P, "DBLSU2", 2);
  EXPECT_DOUBLE_EQ(Sym->specdens_factor(Invar(3, 5), Invar(4, 5)), 10.0);
  EXPECT_DOUBLE_EQ(Sym->specdens_factor(Invar(3, 5), Invar(3, 6)), 9.0);
}
#endif

int main(int argc, char **argv) {
   ::testing::InitGoogleTest(&argc, argv);
   return RUN_ALL_TESTS(); // NOLINT
}
