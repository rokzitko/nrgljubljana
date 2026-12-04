#include "model.hpp"
#include "params.hpp"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>
#include <gtest/gtest.h>

namespace {

namespace AS = NRG::AbelianShell;
namespace WL = NRG::Initializer::Wolfram;
using NRG::range0;

class SnegPrimitives : public testing::Test {
 protected:
  NRG::Workdir workdir{std::filesystem::temp_directory_path().string(), true};

  NRG::Initializer::Model evaluate(const std::string &source) {
    const auto path = std::filesystem::path(workdir.get()) / "model.m";
    {
      std::ofstream out(path);
      out.exceptions(std::ios::failbit | std::ios::badbit);
      out << source;
      out.close();
    }
    NRG::Params params;
    params.symtype = "QSZ";
    params.Ninit = 0;
    params.ops = "";
    const NRG::Initializer::SeedChain chain{0, {{2.0, {0.0}, {0.0}}}, {}};
    return NRG::Initializer::evaluate_model({{"model", path.string()}}, {}, params,
                                            [&chain](std::size_t) -> const NRG::Initializer::SeedChain & { return chain; }, true);
  }

  WL::Operator fermionic(const std::string &expression) {
    return std::get<WL::Operator>(evaluate("H = " + expression + ";").hamiltonian);
  }

  WL::TensorOperator spin(const std::string &declarations, const std::string &expression) {
    return std::get<WL::TensorOperator>(
        evaluate("declareModelOrbitals[1, 0];\n" + declarations + "\nH = " + expression + ";").hamiltonian);
  }
};

constexpr auto left_up = AS::State{1} << AS::mode(0, AS::Spin::up);
constexpr auto left_down = AS::State{1} << AS::mode(0, AS::Spin::down);
constexpr auto right_up = AS::State{1} << AS::mode(1, AS::Spin::up);
constexpr auto right_down = AS::State{1} << AS::mode(1, AS::Spin::down);

TEST_F(SnegPrimitives, ChargeAndSpinInteractions) {
  const auto charge = fermionic("chargecharge[f[0], d[]]");
  EXPECT_EQ(AS::matrix_element(left_up, charge, left_up), 0.0);
  EXPECT_EQ(AS::matrix_element(left_up | right_up, charge, left_up | right_up), 1.0);
  EXPECT_EQ(AS::matrix_element(15, charge, 15), 4.0);

  const auto longitudinal = fermionic("spinspinz[f[0], d[]]");
  const auto transverse = fermionic("spinspinxy[f[0], d[]]");
  const auto full = fermionic("spinspin[f[0], d[]]");
  EXPECT_EQ(AS::matrix_element(left_up | right_up, longitudinal, left_up | right_up), 0.25);
  EXPECT_EQ(AS::matrix_element(left_up | right_down, longitudinal, left_up | right_down), -0.25);
  EXPECT_EQ(AS::matrix_element(left_up | right_down, transverse, left_down | right_up), 0.5);
  EXPECT_EQ(AS::matrix_element(left_down | right_up, transverse, left_up | right_down), 0.5);
  for (const auto bra : range0(AS::State{16}))
    for (const auto ket : range0(AS::State{16}))
      EXPECT_EQ(AS::matrix_element(bra, full, ket),
                AS::matrix_element(bra, longitudinal, ket) + AS::matrix_element(bra, transverse, ket));
}

TEST_F(SnegPrimitives, CurrentAndPairTransferSigns) {
  const auto current = fermionic("current[f[0], d[]]");
  const auto up = fermionic("current[f[0], d[], UP]");
  const auto down = fermionic("current[f[0], d[], DO]");
  EXPECT_EQ(AS::matrix_element(left_up, up, right_up), WL::Complex(0.0, -1.0));
  EXPECT_EQ(AS::matrix_element(right_up, up, left_up), WL::Complex(0.0, 1.0));
  EXPECT_EQ(AS::matrix_element(left_down, up, right_down), 0.0);
  EXPECT_EQ(AS::matrix_element(left_down, down, right_down), WL::Complex(0.0, -1.0));
  EXPECT_EQ(AS::matrix_element(right_down, down, left_down), WL::Complex(0.0, 1.0));
  EXPECT_EQ(AS::matrix_element(left_up, down, right_up), 0.0);
  for (const auto bra : range0(AS::State{16}))
    for (const auto ket : range0(AS::State{16}))
      EXPECT_EQ(AS::matrix_element(bra, current, ket), AS::matrix_element(bra, up, ket) + AS::matrix_element(bra, down, ket));

  const auto matrix_current = fermionic("VMV[{f[CR,0,UP], d[CR,UP]}, {{0, -I}, {I, 0}}, {f[AN,0,UP], d[AN,UP]}]");
  EXPECT_EQ(AS::matrix_element(left_up, matrix_current, right_up), WL::Complex(0.0, -1.0));
  const auto pair = fermionic("twohop[f[0], d[]]");
  EXPECT_EQ(AS::matrix_element(left_up | left_down, pair, right_up | right_down), -1.0);
  EXPECT_EQ(AS::matrix_element(right_up | right_down, pair, left_up | left_down), -1.0);
  EXPECT_EQ(AS::matrix_element(15, pair, 15), 0.0);
}

TEST_F(SnegPrimitives, SpinFlipPhaseAndCurrent) {
  const auto op = fermionic("spinfliphopphi[f[0], d[], Pi/3]");
  const auto slope = fermionic("D[spinfliphopphi[f[0], d[], phi/2], phi] /. phi -> 2 Pi/3");
  const auto phase = std::polar(1.0, std::acos(-1.0) / 3.0);
  const WL::Complex imaginary_half(0.0, 0.5);
  for (const auto &[left, right] : {std::pair{left_up, right_down}, std::pair{left_down, right_up}}) {
    EXPECT_NEAR(std::abs(AS::matrix_element(left, op, right) - phase), 0.0, 1e-14);
    EXPECT_NEAR(std::abs(AS::matrix_element(right, op, left) - std::conj(phase)), 0.0, 1e-14);
    EXPECT_NEAR(std::abs(AS::matrix_element(left, slope, right) - imaginary_half * phase), 0.0, 1e-14);
    EXPECT_NEAR(std::abs(AS::matrix_element(right, slope, left) - std::conj(imaginary_half * phase)), 0.0, 1e-14);
  }
  EXPECT_EQ(AS::matrix_element(left_up, op, right_up), 0.0);
}

TEST_F(SnegPrimitives, MatrixHoppingAndAdjoint) {
  const auto op = fermionic("matrixhop[{{1+2 I, 3-4 I}, {-2+I, 0}}, f[0], d[]]");
  const std::array left{left_up, left_down};
  const std::array right{right_up, right_down};
  const std::array<WL::Complex, 4> expected{WL::Complex(1, 2), WL::Complex(3, -4), WL::Complex(-2, 1), WL::Complex{}};
  for (const auto i : range0(2))
    for (const auto j : range0(2)) {
      EXPECT_EQ(AS::matrix_element(left[i], op, right[j]), expected[2 * i + j]);
      EXPECT_EQ(AS::matrix_element(right[j], op, left[i]), std::conj(expected[2 * i + j]));
    }

  const auto sparse = fermionic(
      "matrixhop[SparseArray[{{1,1}->1+2 I, {1,2}->phase, {2,1}->-2+I}, {2,2}], f[0], d[]] /. phase -> 3-4 I");
  for (const auto bra : range0(AS::State{16}))
    for (const auto ket : range0(AS::State{16}))
      EXPECT_EQ(AS::matrix_element(bra, sparse, ket), AS::matrix_element(bra, op, ket));
  EXPECT_THROW(fermionic("matrixhop[{{1}, {0}}, f[0], d[]]"), std::runtime_error);
  EXPECT_THROW(fermionic("matrixhop[SparseArray[{3,1}->1, {2,2}], f[0], d[]]"), std::runtime_error);
}

TEST_F(SnegPrimitives, PairingConstructorsPreserveSpinSigns) {
  const auto pair = right_up | right_down;
  const auto amplitude = fermionic("bcs[2+3 I, d]");
  const auto phase = fermionic("bcs[d[], Pi/3]");
  const auto slope = fermionic("D[bcs[d[], phi], phi] /. phi -> 0");
  const auto unit = fermionic("bcs[d[]]");
  EXPECT_EQ(AS::matrix_element(pair, amplitude, 0), WL::Complex(2, 3));
  EXPECT_EQ(AS::matrix_element(0, amplitude, pair), WL::Complex(2, -3));
  EXPECT_NEAR(std::abs(AS::matrix_element(pair, phase, 0) - std::polar(1.0, std::acos(-1.0) / 3.0)), 0.0, 1e-14);
  EXPECT_EQ(AS::matrix_element(pair, slope, 0), WL::Complex(0, 1));
  EXPECT_EQ(AS::matrix_element(pair, unit, 0), 1.0);

  const auto up_down = left_up | right_down;
  const auto down_up = left_down | right_up;
  const auto real = fermionic("anhop[f[0], d[]]");
  const auto complex = fermionic("genanhop[2+3 I, f[0], d[]]");
  const auto down = fermionic("genanhop[2+3 I, f[0], d[], DO]");
  EXPECT_EQ(AS::matrix_element(up_down, real, 0), 1.0);
  EXPECT_EQ(AS::matrix_element(down_up, real, 0), -1.0);
  EXPECT_EQ(AS::matrix_element(up_down, complex, 0), WL::Complex(2, 3));
  EXPECT_EQ(AS::matrix_element(down_up, complex, 0), WL::Complex(-2, -3));
  EXPECT_EQ(AS::matrix_element(0, complex, down_up), WL::Complex(-2, 3));
  EXPECT_EQ(AS::matrix_element(down_up, down, 0), WL::Complex(2, 3));
  EXPECT_EQ(AS::matrix_element(up_down, down, 0), 0.0);
}

TEST_F(SnegPrimitives, DerivedOrbitalsAndListableConstructors) {
  const std::string rotated = R"(
    rot = Function[{action, spin},
      If[action == CR, (d[CR,spin] + I f[CR,0,spin])/Sqrt[2], MyError["Use the adjoint"]]];
  )";
  const auto number = std::get<WL::Operator>(evaluate(rotated + "H = number[rot, UP];").hamiltonian);
  const auto total_number = std::get<WL::Operator>(evaluate(rotated + "H = number[rot];").hamiltonian);
  const auto hop = std::get<WL::Operator>(evaluate(rotated + "H = hop[rot, d, UP];").hamiltonian);
  EXPECT_NEAR(std::abs(AS::matrix_element(left_up, number, right_up) - WL::Complex(0, 0.5)), 0.0, 1e-14);
  EXPECT_NEAR(std::abs(AS::matrix_element(right_up, number, left_up) - WL::Complex(0, -0.5)), 0.0, 1e-14);
  EXPECT_NEAR(std::abs(AS::matrix_element(left_down, total_number, right_down) - WL::Complex(0, 0.5)), 0.0, 1e-14);
  EXPECT_NEAR(std::abs(AS::matrix_element(left_up, hop, right_up) - WL::Complex(0, 1 / std::sqrt(2.0))), 0.0, 1e-14);
  EXPECT_NEAR(AS::matrix_element(right_up, hop, right_up).real(), std::sqrt(2.0), 1e-14);
  EXPECT_EQ(AS::matrix_element(left_down, hop, right_down), 0.0);

  const auto list = fermionic("Total[number[{d[], f[0]}]] + Total[hop[{d[], f[0]}, f[0], UP]]");
  EXPECT_EQ(AS::matrix_element(left_up, list, left_up), 3.0);
  EXPECT_EQ(AS::matrix_element(left_up, list, right_up), 1.0);
  EXPECT_THROW(fermionic("Total[hop[{d[], f[0]}, {f[0]}]]"), std::runtime_error);
}

TEST_F(SnegPrimitives, MatrixHoppingWithAnOscillatorDressedOrbital) {
  const auto model = evaluate(R"(
    MAKEPHONON = 1;
    dressed = nc[phononx[1], f[#1,0,#2]]&;
    H = matrixhop[{{1,0},{0,0}}, dressed, d[]];
  )");
  const auto &op = std::get<WL::TensorOperator>(model.hamiltonian);
  WL::Complex element{};
  for (const auto &term : op)
    if (term.local[0].size() != 0)
      element += AS::matrix_element(left_up, term.fermions, right_up) * term.local[0](1, 0);
  EXPECT_EQ(element, 1.0);
}

TEST_F(SnegPrimitives, TotalSpinAndStaggeredIsospin) {
  const auto spin = fermionic("spinss[f[0]]");
  EXPECT_EQ(AS::matrix_element(left_up, spin, left_up), 0.75);
  EXPECT_EQ(AS::matrix_element(left_up | left_down, spin, left_up | left_down), 0.0);
  const auto total_spin = fermionic("manyspin[{f[0], d}][[4]]");
  EXPECT_EQ(AS::matrix_element(left_up | right_up, total_spin, left_up | right_up), 2.0);
  EXPECT_EQ(AS::matrix_element(left_up | right_down, total_spin, left_down | right_up), 1.0);

  const auto staggered = fermionic("manyisospin[{f[0], d}, {0, -1}][[4]]");
  const auto unstaggered = fermionic("manyisospin[{f[0], d[]}][[4]]");
  EXPECT_EQ(AS::matrix_element(left_up | left_down, staggered, right_up | right_down), -1.0);
  EXPECT_EQ(AS::matrix_element(left_up | left_down, unstaggered, right_up | right_down), 1.0);
  EXPECT_EQ(AS::matrix_element(0, fermionic("manyisospin[{f[0], d[]}][[3]]"), 0), -1.0);
  EXPECT_THROW(fermionic("manyisospin[{f[0], d[]}, {0}][[4]]"), std::runtime_error);
}

TEST_F(SnegPrimitives, BuildsSpinorsUsingOrbitalHeadPatternsAndPauliMatrices) {
  const auto model = evaluate(R"(
    signedComponent[op_[j___], i_] := With[{cr = {op[CR,j,UP], op[CR,j,DO]}},
      (PauliY . cr)[[i]]/2];
    H = signedComponent[f[0], 2] \[CenterDot] d[AN,DO];
    MyAssert[PauliPlus[[1,2]] == 2 && PauliMinus[[2,1]] == 2];
    MyAssert[spinmatrixP[1/2][[1,2]] == 1 && spinmatrixM[1/2][[2,1]] == 1];
    MyAssert[spinmatrixY[1/2][[1,2]] == -I/2];
  )");
  EXPECT_EQ(AS::matrix_element(left_up, std::get<WL::Operator>(model.hamiltonian), right_down), WL::Complex(0.0, 0.5));

  const auto spin_one = fermionic(
      "spinxyzgen[(If[# == 1, f[CR,0,UP], If[# == 0, f[CR,0,DO], d[CR,UP]]])&, 1][[2]]");
  EXPECT_NEAR(std::abs(AS::matrix_element(left_up, spin_one, left_down) - WL::Complex(0, -std::sqrt(0.5))), 0.0, 1e-14);
  const auto components = fermionic("spinspinpm[f[0], d] - spinspinmp[f[0], d]");
  EXPECT_EQ(AS::matrix_element(left_up | right_down, components, left_down | right_up), 1.0);
  EXPECT_EQ(AS::matrix_element(left_down | right_up, components, left_up | right_down), -1.0);
  const auto derived = std::get<WL::Operator>(evaluate(R"(
    dot = d[#1, #2]&;
    H = Simplify[spinspin[dot, f[0]] - spinspinsymmetric[{f[0], d}]];
  )").hamiltonian);
  EXPECT_EQ(AS::matrix_element(left_up | right_down, derived, left_down | right_up), 0.0);
}

TEST_F(SnegPrimitives, UsesIsospinIndicesAndCoherentProjectors) {
  const auto model = evaluate(R"(
    nnop[d[]] = -1;
    nnop[f[0]] = 0;
    MyAssert[Simplify[projector[d, PROJ02] - isozsq[d]] === 0];
    MyAssert[Simplify[Total[hubbard[{d, f[0]}]] - (projector2[d]+projector2[f[0]])] === 0];
    MyAssert[Simplify[nambu[d,-1][[2]] + d[AN,DO]] === 0];
    MyAssert[Simplify[projectorE[d] + projectorO[d] - projector02[d]] === 0];
    H = isoiso[f[0], d];
  )");
  const auto &exchange = std::get<WL::Operator>(model.hamiltonian);
  EXPECT_EQ(AS::matrix_element(left_up | left_down, exchange, right_up | right_down), -0.5);
  const auto coherent = fermionic("projectorEphi[d, Pi/2]");
  EXPECT_NEAR(std::abs(AS::matrix_element(right_up | right_down, coherent, 0) - WL::Complex(0, -0.5)), 0.0, 1e-14);
  EXPECT_NEAR(std::abs(AS::matrix_element(0, coherent, right_up | right_down) - WL::Complex(0, 0.5)), 0.0, 1e-14);
}

TEST_F(SnegPrimitives, SpinFlipHoleAndPeriodicHoppingConventions) {
  const auto cross = fermionic("hop[f[0], d, UP, DO]");
  EXPECT_EQ(AS::matrix_element(left_up, cross, right_down), 1.0);
  EXPECT_EQ(AS::matrix_element(left_down, cross, right_up), 0.0);
  EXPECT_EQ(AS::matrix_element(left_down, fermionic("spinfliphop[f[0], d]"), right_up), 1.0);
  EXPECT_EQ(AS::matrix_element(left_down | right_up, fermionic("holehop[f[0], d, UP]"), 0), -1.0);

  const auto current = fermionic("currentphi[f[0], d, UP, Pi/2]");
  EXPECT_NEAR(std::abs(AS::matrix_element(left_up, current, right_up) - 1.0), 0.0, 1e-14);
  const auto identity = fermionic("(currentphi[f[0],d,UP,phi] + D[hopphi[f[0],d,UP,phi],phi]) /. phi -> Pi/3");
  EXPECT_NEAR(std::abs(AS::matrix_element(left_up, identity, right_up)), 0.0, 1e-14);

  const auto periodic = std::get<WL::Operator>(evaluate(R"(
    site[n_Integer] := {f[0], d[]}[[n+1]];
    H = clusterhop[1, site, site, 1, {2}, "Twist" -> Pi/2];
  )").hamiltonian);
  EXPECT_NEAR(std::abs(AS::matrix_element(left_up, periodic, right_up) - WL::Complex(1, -1)), 0.0, 1e-14);
  const auto matrix = fermionic("matrixhop[MatrixExp[I theta PauliZ], f[0], d] /. theta -> Pi/2");
  EXPECT_NEAR(std::abs(AS::matrix_element(left_up, matrix, right_up) - WL::Complex(0, 1)), 0.0, 1e-14);
  EXPECT_NEAR(std::abs(AS::matrix_element(left_down, matrix, right_down) - WL::Complex(0, -1)), 0.0, 1e-14);
}

TEST_F(SnegPrimitives, PhononBasisAndTruncatedDisplacementExpansion) {
  const auto model = evaluate(R"(
    MAKEPHONON = 2;
    states = phononbasis[{2,1}];
    MyAssert[Length[states] === 6];
    second = states[[2]];
    displ = phononx[1,{2,1}];
    count = 0;
    power[op_, n_Integer] := power[op,n] = (count += 1; op^n);
    power[displ, 2];
    MyAssert[power[displ, 2] === displ^2 && count === 1];
    H = nc[second, conj[second]] + (Normal[Series[Exp[x/2], {x,0,2}]] /. x -> displ);
  )");
  const auto &tensor = std::get<WL::TensorOperator>(model.hamiltonian);
  const auto element = [&](const int i, const int j, const int k) {
    WL::Complex result{};
    for (const auto &term : tensor) {
      const auto first = term.local[0].size() == 0 ? WL::Complex(i == j) : term.local[0](i,j);
      const auto second = term.local[1].size() == 0 ? WL::Complex(1) : term.local[1](k,k);
      result += first * second * AS::matrix_element(0, term.fermions, 0);
    }
    return result;
  };
  EXPECT_EQ(element(0, 0, 0), 1.125);
  EXPECT_EQ(element(0, 0, 1), 2.125);
  EXPECT_EQ(element(1, 0, 0), 0.5);
  EXPECT_NEAR(std::abs(element(2, 0, 0) - std::sqrt(2.0)/8.0), 0.0, 1e-14);
}

TEST_F(SnegPrimitives, NormalOrderingSubtractsTheEmptyVacuumExpectation) {
  const auto model = evaluate(R"(
    Q = nc[f[AN,0,UP], f[CR,0,UP]];
    MyAssert[vev[(2+3 I) Q] == 2+3 I];
    MyAssert[normalorder[7/3] === 0];
    MyAssert[vev[normalorder[Q]] == 0];
    H = Total[normalorder[{Q, number[d, DO]}]];
  )");
  const auto &op = std::get<WL::Operator>(model.hamiltonian);
  EXPECT_EQ(AS::matrix_element(0, op, 0), 0.0);
  EXPECT_EQ(AS::matrix_element(left_up, op, left_up), -1.0);
  EXPECT_EQ(AS::matrix_element(right_down, op, right_down), 1.0);
  EXPECT_EQ(AS::matrix_element(left_up | right_down, op, left_up | right_down), 0.0);
}

TEST_F(SnegPrimitives, SimplifyAppliesAnticommutationAndNilpotency) {
  const auto model = evaluate(R"(
    a0 = f[AN,0,UP];
    cr0 = f[CR,0,UP];
    crd = d[CR,UP];
    n0 = nc[cr0,a0];
    MyAssert[Simplify[nc[a0,cr0] + n0] == 1];
    MyAssert[Simplify[nc[a0,crd] + nc[crd,a0]] === 0];
    MyAssert[Simplify[nc[cr0,crd,cr0]] === 0];
    MyAssert[Simplify[nc[a0,cr0,cr0]] === 0];
    MyAssert[Simplify[nc[n0,n0] - n0] === 0];
    H = Simplify[nc[crd,cr0]];
  )");
  const auto &op = std::get<WL::Operator>(model.hamiltonian);
  ASSERT_EQ(op.size(), 1);
  ASSERT_EQ(op.front().ops.size(), 2);
  EXPECT_EQ(op.front().ops.front().mode, AS::mode(0, AS::Spin::up));
  EXPECT_EQ(op.front().coef, -1.0);
  EXPECT_EQ(AS::matrix_element(left_up | right_up, op, 0), -1.0);
}

TEST_F(SnegPrimitives, SimplifyPreservesSignedFockMatrixElements) {
  const std::string word = "nc[f[AN,0,UP], d[AN,UP], f[CR,0,UP], d[CR,UP]]";
  const auto original = fermionic(word);
  const auto simplified = fermionic("Simplify[" + word + "]");
  ASSERT_EQ(simplified.size(), 4);
  EXPECT_EQ(AS::matrix_element(0, simplified, 0), -1.0);
  for (const auto bra : range0(AS::State{16}))
    for (const auto ket : range0(AS::State{16}))
      EXPECT_EQ(AS::matrix_element(bra, simplified, ket), AS::matrix_element(bra, original, ket));

  const auto small = fermionic("Simplify[(Sin[phi]^2 + Cos[phi]^2) 1.*^-14 I number[d[], UP]]");
  ASSERT_EQ(small.size(), 1);
  EXPECT_EQ(AS::matrix_element(right_up, small, right_up), WL::Complex(0.0, 1e-14));
}

TEST_F(SnegPrimitives, SimplifyReducesFermionFactorsOfTensorOperators) {
  const auto model = evaluate(R"(
    MAKEPHONON = 1;
    H = Simplify[nc[phononplus[1], nc[d[AN,UP],d[CR,UP]] + number[d[],UP]]];
  )");
  const auto &op = std::get<WL::TensorOperator>(model.hamiltonian);
  ASSERT_EQ(op.size(), 1);
  ASSERT_EQ(op.front().fermions.size(), 1);
  EXPECT_TRUE(op.front().fermions.front().ops.empty());
  EXPECT_EQ(op.front().fermions.front().coef, 1.0);
  EXPECT_EQ(op.front().local[0](1, 0), 1.0);
  EXPECT_EQ(op.front().spaces[0], WL::LocalSpace::oscillator);
}

TEST_F(SnegPrimitives, StateActionAndOrbitalReplacement) {
  const auto model = evaluate(R"(
    def1ch[1];
    two = ap[nc[d[CR,UP], f[CR,0,UP]], vacuum[]];
    reverse = ap[nc[f[CR,0,UP], d[CR,UP]], vacuum[]];
    MyAssert[nc[conj[two], reverse] == -1];
    MyAssert[nc[conj[two], ap[number[f[0]], two]] == 1];
    H = nc[f[CR,0,UP], d[AN,DO]] /. f[t_,ch_,s_] :> f[t,ch,1-s];
  )");
  const auto &op = std::get<WL::Operator>(model.hamiltonian);
  EXPECT_EQ(AS::matrix_element(left_down, op, right_down), 1.0);
  EXPECT_EQ(AS::matrix_element(left_up, op, right_down), 0.0);
}

TEST_F(SnegPrimitives, ChargeLadderStopsAtItsEdges) {
  const auto op = std::get<WL::TensorOperator>(evaluate("H = chargeplus[1] + chargeminus[1] + chargenumber[1];").hamiltonian);
  ::Eigen::Matrix3cd matrix = ::Eigen::Matrix3cd::Zero();
  for (const auto &term : op) {
    const auto coefficient = AS::matrix_element(0, term.fermions, 0);
    if (term.local[0].size() == 0) matrix.diagonal().array() += coefficient;
    else matrix += term.local[0] * coefficient;
  }
  ::Eigen::Matrix3cd expected;
  expected << -1, 1, 0, 1, 0, 1, 0, 1, 1;
  EXPECT_TRUE(matrix.isApprox(expected));
}

TEST_F(SnegPrimitives, FastPowerUsesOrderedProducts) {
  const auto identity = fermionic("fastpow[number[d[]], 0]");
  const auto number = fermionic("fastpow[number[d[]], 1]");
  const auto square = fermionic("fastpow[number[d[]], 2]");
  EXPECT_EQ(AS::matrix_element(0, identity, 0), 1.0);
  EXPECT_EQ(AS::matrix_element(right_up | right_down, number, right_up | right_down), 2.0);
  EXPECT_EQ(AS::matrix_element(right_up | right_down, square, right_up | right_down), 4.0);
  EXPECT_THROW(fermionic("fastpow[number[d[]], -1]"), std::runtime_error);
}

TEST_F(SnegPrimitives, SpinVmvKeepsMatrixOrdering) {
  const auto op = spin(R"(
    MAKESPINKET = 1;
    kets = spinket[1];
    bras = Table[conj[state], {state, kets}];
    MyAssert[bras === spinbra[1, {1,0}]];
  )", "VMV[kets, {{2, 1-I, 3}, {4, 0, 0}, {0, I, -5}}, bras]");
  ASSERT_EQ(op.size(), 1);
  const WL::Complex imaginary(0.0, 1.0);
  ::Eigen::Matrix3cd expected;
  expected << 2.0, 1.0 - imaginary, 3.0, 4.0, 0.0, 0.0, 0.0, imaginary, -5.0;
  EXPECT_TRUE(op[0].local[0].isApprox(expected, 1e-14));
  EXPECT_EQ(op[0].local[1].size(), 0);
}

TEST_F(SnegPrimitives, GellMannMatricesOnSecondFactor) {
  std::vector<::Eigen::MatrixXcd> matrices;
  for (const auto i : NRG::range1(8)) {
    const auto op = spin("MAKESPINKET = 1/2; MAKEORBKET = 1;",
                         "VMV[spinket[1, {0,1}], su3g[" + std::to_string(i) + "], spinbra[1, {0,1}]]");
    ASSERT_EQ(op.size(), 1);
    EXPECT_EQ(op[0].local[0].size(), 0);
    EXPECT_EQ(op[0].local[1].rows(), 3);
    EXPECT_NEAR(std::abs(op[0].local[1].trace()), 0.0, 1e-14);
    EXPECT_TRUE(op[0].local[1].isApprox(op[0].local[1].adjoint(), 1e-14));
    matrices.push_back(op[0].local[1]);
  }
  for (const auto i : range0(matrices.size()))
    for (const auto j : range0(matrices.size()))
      EXPECT_NEAR(std::abs((matrices[i] * matrices[j]).trace() - (i == j ? 2.0 : 0.0)), 0.0, 1e-14);
  EXPECT_EQ(matrices[1](0, 1), WL::Complex(0.0, -1.0));
  EXPECT_NEAR(matrices[7](2, 2).real(), -2.0 / std::sqrt(3.0), 1e-14);
}

TEST_F(SnegPrimitives, TwoSpinExchange) {
  const auto op = spin("MAKESPINKET = {1/2, 1/2};", "spinketbraspinspin[{1/2, 1/2}]");
  ::Eigen::Matrix4cd matrix = ::Eigen::Matrix4cd::Zero();
  for (const auto &term : op)
    for (const auto i : range0(4))
      for (const auto j : range0(4))
        matrix(i, j) += AS::matrix_element(0, term.fermions, 0) * term.local[0](i / 2, j / 2) * term.local[1](i % 2, j % 2);
  ::Eigen::Matrix4cd expected;
  expected << 0.25, 0, 0, 0, 0, -0.25, 0.5, 0, 0, 0.5, -0.25, 0, 0, 0, 0, 0.25;
  EXPECT_TRUE(matrix.isApprox(expected, 1e-14));
}

TEST_F(SnegPrimitives, RejectsInvalidSpinContractions) {
  const std::string declared = "MAKESPINKET = 1/2;";
  EXPECT_THROW(spin(declared, "VMV[spinket[1/2], {{1, 0}, {0}}, spinbra[1/2]]"), std::runtime_error);
  EXPECT_THROW(spin(declared, "VMV[spinket[1/2], {{1, 0}, {0, 1}}, spinbra[1/2, {0,1}]]"), std::runtime_error);
  EXPECT_THROW(spin(declared, "VMV[spinket[1/2], {{1, 0}, {0, 1}}, spinket[1/2]]"), std::runtime_error);
  EXPECT_THROW(spin(declared, "VMV[spinket[1/2], {{1, 0, 0}, {0, 1, 0}}, spinbra[1]]"), std::runtime_error);
  EXPECT_THROW(spin(declared, "VMV[spinket[1/2, {1,1}], {{1, 0}, {0, 1}}, spinbra[1/2]]"), std::runtime_error);
  EXPECT_THROW(spin(declared, "VMV[spinket[0.5], {{1, 0}, {0, 1}}, spinbra[1/2]]"), std::runtime_error);
  EXPECT_THROW(spin(declared, "VMV[spinket[1], su3g[3], spinbra[1]]"), std::runtime_error);
  EXPECT_THROW(spin(declared, "VMV[spinket[1, {0,1}], su3g[3], spinbra[1, {0,1}]]"), std::runtime_error);
  EXPECT_THROW(spin(declared, "VMV[spinket[1], su3g[9], spinbra[1]]"), std::runtime_error);
}

} // namespace
