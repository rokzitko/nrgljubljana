#include "evaluator.hpp"

#include <gtest/gtest.h>
#include <algorithm>
#include <stdexcept>

namespace {

namespace WL = NRG::Initializer::Wolfram;

TEST(NrginitWolfram, ParsesHeldDefinition) {
  const auto expression = WL::parse("test.m", "(* comment (* inside *) *)\npow[op_, i_Integer] /; i>1 := nc[pow[op, i-1], op];");
  ASSERT_TRUE(expression.is_call("CompoundExpression", 2));
  const auto &definition = expression.parts[1];
  ASSERT_TRUE(definition.is_call("SetDelayed", 2));
  const auto &condition = definition.parts[1];
  ASSERT_TRUE(condition.is_call("Condition", 2));
  ASSERT_TRUE(condition.parts[2].is_call("Greater", 2));
  const auto &signature = condition.parts[1];
  ASSERT_TRUE(signature.is_call("pow", 2));
  ASSERT_TRUE(signature.parts[1].is_call("Pattern", 2));
  ASSERT_TRUE(signature.parts[1].parts[2].is_call("Blank", 0));
  ASSERT_TRUE(signature.parts[2].is_call("Pattern", 2));
  ASSERT_TRUE(signature.parts[2].parts[2].is_call("Blank", 1));
  EXPECT_EQ(signature.parts[2].parts[2].parts[1].text, "Integer");
  EXPECT_TRUE(definition.parts[2].is_call("nc", 2));
  EXPECT_EQ(expression.parts[2].text, "Null");
}

TEST(NrginitWolfram, ArithmeticGroupingAndExactValues) {
  WL::Evaluator evaluator;
  const auto exact = [&](const std::string &text) { return std::get<WL::Exact>(evaluator.evaluate(WL::parse("test.m", text))); };
  EXPECT_EQ(exact("-2^2 + 2^-3^2"), WL::Exact(-2047) / 512);
  EXPECT_EQ(exact("4/2 3*4 + 1"), 25);
  EXPECT_EQ(exact("2 - -3"), 5);
  EXPECT_EQ(exact("1/3 + 2/3"), 1);
  EXPECT_EQ(exact("0012"), 12);
  EXPECT_DOUBLE_EQ(std::get<double>(evaluator.evaluate(WL::parse("test.m", ".34*^-2"))), 0.0034);
}

TEST(NrginitWolfram, ComplexArithmetic) {
  WL::Evaluator evaluator;
  const auto calculate = [&](const std::string &text) { return evaluator.evaluate(WL::parse("test.m", text)); };
  EXPECT_EQ(WL::complex(calculate("Conjugate[Complex[2, 3]] + I"), {}), WL::Complex(2.0, -2.0));
  EXPECT_DOUBLE_EQ(WL::real(calculate("I^0"), {}), 1.0);
  EXPECT_DOUBLE_EQ(WL::real(calculate("I^2"), {}), -1.0);
  EXPECT_DOUBLE_EQ(WL::real(calculate("I^-2"), {}), -1.0);
  EXPECT_EQ(WL::complex(calculate("(1+I)^2"), {}), WL::Complex(0.0, 2.0));
  EXPECT_EQ(WL::complex(calculate("(1+I)^-1"), {}), WL::Complex(0.5, -0.5));
  EXPECT_DOUBLE_EQ(WL::real(calculate("Conjugate[1+2 I] (1+2 I)"), {}), 5.0);
  const auto phase = WL::complex(calculate("Exp[I Pi/2]"), {});
  EXPECT_NEAR(phase.real(), 0.0, 1e-14);
  EXPECT_DOUBLE_EQ(phase.imag(), 1.0);
  EXPECT_TRUE(std::get<bool>(calculate("Complex[1, 2] == 1 + 2 I")));
  EXPECT_THROW(static_cast<void>(WL::real(calculate("1 + I"), {})), std::runtime_error);
}

TEST(NrginitWolfram, SineAndCosine) {
  WL::Evaluator evaluator;
  const auto calculate = [&](const std::string &text) { return evaluator.evaluate(WL::parse("test.m", text)); };
  EXPECT_NEAR(WL::real(calculate("Sin[phi] /. {phi -> Pi/6}"), {}), 0.5, 1e-14);
  EXPECT_NEAR(WL::real(calculate("Cos[Pi/3]"), {}), 0.5, 1e-14);
  EXPECT_NEAR(WL::complex(calculate("Sin[I]"), {}).imag(), std::sinh(1.0), 1e-14);
  EXPECT_THROW(calculate("Cos[1, 2]"), std::runtime_error);
}

TEST(NrginitWolfram, SimplifyCollectsScalarTermsAndMatchesTrigSquares) {
  WL::Evaluator evaluator;
  const auto calculate = [&](const std::string &text) { return evaluator.evaluate(WL::parse("test.m", text)); };
  EXPECT_EQ(std::get<WL::Exact>(calculate("Simplify[x + x - 2 x]")), 0);
  EXPECT_TRUE(std::get<bool>(calculate("Simplify[x y + y x - (2/3) y x] === (4/3) x y")));
  EXPECT_EQ(std::get<WL::Exact>(calculate("Simplify[Sin[phi]^2 + Cos[phi]^2]")), 1);
  EXPECT_TRUE(std::get<bool>(calculate("Simplify[3 Cos[phi]^2 + 3 Sin[phi]^2 + beta - 3] === beta")));
  EXPECT_EQ(std::get<WL::Exact>(calculate("Simplify[{x - x, (x - x + 2)^3}][[2]]")), 8);
  EXPECT_DOUBLE_EQ(std::get<double>(calculate("Simplify[1. x] /. x -> 2")), 2.0);
  EXPECT_DOUBLE_EQ(std::get<double>(calculate("Simplify[1.*^-14]")), 1e-14);
}

TEST(NrginitWolfram, ChopRemovesSmallApproximateComponents) {
  WL::Evaluator evaluator;
  const auto calculate = [&](const std::string &text) { return evaluator.evaluate(WL::parse("test.m", text)); };
  EXPECT_EQ(std::get<WL::Exact>(calculate("Chop[0.000000000001]")), 0);
  EXPECT_EQ(std::get<WL::Exact>(calculate("Chop[1/1000000000000]")), WL::Exact(1) / 1000000000000LL);
  EXPECT_EQ(WL::complex(calculate("Chop[0.000000000001 + 2 I]"), {}), WL::Complex(0.0, 2.0));
  evaluator.bind("op", WL::Operator{{WL::Complex(1e-12, 0), {}}});
  EXPECT_TRUE(std::get<WL::Operator>(calculate("Chop[op]")).empty());
  EXPECT_THROW(calculate("Chop[1, -1]"), std::runtime_error);
}

TEST(NrginitWolfram, ChopUsesTheScaledLocalMatrix) {
  namespace AS = NRG::AbelianShell;
  WL::Evaluator evaluator;
  WL::TensorTerm term{AS::operator*(10.0, AS::cdag(0, AS::Spin::up)), {}};
  term.local[1].resize(2, 2);
  term.local[1] << WL::Complex(5e-11, 1e-12), WL::Complex(5e-13, 2e-12), WL::Complex(1.0, 2.0), 0.0;
  evaluator.bind("op", WL::TensorOperator{std::move(term)});
  const auto chopped = std::get<WL::TensorOperator>(evaluator.evaluate(WL::parse("test.m", "Chop[op]")));
  ASSERT_EQ(chopped.size(), 1);
  EXPECT_EQ(chopped[0].local[0].size(), 0);
  const auto &matrix = chopped[0].local[1];
  ASSERT_EQ(matrix.rows(), 2);
  ASSERT_EQ(matrix.cols(), 2);
  const auto coefficient = AS::matrix_element(1, chopped[0].fermions, 0);
  EXPECT_DOUBLE_EQ((coefficient * matrix(0, 0)).real(), 5e-10);
  EXPECT_EQ((coefficient * matrix(0, 0)).imag(), 0.0);
  EXPECT_EQ(coefficient * matrix(0, 1), WL::Complex{});
  EXPECT_EQ(coefficient * matrix(1, 0), WL::Complex(10.0, 20.0));
}

TEST(NrginitWolfram, ChopUsesProductsOfBothLocalFactors) {
  using NRG::AbelianShell::matrix_element;
  WL::Evaluator evaluator;
  WL::TensorTerm term{NRG::AbelianShell::unity(), {}};
  term.local[0].resize(2, 2);
  term.local[0] << WL::Complex(0.15, 1.0), 0.0, 0.04, 0.0;
  term.local[1].resize(2, 2);
  term.local[1] << 1.0, 0.2, 0.005, 4.0;
  evaluator.bind("op", WL::TensorOperator{std::move(term)});
  const auto chopped = std::get<WL::TensorOperator>(evaluator.evaluate(WL::parse("test.m", "Chop[op, 0.1]")));
  const auto entry = [&](const int i, const int j, const int k, const int l) {
    WL::Complex value{};
    for (const auto &part : chopped) value += matrix_element(0, part.fermions, 0) * part.local[0](i, j) * part.local[1](k, l);
    return value;
  };
  EXPECT_EQ(entry(0, 0, 0, 0), WL::Complex(0.15, 1.0));
  EXPECT_EQ(entry(0, 0, 0, 1), WL::Complex(0.0, 0.2));
  EXPECT_EQ(entry(0, 0, 1, 0), WL::Complex{});
  EXPECT_EQ(entry(1, 0, 0, 1), WL::Complex{});
  EXPECT_EQ(entry(1, 0, 1, 1), WL::Complex(0.16, 0.0));
}

TEST(NrginitWolfram, DelayedRulesConditionsAndIntegerMatching) {
  WL::Evaluator evaluator;
  const auto evaluated = evaluator.evaluate(WL::parse("test.m", R"(
    offset = 1;
    old = offset;
    f[n_] := -1;
    f[n_Integer] /; n > 0 := offset + n;
    f[0] := 12;
    offset = 5;
    old + f[0] + f[1+1] + f[2.0] + f[-2]
  )"));
  EXPECT_EQ(std::get<WL::Exact>(evaluated), 18);
}

TEST(NrginitWolfram, DelayedSymbolsReadCurrentValuesAndCanBeReassigned) {
  WL::Evaluator evaluator;
  const auto calculate = [&](const std::string &text) { return evaluator.evaluate(WL::parse("test.m", text)); };
  EXPECT_EQ(std::get<WL::Exact>(calculate("x = 2; y := x + 1; earlier = y; x = 5; y - earlier")), 3);
  EXPECT_EQ(std::get<WL::Exact>(*evaluator.lookup("y")), 6);
  EXPECT_EQ(std::get<WL::Exact>(calculate("y = 7; x = 8; y")), 7);
  EXPECT_EQ(std::get<WL::Exact>(calculate("y := x + 2; y")), 10);
  EXPECT_TRUE(std::get<bool>(calculate("unread := Unsupported[]; ValueQ[unread]")));
  EXPECT_THROW(calculate("unread"), std::runtime_error);
  EXPECT_THROW(calculate("recursive := recursive; recursive"), std::runtime_error);
}

TEST(NrginitWolfram, DelayedSymbolsRetainLocalBindings) {
  WL::Evaluator evaluator;
  const auto calculate = [&](const std::string &text) { return evaluator.evaluate(WL::parse("test.m", text)); };
  EXPECT_EQ(std::get<WL::Exact>(calculate(R"(
    define[n_] := Module[{x = 2}, saved := n + x; x = 5];
    define[3];
    x = 20;
    saved
  )")), 8);
  EXPECT_EQ(std::get<WL::Exact>(calculate("callback := (# + x)&; callback[4]")), 24);
  EXPECT_EQ(std::get<WL::Exact>(calculate("cached := (cached = 11); cached + cached")), 22);
}

TEST(NrginitWolfram, ImmediateDefinitionsUseEvaluatedArgumentsAndValues) {
  WL::Evaluator evaluator;
  evaluator.bind("first", WL::Orbital{0});
  evaluator.bind("second", WL::Orbital{1});
  const auto evaluated = evaluator.evaluate(WL::parse("test.m", R"(
    site = first;
    index = -2;
    phase[site] = index;
    phase[orb_] := 1;
    site = second;
    index = 3;
    phase[first] + phase[site]
  )"));
  EXPECT_EQ(std::get<WL::Exact>(evaluated), -1);
  EXPECT_EQ(std::get<WL::Exact>(evaluator.evaluate_call("phase", {}, {WL::Orbital{0}})), -2);
  const auto pattern = evaluator.evaluate(WL::parse("test.m", "offset = 2; f[n_Integer] = n+offset; offset = 7; f[3]"));
  EXPECT_EQ(std::get<WL::Exact>(pattern), 5);
}

TEST(NrginitWolfram, ValueQTestsSymbolBindings) {
  WL::Evaluator evaluator;
  const auto calculate = [&](const std::string &text) { return std::get<bool>(evaluator.evaluate(WL::parse("test.m", text))); };
  EXPECT_FALSE(calculate("ValueQ[unset]"));
  EXPECT_TRUE(calculate("zero = 0; ValueQ[zero]"));
  EXPECT_TRUE(calculate("Module[{local = 0}, ValueQ[local]]"));
  EXPECT_THROW(calculate("ValueQ[1]"), std::runtime_error);
}

TEST(NrginitWolfram, JoinsAndAppliesParameterRules) {
  WL::Evaluator evaluator;
  const auto evaluated = evaluator.evaluate(WL::parse("test.m", R"(
    pending = 2 a + b;
    params = Join[{}, {a -> 3}, {a -> 9, b -> 1/7}];
    pending /. params
  )"));
  EXPECT_EQ(std::get<WL::Exact>(evaluated), WL::Exact(43) / 7);
  const auto once = evaluator.evaluate(WL::parse("test.m", "x /. {x -> y, y -> 1}"));
  EXPECT_EQ(std::get<WL::Symbol>(once).name, "y");
}

TEST(NrginitWolfram, AppliesDelayedReplacementsWithLocalBindings) {
  WL::Evaluator evaluator;
  const auto evaluated = evaluator.evaluate(WL::parse("test.m", R"(
    offset = 1;
    replacements[n_Integer] := {x :> n, {ch_Integer, 0} :> ch + n + offset};
    rules = Join[replacements[3], {x -> 99, y -> x, u :> Unsupported[]}];
    offset = 7;
    {x, {2, 0}, {2.5, 0}, y} /. rules
  )"));
  const auto &list = std::get<WL::CallPtr>(evaluated)->arguments;
  ASSERT_EQ(list.size(), 4U);
  EXPECT_EQ(std::get<WL::Exact>(list[0]), 3);
  EXPECT_EQ(std::get<WL::Exact>(list[1]), 12);
  EXPECT_EQ(std::get<double>(std::get<WL::CallPtr>(list[2])->arguments[0]), 2.5);
  EXPECT_EQ(std::get<WL::Symbol>(list[3]).name, "x");
}

TEST(NrginitWolfram, ReplacementsPreserveZeroNativeOperators) {
  using namespace NRG::AbelianShell;
  WL::Evaluator evaluator;
  evaluator.bind("zeroOp", 0.0 * number(0));
  evaluator.bind("nonzeroOp", number(0));
  const auto rule = " /. f[ca_, ch_, sp_] :> f[ca, 1-ch, sp]";
  const auto zero = std::get<WL::Operator>(evaluator.evaluate(WL::parse("test.m", std::string("zeroOp") + rule)));
  EXPECT_TRUE(std::ranges::all_of(zero, [](const auto &term) { return term.coef == WL::Complex{}; }));
  EXPECT_THROW(evaluator.evaluate(WL::parse("test.m", std::string("nonzeroOp") + rule)), std::runtime_error);
}

TEST(NrginitWolfram, ParsesAndMatchesStringLiterals) {
  WL::Evaluator evaluator;
  const auto result = evaluator.evaluate(WL::parse("test.m", R"(
    op["n_d^2"] := "occupation";
    op[name_] := name;
    {op["n_d^2"], op["quote: \" slash: \\ \n\t"], ""}
  )"));
  const auto &list = *std::get<WL::CallPtr>(result);
  ASSERT_EQ(list.arguments.size(), 3U);
  EXPECT_EQ(std::get<std::string>(list.arguments[0]), "occupation");
  EXPECT_EQ(std::get<std::string>(list.arguments[1]), "quote: \" slash: \\ \n\t");
  EXPECT_EQ(std::get<std::string>(list.arguments[2]), "");
  EXPECT_THROW(WL::parse("test.m", R"("unclosed)"), std::runtime_error);
  EXPECT_THROW(WL::parse("test.m", R"("\z")"), std::runtime_error);
}

TEST(NrginitWolfram, EvaluatesFiniteSumsWithScopedIterators) {
  WL::Evaluator evaluator;
  const auto exact = [&](const std::string &text) { return std::get<WL::Exact>(evaluator.evaluate(WL::parse("test.m", text))); };
  EXPECT_EQ(exact("i = 99; Sum[i j, {i, 2}, {j, 0, i}] + i"), 106);
  EXPECT_EQ(exact("Sum[Unsupported[i], {i, 1, 0}]"), 0);
  EXPECT_EQ(exact("Sum[i a, {i, 0, 2}] /. {a -> 2}"), 6);
  EXPECT_THROW(exact("Sum[i, {i, 0, 1.5}]"), std::runtime_error);
}

TEST(NrginitWolfram, EvaluatesTablesAndTotalsWithScopedIterators) {
  WL::Evaluator evaluator;
  const auto calculate = [&](const std::string &text) { return evaluator.evaluate(WL::parse("test.m", text)); };
  EXPECT_TRUE(std::get<bool>(calculate("Table[i+j, {i, {1, 3}}, {j, 0, 1}] === {{1, 2}, {3, 4}}")));
  EXPECT_TRUE(std::get<bool>(calculate("Table[Unsupported[i], {i, 1, 0}] === {}")));
  EXPECT_EQ(std::get<WL::Exact>(calculate("i = 99; Total[Table[i^2, {i, 2, 4}]] + i")), 128);
  EXPECT_THROW(calculate("Total[1]"), std::runtime_error);
  EXPECT_THROW(calculate("Table[i, {i, 0, 1.5}]"), std::runtime_error);
}

TEST(NrginitWolfram, EvaluatesOnlyTheSelectedBranch) {
  WL::Evaluator evaluator;
  const auto evaluated = evaluator.evaluate(WL::parse("test.m", R"(
    result = 1;
    If[2 > 1, result = 2, Unsupported[]];
    If["MAGFIELD" == "MAGFIELD", result = result + 1, Unsupported[]];
    If["QS" == "QSZ", Unsupported[]];
    If[False, result = 9];
    If[False, Unsupported[], result + 2]
  )"));
  EXPECT_EQ(std::get<WL::Exact>(evaluated), 5);
  EXPECT_THROW(evaluator.evaluate(WL::parse("test.m", "If[1, 2, 3]")), std::runtime_error);
}

TEST(NrginitWolfram, BooleanOrShortCircuitsAndBindsAfterAnd) {
  WL::Evaluator evaluator;
  const auto calculate = [&](const std::string &text) { return evaluator.evaluate(WL::parse("test.m", text)); };
  EXPECT_TRUE(std::get<bool>(calculate("True || False && Unsupported[]")));
  EXPECT_TRUE(std::get<bool>(calculate("False || 1 == 1 || Unsupported[]")));
  EXPECT_FALSE(std::get<bool>(calculate("Or[] || False")));
  EXPECT_THROW(calculate("False || 1"), std::runtime_error);
}

TEST(NrginitWolfram, EvaluatesPureFunctionsWithScopedNumberedSlots) {
  WL::Evaluator evaluator;
  const auto exact = [&](const std::string &text) { return std::get<WL::Exact>(evaluator.evaluate(WL::parse("test.m", text))); };
  EXPECT_EQ(exact(R"(
    makeFunction[offset_] := (offset + 2 # + #2)&;
    applyFunction[fn_] := fn[3, 5];
    f = makeFunction[7];
    applyFunction[f]
  )"), 18);
  EXPECT_EQ(exact("(# + (2 #&)[3]&)[4]"), 10);
  EXPECT_EQ(exact("f = (f = 0; #)&; f[5]"), 5);
  EXPECT_THROW(exact("((#2&)[1]&)[7, 13]"), std::runtime_error);
  EXPECT_EQ(exact("(Plus[##2]&)[1, 2, 3]"), 5);
}

TEST(NrginitWolfram, MatrixListAndSequenceOperations) {
  WL::Evaluator evaluator;
  const auto calculate = [&](const std::string &text) { return evaluator.evaluate(WL::parse("test.m", text)); };
  EXPECT_TRUE(std::get<bool>(calculate("1/2 {{2, 0},{0, 4}} . {3, 5} === {3, 10}")));
  EXPECT_TRUE(std::get<bool>(calculate("{2, 3} . {{1, 2},{3, 4}} === {11, 16}")));
  EXPECT_TRUE(std::get<bool>(calculate("Transpose[{{1, 2, 3},{4, 5, 6}}] === {{1,4},{2,5},{3,6}}")));
  EXPECT_TRUE(std::get<bool>(calculate("Plus @@@ {{1,2},{3,4}} === {3,7} && ((2 #&) /@ {1,2}) === {2,4}")));
  EXPECT_TRUE(std::get<bool>(calculate("f[head_[args___], last_] := {args, last}; f[{1,2},3] === {1,2,3}")));
  EXPECT_TRUE(std::get<bool>(calculate("f[items__Integer] := Plus[items]; f[2,3,5] === 10")));
  EXPECT_TRUE(std::get<bool>(calculate("Cases[{{1,1}, {2,3}, {4,4}}, {i_,i_} :> i] === {1,4}")));
  EXPECT_TRUE(WL::parse("test.m", "x . y ** z").parts[2].is_call("nc", 2));
  EXPECT_TRUE(WL::parse("test.m", R"(x \[CenterDot] y . z)").parts[2].is_call("Dot", 2));
  EXPECT_THROW(calculate("{{1},{2,3}} . {2}"), std::runtime_error);
  EXPECT_THROW(calculate("f[1, 2.5]"), std::runtime_error);
}

TEST(NrginitWolfram, WithCasesAndFiniteSeries) {
  WL::Evaluator evaluator;
  const auto calculate = [&](const std::string &text) { return evaluator.evaluate(WL::parse("test.m", text)); };
  EXPECT_TRUE(std::get<bool>(calculate(R"(
    offset = 8;
    With[{offset = 2}, foo[n_Integer] := n + offset];
    SetAttributes[foo, Listable];
    (foo[{1,2,3}] === {3,4,5}) && (offset === 8)
  )")));
  EXPECT_TRUE(std::get<bool>(calculate("ClearAll[foo]; foo[v_] := v; foo[1] === 1")));
  EXPECT_TRUE(std::get<bool>(calculate("Cases[{{1}, 3, {2,4}}, {items__Integer} :> Plus[items]] === {1,6}")));
  EXPECT_TRUE(std::get<bool>(calculate(R"(
    count = 0;
    cases = Cases[{{1}, {4}, 2}, {i_} -> (count += 1; i + count)];
    cases === {2,5} && count === 1
  )")));
  EXPECT_TRUE(std::get<bool>(calculate("Table[m, {m, 1/2, -1/2, -1}] === {1/2, -1/2} && \"A\" != \"B\" && 1 =!= 1.0")));
  EXPECT_NEAR(WL::real(calculate("Normal[Series[Exp[x], {x,0,3}]] /. x -> 1/2"), {}), 79.0/48.0, 1e-14);
  EXPECT_EQ(std::get<WL::Exact>(calculate("Normal[Series[(x-1)^2, {x,1,1}]] /. x -> 5")), 0);
  EXPECT_THROW(calculate("Table[i, {i,1,2,0}]"), std::runtime_error);
}

TEST(NrginitWolfram, RepeatsReplacementsUntilStable) {
  WL::Evaluator evaluator;
  const auto calculate = [&](const std::string &text) { return evaluator.evaluate(WL::parse("test.m", text)); };
  EXPECT_TRUE(std::get<bool>(calculate("((x + 1) //. {x -> y, y -> 2}) === 3")));
  EXPECT_TRUE(std::get<bool>(calculate("({x, 2} /. x -> y) === {y, 2}")));
  EXPECT_THROW(calculate("x //. {x -> y, y -> x}"), std::runtime_error);
}

TEST(NrginitWolfram, ChecksStrictEqualityAndShortCircuitsAssertions) {
  WL::Evaluator evaluator;
  const auto calculate = [&](const std::string &text) { return evaluator.evaluate(WL::parse("test.m", text)); };
  EXPECT_TRUE(std::get<bool>(calculate("\"QSTZ\" === \"QSTZ\" && 0 == 0 && {x, 1} === {x, 1}")));
  EXPECT_FALSE(std::get<bool>(calculate("1 === 1.0 && Unsupported[]")));
  EXPECT_TRUE(std::holds_alternative<std::monostate>(calculate("MyAssert[1 === 1 && True]")));
  EXPECT_THROW(calculate("MyAssert[missing]"), std::runtime_error);
  EXPECT_THROW(calculate("MyAssert[False && Unsupported[]]"), std::runtime_error);
}

TEST(NrginitWolfram, EvaluatesNamedFunctionsAndListIterators) {
  WL::Evaluator evaluator;
  const auto calculate = [&](const std::string &text) { return evaluator.evaluate(WL::parse("test.m", text)); };
  const auto result = calculate(R"(
    generator[offset_] := Function[{x, y}, offset + x y];
    evaluateHeld[fn_] := (ReleaseHold[fn])[3, 5];
    moment[x_] := 0;
    moment[F] = evaluateHeld[generator[2]];
    Sum[moment[label] + Sum[value, {value, {1/2, 3/2}}], {label, {F, G}}]
  )");
  EXPECT_EQ(std::get<WL::Exact>(result), 21);
  EXPECT_THROW(calculate("Function[{x, x}, x]"), std::runtime_error);
  EXPECT_THROW(calculate("(Function[{x, y}, x+y])[1]"), std::runtime_error);
}

TEST(NrginitWolfram, ScopesModuleVariablesAndAppliesPrefixAndInfixFunctions) {
  WL::Evaluator evaluator;
  const auto calculate = [&](const std::string &text) { return evaluator.evaluate(WL::parse("test.m", text)); };
  const auto result = calculate(R"(
    x = 8;
    pair[a_, b_] := 10 a + b;
    Module[{x = 3, y = ToExpression @ "1/2"},
      result = (x ~ pair ~ 4)/2 + y;
      Module[{x = x+1}, inner = x];
      x = 7
    ];
    result + x + inner
  )");
  EXPECT_EQ(std::get<WL::Exact>(result), WL::Exact(59) / 2);
  EXPECT_THROW(calculate("Module[{x, x}, x]"), std::runtime_error);
}

TEST(NrginitWolfram, PostfixApplicationAndBooleanNegationRespectPrecedence) {
  WL::Evaluator evaluator;
  const auto result = evaluator.evaluate(WL::parse("test.m", R"(
    value = 1+2 // (#^2&) // (#+1&);
    If[!value == 9 && !!True, value, 0]
  )"));
  EXPECT_EQ(std::get<WL::Exact>(result), 10);
}

TEST(NrginitWolfram, SelectsNestedListParts) {
  WL::Evaluator evaluator;
  const auto calculate = [&](const std::string &text) { return evaluator.evaluate(WL::parse("parts.m", text)); };
  EXPECT_EQ(std::get<WL::Exact>(calculate("Table[{i, i^2}, {i, 3}][[-1, 2]]")), 9);
  EXPECT_EQ(std::get<WL::Exact>(calculate("{{1,2},{3,4}}[[1]][[2]]")), 2);
  EXPECT_EQ(std::get<WL::Exact>(calculate("Length[{{1,2}}[[1]]]")), 2);
  EXPECT_EQ(std::get<WL::Exact>(calculate("Length[{a, b}]")), 2);
  EXPECT_EQ(std::get<WL::Symbol>(calculate("{a, b}[[2]]")).name, "b");
  EXPECT_EQ(std::get<WL::Exact>(calculate("{a, 2}[[i]] /. i -> 2")), 2);
  EXPECT_THROW(calculate("{1}[[0]]"), std::runtime_error);
  EXPECT_THROW(calculate("{1}[[2]]"), std::runtime_error);
}

TEST(NrginitWolfram, ReportsSourceLocation) {
  try {
    WL::parse("test.m", "\n  H = d[;");
    FAIL() << "Invalid model parsed successfully";
  } catch (const std::runtime_error &error) {
    EXPECT_NE(std::string(error.what()).find("test.m:2:"), std::string::npos);
  }
  WL::Evaluator evaluator;
  EXPECT_THROW(evaluator.evaluate(WL::parse("test.m", "f[x_] := f[x]; f[1]")), std::runtime_error);
  EXPECT_THROW(WL::parse("test.m", "(* unclosed comment"), std::runtime_error);
  EXPECT_THROW(WL::parse("test.m", "2--3"), std::runtime_error);
}

} // namespace
