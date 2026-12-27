#include "sp2k-impurity.hpp"
#include "params.hpp"
#include "read-input.hpp"

#include <gtest/gtest.h>
#include <sstream>

namespace {
using namespace NRG::SP2K;

TEST(SP2KImpurity, FundamentalCasimir) {
  for (int k = 1; k <= NRG::Symplectic::max_rank; ++k) {
    EXPECT_DOUBLE_EQ(sp_casimir({1},k),(2*k+1)/4.);
    EXPECT_DOUBLE_EQ(sp_casimir({2},k),k+1.);
  }
}

TEST(SP2KImpurity, FundamentalMomentOperators) {
  for (int k = 1; k <= NRG::Symplectic::max_rank; ++k) {
    const auto model = fundamental_kondo(k,0.4);
    const NRG::Symplectic::Coefficients coeff(k);
    size_t operator_count = 1; // identity
    for (const auto &[name,t] : model.tensors) {
      const auto d = coeff.dimension(t.weight);
      EXPECT_EQ(t.weight,(name == "G_imp" ? Weight{2} : Weight{1,1}));
      const auto &r = t.blocks.at({0,0,0});
      EXPECT_DOUBLE_EQ(r.squaredNorm()*2*k/d,0.5);
      operator_count += d;
    }
    EXPECT_EQ(operator_count,size_t(4*k*k));
  }
}

TEST(SP2KImpurity, AndersonHundShell) {
  for (int k = 1; k <= NRG::Symplectic::max_rank; ++k) {
    const auto model = anderson_hund(k,0.2,0.16);
    ASSERT_EQ(model.sectors.size(),size_t(k+1));
    NRG::Symplectic::Coefficients coeff(k);
    size_t states = 0;
    for (int a = 0; a <= k; ++a) {
      const auto &s = model.sectors[a];
      EXPECT_EQ(s.spin,k-a);
      EXPECT_EQ(s.parity,(k-a)%2 ? -1 : 1);
      EXPECT_EQ(s.weight,NRG::Symplectic::fundamental_weight(a));
      EXPECT_DOUBLE_EQ(s.h(0,0).real(),-0.2*(k-a)*(k-a+2)/4.);
      states += coeff.dimension(s.weight)*(s.spin+1);
    }
    EXPECT_EQ(states,size_t{1} << (2*k));
  }
}

#ifdef NRG_SYM_MORE
// Expand the seed without using the solver's energy conversion or multiplicities.
std::vector<double> levels(const SP2KImpurity &model, const std::string &name, const bool complex_data = false) {
  NRG::Params P;
  P.symtype = name;
  P.absolute = true;
  std::stringstream data;
  SP2KSeedBuilder(model).write(data,P,2,complex_data);
  std::string line;
  while (data.peek() == '#') std::getline(data,line);
  size_t channels, nmax, count;
  data >> channels >> nmax >> count;
  std::getline(data,line);
  std::getline(data,line);
  std::vector<double> values;
  for (size_t i = 0; i < count; ++i) {
    int spin, a, b = 0;
    data >> spin >> a;
    if (channels == 2) data >> b;
    const auto dim = channels == 1 ? a+1 : (a+1)*(b+1)*(a+b+2)*(a+2*b+3)/6;
    size_t n;
    data >> n;
    for (size_t j = 0; j < n; ++j) {
      double energy;
      data >> energy;
      values.insert(values.end(),dim*(name == "SP2KSU2" ? spin : 1),energy);
    }
  }
  EXPECT_TRUE(data.good());
  std::sort(values.begin(),values.end());
  return values;
}

TEST(SP2KImpurity, ChainCalculatedByTheInitializer) {
  NRG::Params P;
  P.symtype = "SP2KSU2";
  EXPECT_NO_THROW(NRG::validate_symplectic_options(P));
  for (const auto tri : {"old", "rkpw"}) {
    P.tri = tri;
    EXPECT_NO_THROW(NRG::validate_symplectic_options(P));
  }
  for (const auto tri : {"cpp", "manual", "none"}) {
    P.tri = tri;
    EXPECT_THROW(NRG::validate_symplectic_options(P), std::invalid_argument);
  }
}

TEST(SP2KImpurity, MixedCopiesAndSharedProjections) {
  SP2KImpurity model;
  model.channels = 1;
  Matrix h = Matrix::Zero(2,2);
  h(0,1) = {0,0.5};
  h(1,0) = {0,-0.5};
  model.sectors = {{1,{},1,h},{3,{},1,Matrix::Zero(1,1)}};
  EXPECT_THROW(validate(model,false,false),std::invalid_argument);
  for (const auto name : {"SP2KSU2","SP2KSZ"}) {
    const auto e = levels(model,name,true);
    ASSERT_EQ(e.size(),32u);
    for (size_t i = 0; i < e.size(); ++i) EXPECT_NEAR(e[i],i < 8 ? 0. : i < 24 ? 0.5 : 1.,1e-13);
  }
  model.sectors.front().h(1,0) = {0,0.5};
  EXPECT_THROW(validate(model,true,true),std::invalid_argument);
}

TEST(SP2KImpurity, Sp4GeneratorExchange) {
  SP2KImpurity model;
  model.channels = 2;
  model.sectors = {{0,{1},1,Matrix::Zero(1,1)}};
  model.symplectic_exchange = 1.;
  // 4 x (3*1 + 2*4 + 5) = 3*4 + 2*(1+5+10) + (4+16).
  for (const auto name : {"SP2KSU2","SP2KSZ"}) {
    const auto e = levels(model,name);
    ASSERT_EQ(e.size(),64u);
    for (size_t i = 0; i < e.size(); ++i)
      EXPECT_NEAR(e[i],i < 2 ? 0. : i < 6 ? 0.25 : i < 16 ? 1. : i < 28 ? 1.25 : 1.5,1e-13);
  }
}

TEST(SP2KImpurity, ResonantLevel) {
  SP2KImpurity model;
  model.channels = 1;
  model.sectors = {{1,{},-1,Matrix::Zero(1,1)},{0,{1},1,Matrix::Zero(1,1)}};
  model.tensors["d"] = {1,{1},-1,{{{1,0,0},Matrix::Constant(1,1,-std::sqrt(2.))}},1};
  model.contractions.push_back({"d","f0",0.125});
  for (const auto name : {"SP2KSU2","SP2KSZ"}) {
    const auto e = levels(model,name);
    ASSERT_EQ(e.size(),16u);
    for (size_t i = 0; i < e.size(); ++i)
      EXPECT_NEAR(e[i],0.125*(i == 0 ? 0 : i < 5 ? 1 : i < 11 ? 2 : i < 15 ? 3 : 4),1e-13);
  }
}
#endif
} // namespace
