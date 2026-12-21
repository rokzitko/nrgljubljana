#include "symplectic.hpp"
#include "su2_shell.hpp"

#include <gtest/gtest.h>
#include <numeric>

using namespace NRG::Symplectic;

TEST(Symplectic, ShellDimensionAndFusion) {
  for (int k = 1; k <= max_rank; ++k) {
    Coefficients coefficients(k);
    size_t states = 0;
    for (int a = 0; a <= k; ++a) {
      const auto local = fundamental_weight(a);
      const auto dim = coefficients.dimension(local);
      states += (k-a+1)*dim;
      for (int b = 0; b <= k; ++b) {
        size_t coupled = 0;
        for (const auto &[w,count] : coefficients.fuse(local,b))
          coupled += count*coefficients.dimension(w);
        EXPECT_EQ(coupled,dim*coefficients.dimension(fundamental_weight(b))) << k << ' ' << a << ' ' << b;
      }
    }
    EXPECT_EQ(states,size_t{1} << (2*k));
  }
}

TEST(Symplectic, RepeatedIrrepAndFundamentalSelection) {
  Coefficients coefficients(3);
  const Weight w{2,1,0}; // Dynkin labels (1,1,0)
  EXPECT_EQ(coefficients.dimension(w),64);
  EXPECT_EQ(coefficients.fuse(w,2).at(w),2);
  for (const auto &[out,copies] : coefficients.fuse(w,1)) {
    EXPECT_EQ(copies,1);
    EXPECT_EQ(fermion_sign(out),-fermion_sign(w));
  }
}

TEST(Symplectic, AdjointContraction) {
  // In the fundamental, adjoint tensors are proportional to the generators.
  // Contracting two unit reduced tensors gives T1.T2/C_F independently of
  // the overall sign chosen for the adjoint intertwiner.
  const Weight f{1}, adj{2};
  for (int k = 1; k <= 3; ++k) {
    Coefficients coefficients(k);
    const Branch b{f,1,0};
    EXPECT_NEAR(coefficients.contract({},b,b,adj,0,0),-1.,1e-12);
    EXPECT_NEAR(coefficients.contract(adj,b,b,adj,0,0),1./(2*k+1),1e-12);
    if (k > 1) {
      EXPECT_NEAR(coefficients.contract({1,1},b,b,adj,0,0),-1./(2*k+1),1e-12);
    }
  }
}

TEST(Symplectic, AdjointOuterCopies) {
  Coefficients coefficients(2);
  const Weight w{2,1}, adj{2};
  ASSERT_EQ(coefficients.fuse(w,adj).at(w),2);
  // Recoupling with a fundamental spectator preserves the trace inner
  // product on both outer copies, including the two zero-weight states.
  const auto children = coefficients.fuse(w,1);
  double gram[2][2]{};
  const Branch branch{w,1,0};
  for (const auto &[ket,n] : children) {
    ASSERT_EQ(n,1);
    for (const auto &[bra,count] : coefficients.fuse(ket,adj)) {
      if (!children.contains(bra)) continue;
      for (int c = 0; c < count; ++c) {
        const double a = coefficients.propagate(bra,ket,branch,branch,adj,c,0);
        const double b = coefficients.propagate(bra,ket,branch,branch,adj,c,1);
        const double dim = coefficients.dimension(bra);
        gram[0][0] += dim*a*a;
        gram[0][1] += dim*a*b;
        gram[1][1] += dim*b*b;
      }
    }
  }
  EXPECT_NEAR(gram[0][0],64.,1e-10);
  EXPECT_NEAR(gram[0][1],0.,1e-10);
  EXPECT_NEAR(gram[1][1],64.,1e-10);
}

TEST(Symplectic, OrderedTensorProducts) {
  Coefficients coefficients(2);
  const Weight w{2,1}, adj{2}, f{1};
  // The change of coupling order is orthogonal, including both copies
  // of 16 in 16 x 10, either on the output leg or in the operator pair.
  const auto check = [&](Weight ket, Weight a, Weight b) {
    std::vector<std::vector<double>> rows;
    for (const auto &[mid,nb] : coefficients.fuse(ket,b)) {
      const auto left = coefficients.fuse(mid,a);
      if (!left.contains(w)) continue;
      for (int i = 0; i < left.at(w); ++i) for (int j = 0; j < nb; ++j) {
        auto &row = rows.emplace_back();
        for (const auto &[c,n] : coefficients.fuse(a,b)) {
          const auto result = coefficients.fuse(ket,c);
          if (!result.contains(w)) continue;
          for (int d = 0; d < result.at(w); ++d) for (int t = 0; t < n; ++t)
            row.push_back(coefficients.compose(w,mid,ket,{a,i},{b,j},{c,d},t));
        }
      }
    }
    ASSERT_GE(rows.size(),2u);
    for (const auto &row : rows) ASSERT_EQ(row.size(),rows.size());
    for (const auto &x : rows) for (const auto &y : rows)
      EXPECT_NEAR(std::inner_product(x.begin(),x.end(),y.begin(),0.),&x == &y ? 1. : 0.,1e-12);
  };
  check(w,f,f);
  check({},w,adj);
  check(w,adj,adj);
}

TEST(Symplectic, HigherTensorCharacter) {
  // Sp(4): 16 x 35, with neither operand fundamental or adjoint.
  Coefficients coefficients(2);
  const Weight w{2,1}, mu{3,1};
  const auto product = coefficients.fuse(w,mu);
  EXPECT_EQ(product,coefficients.fuse(mu,w));
  size_t states = 0;
  for (const auto &[bra,count] : product) {
    states += count*coefficients.dimension(bra);
    // With a scalar spectator the change of coupling order is the identity.
    for (int c = 0; c < count; ++c)
      for (int d = 0; d < count; ++d)
        EXPECT_NEAR(coefficients.propagate(bra,w,{bra,0,0},{w,0,0},mu,c,d),c == d ? 1. : 0.,1e-11);
  }
  EXPECT_EQ(states,16u*35u);
}

TEST(Symplectic, RecouplingPreservesTheTwoFusionCopies) {
  Coefficients coefficients(3);
  const Weight ancestor{2,1,0};
  const auto output_fusion = coefficients.fuse(ancestor,1);
  double gram[2][2]{};
  for (const auto &[out,copies] : output_fusion) {
    for (int copy = 0; copy < copies; ++copy) {
      const Branch bra{ancestor,1,copy};
      const double a = coefficients.end(out,ancestor,bra,{ancestor,2,0});
      const double b = coefficients.end(out,ancestor,bra,{ancestor,2,1});
      const double dim = coefficients.dimension(out);
      gram[0][0] += dim*a*a;
      gram[0][1] += dim*a*b;
      gram[1][1] += dim*b*b;
    }
  }
  const double norm = double(coefficients.dimension(ancestor)) * coefficients.dimension(fundamental_weight(1)) /
                       coefficients.dimension(fundamental_weight(2));
  EXPECT_NEAR(gram[0][0],norm,1e-10);
  EXPECT_NEAR(gram[1][1],norm,1e-10);
  EXPECT_NEAR(gram[0][1],0.,1e-10);
}

TEST(Symplectic, AncestorFermionWithRepeatedFusion) {
  Coefficients coefficients(3);
  const Weight ancestor{2,1,0}, target{2,1,1};
  // Both copies of ancestor in ancestor x site must remain orthogonal
  // when the fundamental acts on the ancestor instead of the site.
  ASSERT_EQ(coefficients.fuse(ancestor,2).at(ancestor),2);
  const auto children = coefficients.fuse(target,2);
  double gram[2][2]{};
  for (const auto &[out,count] : coefficients.fuse(ancestor,1)) {
    ASSERT_EQ(count,1);
    if (!children.contains(out)) continue;
    for (int copy = 0; copy < children.at(out); ++copy) {
      const Branch bra{target,2,copy};
      const double a = coefficients.propagate(out,ancestor,bra,{ancestor,2,0});
      const double b = coefficients.propagate(out,ancestor,bra,{ancestor,2,1});
      const double dim = coefficients.dimension(out);
      gram[0][0] += dim*a*a;
      gram[0][1] += dim*a*b;
      gram[1][1] += dim*b*b;
    }
  }
  EXPECT_NEAR(gram[0][0],coefficients.dimension(target),1e-10);
  EXPECT_NEAR(gram[1][1],coefficients.dimension(target),1e-10);
  EXPECT_NEAR(gram[0][1],0.,1e-10);
}

TEST(Symplectic, SixChannelHoppingReciprocity) {
  // This bath transition reaches a depth where a numerical rank decision
  // can give 45 rather than 44 states at weight (1,-1,1,-1,-2,0) in a.
  Coefficients coefficients(6);
  const Weight a{3,2,1,1,1,0}, b{2,2,1,1,1,0}, child{2,1,1,0,0,0};
  ASSERT_EQ(coefficients.fuse(a,4).at(child),1);
  ASSERT_EQ(coefficients.fuse(b,5).at(child),2);
  // Reversing each fundamental tensor changes its squared reduced
  // matrix element by the ratio of output to input dimensions.
  const double ratio = double(coefficients.dimension(a))*coefficients.dimension(fundamental_weight(5)) /
                       (double(coefficients.dimension(b))*coefficients.dimension(fundamental_weight(4)));
  for (int copy = 0; copy < 2; ++copy) {
    const Branch bra{b,5,copy}, ket{a,4,0};
    const double forward = coefficients.hopping(child,bra,ket);
    const double reverse = coefficients.hopping(child,ket,bra);
    EXPECT_GT(std::abs(forward),0.05);
    EXPECT_NEAR(ratio*forward*forward,reverse*reverse,1e-11);
  }
}

TEST(Symplectic, TrivialAncestorAndHoppingNormalization) {
  for (int k = 1; k <= max_rank; ++k) {
    Coefficients coefficients(k);
    const Weight zero{};
    for (int a = 0; a < k; ++a) {
      const auto wa = fundamental_weight(a), wb = fundamental_weight(a+1);
      EXPECT_NEAR(coefficients.end(wb,wa,{zero,a+1,0},{zero,a,0}),1.,1e-11);
      EXPECT_NEAR(coefficients.end(wa,wb,{zero,a,0},{zero,a+1,0}),1.,1e-11);
      EXPECT_NEAR(coefficients.propagate(wb,wa,{wb,0,0},{wa,0,0}),1.,1e-11);
    }
    EXPECT_NEAR(coefficients.hopping(fundamental_weight(1),{fundamental_weight(1),0,0},{zero,1,0}),1.,1e-11);
  }
}

TEST(Symplectic, LocalFermionNumberSumRules) {
  using NRG::SU2Shell::clebsch_gordan;
  for (int k = 1; k <= max_rank; ++k) {
    Coefficients coefficients(k);
    const auto strength = [&](const int b, const int a, const int m) {
      const int j = k-a, next = k-b;
      const double sample = b > a ? 1. : 1./std::sqrt(j+1.);
      const double reduced = coefficients.local_creation(b,a)*sample/clebsch_gordan(j,-j,1,1,next,1-j);
      const double entry = reduced*clebsch_gordan(j,m,1,1,next,m+1);
      return entry*entry;
    };
    for (int a = 0; a <= k; ++a) {
      const int j = k-a;
      const double dim = coefficients.dimension(fundamental_weight(a));
      for (int m = -j; m <= j; m += 2) {
        double create = 0, annihilate = 0;
        for (const int b : {a-1,a+1}) {
          if (b < 0 || b > k) continue;
          create += strength(b,a,m)*coefficients.dimension(fundamental_weight(b))/dim;
          annihilate += strength(a,b,m-1);
        }
        EXPECT_NEAR(create,k-m,1e-10) << k << ' ' << a << ' ' << m;
        EXPECT_NEAR(annihilate,k+m,1e-10) << k << ' ' << a << ' ' << m;
      }
    }
  }
}
