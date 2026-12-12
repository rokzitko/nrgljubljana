#include "symplectic.hpp"
#include "su2_shell.hpp"

#include <gtest/gtest.h>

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
