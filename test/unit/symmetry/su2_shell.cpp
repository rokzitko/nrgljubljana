// The coefficient tables generated at run time for QS and SPSU2 (c++/su2_shell.hpp) must reproduce the Mathematica
// tables (c++/symmetry/coefnew/qs, spsu2), which are included here and evaluated for several spins. The multiplets of
// the added sites may differ in order and phase: the combinations are matched by their quantum numbers and the numbers
// of electrons in each channel, and the phases are determined from the tables. With one and two channels this matching
// is unique, and all entries are compared. With three and four channels some multiplets are degenerate (their basis is
// not unique); there the quantum numbers and occupations are compared, the coefficients are checked by the regression
// tests.

#include <gtest/gtest.h>

#include <cmath>
#include <cstddef>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include <su2_shell.hpp>
#include <invar.hpp>
#include <numerics.hpp>

using namespace NRG;

namespace {

using Key = std::pair<std::size_t, std::size_t>;
using Values = std::map<Key, double>;

enum class Type { QS, SPSU2 };

struct MathTables {
  std::size_t channels;
  std::vector<Invar> In, QN;
  std::map<std::pair<std::size_t, std::size_t>, double> diag; // (i, ch) -> number of electrons
};

MathTables math_tables(const Type type, const std::size_t channels) {
  MathTables t{channels, std::vector<Invar>((std::size_t{1} << (2 * channels)) + 1), {}, {}};
  t.QN = t.In;
  auto &In = t.In;
  auto &QN = t.QN;
#define DIAG(i, ch, number) t.diag[{i, ch}] = number
  if (type == Type::QS) {
    switch (channels) {
    case 1:
#include "qs/qs-1ch-In2.dat"
#include "qs/qs-1ch-QN.dat"
#include "qs/qs-1ch-diag.dat"
      break;
    case 2:
#include "qs/qs-2ch-In2.dat"
#include "qs/qs-2ch-QN.dat"
#include "qs/qs-2ch-diag.dat"
      break;
    case 3:
#include "qs/qs-3ch-In2.dat"
#include "qs/qs-3ch-QN.dat"
#include "qs/qs-3ch-diag.dat"
      break;
    case 4:
#include "qs/qs-4ch-In2.dat"
#include "qs/qs-4ch-QN.dat"
#include "qs/qs-4ch-diag.dat"
      break;
    }
  } else {
    switch (channels) {
    case 1:
#include "spsu2/spsu2-1ch-In2.dat"
#include "spsu2/spsu2-1ch-QN.dat"
#include "spsu2/spsu2-1ch-diag.dat"
      break;
    case 2:
#include "spsu2/spsu2-2ch-In2.dat"
#include "spsu2/spsu2-2ch-QN.dat"
#include "spsu2/spsu2-2ch-diag.dat"
      break;
    case 3:
#include "spsu2/spsu2-3ch-In2.dat"
#include "spsu2/spsu2-3ch-QN.dat"
#include "spsu2/spsu2-3ch-diag.dat"
      break;
    }
  }
#undef DIAG
  return t;
}

// Signature of a combination: In, QN, and the numbers of electrons in each channel
using Signature = std::tuple<std::vector<int>, std::vector<int>, std::vector<int>>;
std::vector<int> qns(const Invar &I) {
  std::vector<int> v;
  for (std::size_t k = 0; k < I.size(); ++k) v.push_back(I.getqn(k));
  return v;
}

Signature math_signature(const MathTables &t, const std::size_t i) {
  std::vector<int> occ;
  for (std::size_t ch = 0; ch < t.channels; ++ch) occ.push_back(int(t.diag.count({i, ch}) ? t.diag.at({i, ch}) : 0));
  return {qns(t.In[i]), qns(t.QN[i]), occ};
}

Signature runtime_signature(const SU2Shell::Shell &s, const std::size_t i) {
  std::vector<int> occ;
  for (std::size_t ch = 0; ch < s.channels(); ++ch) occ.push_back(s.electrons(i, ch));
  return {qns(s.in(i)), qns(s.qn(i)), occ};
}

// Mathematica combination -> runtime combination
std::vector<std::size_t> match(const MathTables &t, const SU2Shell::Shell &s) {
  std::map<Signature, std::vector<std::size_t>> runtime;
  for (std::size_t i = 1; i <= s.size(); ++i) runtime[runtime_signature(s, i)].push_back(i);
  std::vector<std::size_t> perm(s.size() + 1, 0);
  for (std::size_t i = 1; i <= s.size(); ++i) {
    auto &candidates = runtime[math_signature(t, i)];
    EXPECT_EQ(candidates.size(), 1u) << "combination " << i << " is not unique";
    if (candidates.size() == 1) perm[i] = candidates.front();
  }
  return perm;
}

Values to_values(const std::vector<AbelianShell::Entry<double>> &e) {
  Values v;
  for (const auto &[i, j, x] : e) v[{i, j}] += x;
  return v;
}
Values to_values(const std::vector<SU2Shell::Row> &rows) {
  Values v;
  for (const auto &r : rows) v[{r.i1, r.ip}] += r.factor;
  return v;
}

// Signs of the combinations relative to the Mathematica basis: union-find with parity. Each pair of corresponding
// nonzero entries gives the constraint g_i g_j = sign(x y); all constraints of all tables must be consistent.
class Gauge {
  std::map<std::size_t, std::pair<std::size_t, int>> parent; // element -> (parent, parity relative to the parent)
  std::pair<std::size_t, int> find(const std::size_t x) {
    auto it = parent.find(x);
    if (it == parent.end()) { parent[x] = {x, 1}; return {x, 1}; }
    if (it->second.first == x) return {x, 1};
    const auto [root, p] = find(it->second.first);
    parent[x] = {root, p * it->second.second};
    return parent[x];
  }
 public:
  bool constrain(const std::size_t a, const std::size_t b, const int sign) {
    const auto [ra, pa] = find(a);
    const auto [rb, pb] = find(b);
    if (ra == rb) return pa * pb == sign;
    parent[ra] = {rb, pa * pb * sign};
    return true;
  }
};

// Compare a Mathematica table with the runtime one, mapped by perm: equal magnitudes, and signs consistent with one
// sign per combination (Gauge). valid(i, j): both combinations have an ancestor with non-negative spin and the
// coupling is allowed (other entries of the Mathematica tables are never used: the corresponding blocks are empty).
template<typename Valid>
void compare(const std::string &what, const Values &math, const Values &runtime, const std::vector<std::size_t> &perm, Gauge &gauge,
             Valid valid) {
  std::set<Key> math_keys;
  for (const auto &[k, x] : math) {
    const Key r{perm[k.first], perm[k.second]};
    if (!valid(r.first, r.second) || !std::isfinite(x) || std::abs(x) < 1e-12) continue;
    math_keys.insert(r);
    const auto it = runtime.find(r);
    const double y = it == runtime.end() ? 0.0 : it->second;
    EXPECT_NEAR(std::abs(x), std::abs(y), 1e-10) << what << " entry " << k.first << "," << k.second << " math " << x << " runtime " << y;
    if (std::abs(y) > 1e-12) EXPECT_TRUE(gauge.constrain(k.first, k.second, x * y > 0 ? 1 : -1)) << what << ": inconsistent sign of entry " << k.first << "," << k.second;
  }
  for (const auto &[k, y] : runtime)
    if (std::abs(y) > 1e-10 && valid(k.first, k.second))
      EXPECT_TRUE(math_keys.count(k)) << what << ": extra runtime entry " << k.first << "," << k.second << " = " << y;
}

// Evaluated Mathematica tables for spin ss (=2S+1) of the new subspace (Hamiltonian, global operators) or of the bra
// (recalculation of operators; ss1) or of the ket of <||f||> (ssp).
struct Evaluated {
  std::map<std::size_t, Values> offdiag, offdiag_mix, anomalous, isospinx; // per channel
  Values runghop, qtot, q1, q2, qdiff, iztot, ixtot, iptot, imtot;
  std::map<std::size_t, Values> spinup, spindown;                         // per channel
  Values doubletp, doubletm, triplets, tripletp, tripletm;
};

Evaluated evaluate(const Type type, const std::size_t channels, const int ss) {
  Evaluated e;
  const int ss1 = ss, ssp = ss, q1 = 0;
  static_cast<void>(q1);
  using Rows = std::vector<std::tuple<std::size_t, std::size_t, Invar, Invar, double>>;
  using FRows = std::vector<std::tuple<std::size_t, std::size_t, double>>;
  const auto rows = [](const Rows &r) { Values v; for (const auto &[i, j, a, b, x] : r) v[{i, j}] += x; return v; };
  const auto frows = [](const FRows &r) { Values v; for (const auto &[i, j, x] : r) v[{i, j}] += x; return v; };
  std::map<std::size_t, Values> ixtot; // ISOSPINX of the global operator Ixtot, per channel
  auto *isospinx = &e.isospinx;
#define OFFDIAG(i, j, ch, f) e.offdiag[ch][{i, j}] += (f)
#define OFFDIAG_MIX(i, j, ch, f) e.offdiag_mix[ch][{i, j}] += (f)
#define ANOMALOUS(i, j, ch, f) e.anomalous[ch][{i, j}] += (f)
#define ISOSPINX(i, j, ch, f) (*isospinx)[ch][{i, j}] += (f)
#define RUNGHOP(i, j, f) e.runghop[{i, j}] += (f)
#define QTOT(i, j, ch, f) e.qtot[{i, j}] += (f)
#define CHARGE(i, j, ch, f) e.qtot[{i, j}] += (f)
#define Q1(i, j, ch, f) e.q1[{i, j}] += (f)
#define Q2(i, j, ch, f) e.q2[{i, j}] += (f)
#define QDIFF(i, j, ch, f) e.qdiff[{i, j}] += (f)
#define ISOSPINZ(i, j, ch, f) e.iztot[{i, j}] += (f)
#define ISOSPINP(i, j, ch, f) e.iptot[{i, j}] += (f)
#define ISOSPINM(i, j, ch, f) e.imtot[{i, j}] += (f)
  if (type == Type::QS) {
    switch (channels) {
    case 1:
#include "qs/qs-1ch-offdiag.dat"
      e.spinup[0] = frows(FRows{
#include "qs/qs-1ch-spinupa.dat"
      });
      e.spindown[0] = frows(FRows{
#include "qs/qs-1ch-spindowna.dat"
      });
      e.doubletp = rows(Rows{
#include "qs/qs-1ch-doubletp.dat"
      });
      e.doubletm = rows(Rows{
#include "qs/qs-1ch-doubletm.dat"
      });
      e.triplets = rows(Rows{
#include "qs/qs-1ch-triplets.dat"
      });
      e.tripletp = rows(Rows{
#include "qs/qs-1ch-tripletp.dat"
      });
      e.tripletm = rows(Rows{
#include "qs/qs-1ch-tripletm.dat"
      });
      break;
    case 2:
#include "qs/qs-2ch-offdiag.dat"
#include "qs/qs-2ch-offdiag-mix.dat"
#include "qs/qs-2ch-runghop.dat"
#include "qs/qs-2ch-qtot.dat"
#include "qs/qs-2ch-q1.dat"
#include "qs/qs-2ch-q2.dat"
#include "qs/qs-2ch-qdiff.dat"
      e.spinup[0] = frows(FRows{
#include "qs/qs-2ch-spinupa.dat"
      });
      e.spindown[0] = frows(FRows{
#include "qs/qs-2ch-spindowna.dat"
      });
      e.spinup[1] = frows(FRows{
#include "qs/qs-2ch-spinupb.dat"
      });
      e.spindown[1] = frows(FRows{
#include "qs/qs-2ch-spindownb.dat"
      });
      e.doubletp = rows(Rows{
#include "qs/qs-2ch-doubletp.dat"
      });
      e.doubletm = rows(Rows{
#include "qs/qs-2ch-doubletm.dat"
      });
      e.triplets = rows(Rows{
#include "qs/qs-2ch-triplets.dat"
      });
      e.tripletp = rows(Rows{
#include "qs/qs-2ch-tripletp.dat"
      });
      e.tripletm = rows(Rows{
#include "qs/qs-2ch-tripletm.dat"
      });
      break;
    }
  } else {
    switch (channels) {
    case 1:
#include "spsu2/spsu2-1ch-offdiag.dat"
#include "spsu2/spsu2-1ch-anomalous.dat"
#include "spsu2/spsu2-1ch-isospinx.dat"
#include "spsu2/spsu2-1ch-Qtot.dat"
#include "spsu2/spsu2-1ch-Iztot.dat"
#include "spsu2/spsu2-1ch-Iptot.dat"
#include "spsu2/spsu2-1ch-Imtot.dat"
      isospinx = &ixtot;
#include "spsu2/spsu2-1ch-Ixtot.dat"
      e.spinup[0] = frows(FRows{
#include "spsu2/spsu2-1ch-spinupa.dat"
      });
      e.spindown[0] = frows(FRows{
#include "spsu2/spsu2-1ch-spindowna.dat"
      });
      e.doubletp = rows(Rows{
#include "spsu2/spsu2-1ch-doubletp.dat"
      });
      e.doubletm = rows(Rows{
#include "spsu2/spsu2-1ch-doubletm.dat"
      });
      e.triplets = rows(Rows{
#include "spsu2/spsu2-1ch-triplets.dat"
      });
      e.tripletp = rows(Rows{
#include "spsu2/spsu2-1ch-tripletp.dat"
      });
      e.tripletm = rows(Rows{
#include "spsu2/spsu2-1ch-tripletm.dat"
      });
      break;
    case 2:
#include "spsu2/spsu2-2ch-offdiag.dat"
#include "spsu2/spsu2-2ch-anomalous.dat"
#include "spsu2/spsu2-2ch-isospinx.dat"
#include "spsu2/spsu2-2ch-Qtot.dat"
#include "spsu2/spsu2-2ch-Iztot.dat"
#include "spsu2/spsu2-2ch-Iptot.dat"
#include "spsu2/spsu2-2ch-Imtot.dat"
#include "spsu2/spsu2-2ch-q1.dat"
#include "spsu2/spsu2-2ch-q2.dat"
#include "spsu2/spsu2-2ch-qdiff.dat"
      isospinx = &ixtot;
#include "spsu2/spsu2-2ch-Ixtot.dat"
      e.spinup[0] = frows(FRows{
#include "spsu2/spsu2-2ch-spinupa.dat"
      });
      e.spindown[0] = frows(FRows{
#include "spsu2/spsu2-2ch-spindowna.dat"
      });
      e.spinup[1] = frows(FRows{
#include "spsu2/spsu2-2ch-spinupb.dat"
      });
      e.spindown[1] = frows(FRows{
#include "spsu2/spsu2-2ch-spindownb.dat"
      });
      e.doubletp = rows(Rows{
#include "spsu2/spsu2-2ch-doubletp.dat"
      });
      e.doubletm = rows(Rows{
#include "spsu2/spsu2-2ch-doubletm.dat"
      });
      e.triplets = rows(Rows{
#include "spsu2/spsu2-2ch-triplets.dat"
      });
      e.tripletp = rows(Rows{
#include "spsu2/spsu2-2ch-tripletp.dat"
      });
      e.tripletm = rows(Rows{
#include "spsu2/spsu2-2ch-tripletm.dat"
      });
      break;
    }
  }
#undef OFFDIAG
#undef OFFDIAG_MIX
#undef ANOMALOUS
#undef ISOSPINX
#undef RUNGHOP
#undef QTOT
#undef CHARGE
#undef Q1
#undef Q2
#undef QDIFF
#undef ISOSPINZ
#undef ISOSPINP
#undef ISOSPINM
  for (const auto &[ch, v] : ixtot)
    for (const auto &[k, x] : v) e.ixtot[k] += x;
  static_cast<void>(ss1);
  static_cast<void>(ssp);
  return e;
}

void check_channels(const Type type, const std::size_t channels) {
  const SU2Shell::Shell shell(channels, type == Type::QS);
  const auto t = math_tables(type, channels);
  const auto perm = match(t, shell);
  ASSERT_FALSE(::testing::Test::HasFailure());
  for (std::size_t i = 1; i <= shell.size(); ++i)
    for (std::size_t ch = 0; ch < channels; ++ch)
      EXPECT_EQ(shell.electrons(perm[i], ch), t.diag.count({i, ch}) ? t.diag.at({i, ch}) : 0) << "DIAG " << i << " " << ch;
  using namespace AbelianShell;
  Gauge gauge; // the phases of the multiplets are the same in all tables
  for (int ss = 1; ss <= 9; ++ss) {
    SCOPED_TRACE("SS=" + std::to_string(ss));
    const int twoS = ss - 1;
    const auto e = evaluate(type, channels, ss);
    // valid combinations for the spin twoS1/2 of the bra and twoSp/2 of the ket
    // twok: rank of the operator (0: scalar, 1: f, 2: triplet) that couples the new subspaces of spins twoS1/2, twoSp/2;
    // anc: the operator also couples the ancestors (recalculation of an operator of the previous sites)
    const auto ok = [&shell](const int twoS1, const int twoSp, const int twok = 0, const bool anc = false) {
      return [&shell, twoS1, twoSp, twok, anc](const std::size_t i, const std::size_t j) {
        const auto tri = [](const int a, const int b, const int c) { return c >= std::abs(a - b) && c <= a + b && (a + b + c) % 2 == 0; };
        const int ta = twoS1 + shell.td(i), tb = twoSp + shell.td(j);
        return twoS1 >= 0 && twoSp >= 0 && ta >= 0 && tb >= 0 && tri(twoS1, twoSp, twok) && (!anc || tri(ta, tb, twok));
      };
    };
    for (std::size_t ch = 0; ch < channels; ++ch) {
      if (e.offdiag.count(ch)) compare("offdiag", e.offdiag.at(ch), to_values(shell.hop(ch, twoS)), perm, gauge, ok(twoS, twoS));
      if (e.spinup.count(ch)) compare("spinup", e.spinup.at(ch), to_values(shell.recalc_f(ch, twoS, +1)), perm, gauge, ok(twoS + 1, twoS, 1));
      if (e.spindown.count(ch)) compare("spindown", e.spindown.at(ch), to_values(shell.recalc_f(ch, twoS, -1)), perm, gauge, ok(twoS - 1, twoS, 1));
      if (e.offdiag_mix.count(ch)) compare("offdiag_mix", e.offdiag_mix.at(ch), to_values(shell.hop(1 - ch, twoS)), perm, gauge, ok(twoS, twoS));
    }
    compare("doubletp", e.doubletp, to_values(shell.recalc_tensor(1, twoS, twoS + 1, true)), perm, gauge, ok(twoS, twoS + 1, 1, true));
    compare("doubletm", e.doubletm, to_values(shell.recalc_tensor(1, twoS, twoS - 1, true)), perm, gauge, ok(twoS, twoS - 1, 1, true));
    compare("triplets", e.triplets, to_values(shell.recalc_tensor(2, twoS, twoS, false)), perm, gauge, ok(twoS, twoS, 2, true));
    compare("tripletp", e.tripletp, to_values(shell.recalc_tensor(2, twoS, twoS + 2, false)), perm, gauge, ok(twoS, twoS + 2, 2, true));
    compare("tripletm", e.tripletm, to_values(shell.recalc_tensor(2, twoS, twoS - 2, false)), perm, gauge, ok(twoS, twoS - 2, 2, true));
    for (std::size_t ch = 0; ch < channels; ++ch) {
      if (e.anomalous.count(ch)) compare("anomalous", e.anomalous.at(ch), to_values(shell.anomalous(ch, twoS)), perm, gauge, ok(twoS, twoS));
      if (e.isospinx.count(ch)) { // Hamiltonian: upper triangle only
        std::vector<AbelianShell::Entry<double>> upper;
        for (const auto &x : shell.site_scalar(isospinx(ch)))
          if (x.i < x.j) upper.push_back(x);
        compare("isospinx", e.isospinx.at(ch), to_values(upper), perm, gauge, ok(twoS, twoS));
      }
    }
    if (type == Type::SPSU2) {
      Operator qtot, iz, ix, ip, im;
      for (std::size_t ch = 0; ch < channels; ++ch) {
        qtot = qtot + charge(ch);
        iz = iz + isospinz(ch);
        ix = ix + isospinx(ch);
        ip = ip + isospinplus(ch);
        im = im + isospinminus(ch);
      }
      compare("Qtot", e.qtot, to_values(shell.site_scalar(qtot)), perm, gauge, ok(twoS, twoS));
      compare("Iztot", e.iztot, to_values(shell.site_scalar(iz)), perm, gauge, ok(twoS, twoS));
      compare("Ixtot", e.ixtot, to_values(shell.site_scalar(ix)), perm, gauge, ok(twoS, twoS));
      compare("Iptot", e.iptot, to_values(shell.site_scalar(ip)), perm, gauge, ok(twoS, twoS));
      compare("Imtot", e.imtot, to_values(shell.site_scalar(im)), perm, gauge, ok(twoS, twoS));
    }
    if (channels == 2) {
      if (type == Type::QS) {
        compare("runghop", e.runghop, to_values(shell.site_scalar(hop(0, 1))), perm, gauge, ok(twoS, twoS));
        compare("qtot", e.qtot, to_values(shell.site_scalar(charge(0) + charge(1))), perm, gauge, ok(twoS, twoS));
      }
      compare("q1", e.q1, to_values(shell.site_scalar(number(0))), perm, gauge, ok(twoS, twoS));
      compare("q2", e.q2, to_values(shell.site_scalar(number(1))), perm, gauge, ok(twoS, twoS));
      compare("qdiff", e.qdiff, to_values(shell.site_scalar(number(1) + (-1.0) * number(0))), perm, gauge, ok(twoS, twoS));
    }
  }
}

} // namespace

TEST(SU2Shell, ClebschGordan) {
  // <1/2 1/2; 1/2 -1/2 | 0 0> = 1/sqrt(2), <1 0; 1 0 | 0 0> = -1/sqrt(3), <1 1; 1/2 -1/2 | 1/2 1/2> = sqrt(2/3)
  EXPECT_NEAR(SU2Shell::clebsch_gordan(1, 1, 1, -1, 0, 0), 1 / std::sqrt(2.0), 1e-14);
  EXPECT_NEAR(SU2Shell::clebsch_gordan(2, 0, 2, 0, 0, 0), -1 / std::sqrt(3.0), 1e-14);
  EXPECT_NEAR(SU2Shell::clebsch_gordan(2, 2, 1, -1, 1, 1), std::sqrt(2.0 / 3.0), 1e-14);
  EXPECT_EQ(SU2Shell::clebsch_gordan(2, 2, 1, -1, 3, 3), 0.0);
}

TEST(SU2Shell, OneChannel) { check_channels(Type::QS, 1); }
TEST(SU2Shell, TwoChannels) { check_channels(Type::QS, 2); }
TEST(SU2Shell, SPSU2OneChannel) { check_channels(Type::SPSU2, 1); }
TEST(SU2Shell, SPSU2TwoChannels) { check_channels(Type::SPSU2, 2); }

// Three and four channels: same combinations (In, QN) and occupations of the added sites as the Mathematica tables.
void check_signatures(const Type type, const std::size_t channels) {
  const SU2Shell::Shell shell(channels, type == Type::QS);
  const auto t = math_tables(type, channels);
  std::multiset<Signature> math, runtime;
  for (std::size_t i = 1; i <= shell.size(); ++i) {
    math.insert(math_signature(t, i));
    runtime.insert(runtime_signature(shell, i));
  }
  EXPECT_EQ(math, runtime) << channels << " channels";
}

TEST(SU2Shell, ThreeAndFourChannels) {
  for (const std::size_t channels : {3, 4}) check_signatures(Type::QS, channels);
  check_signatures(Type::SPSU2, 3);
}
