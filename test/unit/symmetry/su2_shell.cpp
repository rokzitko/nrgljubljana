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
#include <numeric>
#include <array>
#include <algorithm>
#include <set>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include <fmt/format.h>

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
             Valid valid, std::vector<std::string> &errors) {
  std::set<Key> math_keys;
  for (const auto &[k, x] : math) {
    const Key r{perm[k.first], perm[k.second]};
    if (!valid(r.first, r.second) || !std::isfinite(x) || std::abs(x) < 1e-12) continue;
    math_keys.insert(r);
    const auto it = runtime.find(r);
    const double y = it == runtime.end() ? 0.0 : it->second;
    if (std::abs(std::abs(x) - std::abs(y)) > 1e-10)
      errors.push_back(fmt::format("{} entry {},{}: math {} runtime {}", what, k.first, k.second, x, y));
    else if (std::abs(y) > 1e-12 && !gauge.constrain(k.first, k.second, x * y > 0 ? 1 : -1))
      errors.push_back(fmt::format("{}: inconsistent sign of entry {},{}", what, k.first, k.second));
  }
  for (const auto &[k, y] : runtime)
    if (std::abs(y) > 1e-10 && valid(k.first, k.second) && !math_keys.count(k))
      errors.push_back(fmt::format("{}: extra runtime entry {},{} = {}", what, k.first, k.second, y));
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
  std::vector<std::string> errors;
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
      if (e.offdiag.count(ch)) compare("offdiag", e.offdiag.at(ch), to_values(shell.hop(ch, twoS)), perm, gauge, ok(twoS, twoS), errors);
      if (e.spinup.count(ch)) compare("spinup", e.spinup.at(ch), to_values(shell.recalc_f(ch, twoS, +1)), perm, gauge, ok(twoS + 1, twoS, 1), errors);
      if (e.spindown.count(ch)) compare("spindown", e.spindown.at(ch), to_values(shell.recalc_f(ch, twoS, -1)), perm, gauge, ok(twoS - 1, twoS, 1), errors);
      if (e.offdiag_mix.count(ch)) compare("offdiag_mix", e.offdiag_mix.at(ch), to_values(shell.hop(1 - ch, twoS)), perm, gauge, ok(twoS, twoS), errors);
    }
    compare("doubletp", e.doubletp, to_values(shell.recalc_tensor(1, twoS, twoS + 1, true)), perm, gauge, ok(twoS, twoS + 1, 1, true), errors);
    compare("doubletm", e.doubletm, to_values(shell.recalc_tensor(1, twoS, twoS - 1, true)), perm, gauge, ok(twoS, twoS - 1, 1, true), errors);
    compare("triplets", e.triplets, to_values(shell.recalc_tensor(2, twoS, twoS, false)), perm, gauge, ok(twoS, twoS, 2, true), errors);
    compare("tripletp", e.tripletp, to_values(shell.recalc_tensor(2, twoS, twoS + 2, false)), perm, gauge, ok(twoS, twoS + 2, 2, true), errors);
    compare("tripletm", e.tripletm, to_values(shell.recalc_tensor(2, twoS, twoS - 2, false)), perm, gauge, ok(twoS, twoS - 2, 2, true), errors);
    for (std::size_t ch = 0; ch < channels; ++ch) {
      if (e.anomalous.count(ch)) compare("anomalous", e.anomalous.at(ch), to_values(shell.anomalous(ch, twoS)), perm, gauge, ok(twoS, twoS), errors);
      if (e.isospinx.count(ch)) { // Hamiltonian: upper triangle only
        std::vector<AbelianShell::Entry<double>> upper;
        for (const auto &x : shell.site_scalar(isospinx(ch)))
          if (x.i < x.j) upper.push_back(x);
        compare("isospinx", e.isospinx.at(ch), to_values(upper), perm, gauge, ok(twoS, twoS), errors);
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
      compare("Qtot", e.qtot, to_values(shell.site_scalar(qtot)), perm, gauge, ok(twoS, twoS), errors);
      compare("Iztot", e.iztot, to_values(shell.site_scalar(iz)), perm, gauge, ok(twoS, twoS), errors);
      compare("Ixtot", e.ixtot, to_values(shell.site_scalar(ix)), perm, gauge, ok(twoS, twoS), errors);
      compare("Iptot", e.iptot, to_values(shell.site_scalar(ip)), perm, gauge, ok(twoS, twoS), errors);
      compare("Imtot", e.imtot, to_values(shell.site_scalar(im)), perm, gauge, ok(twoS, twoS), errors);
    }
    if (channels == 2) {
      if (type == Type::QS) {
        compare("runghop", e.runghop, to_values(shell.site_scalar(hop(0, 1))), perm, gauge, ok(twoS, twoS), errors);
        compare("qtot", e.qtot, to_values(shell.site_scalar(charge(0) + charge(1))), perm, gauge, ok(twoS, twoS), errors);
      }
      compare("q1", e.q1, to_values(shell.site_scalar(number(0))), perm, gauge, ok(twoS, twoS), errors);
      compare("q2", e.q2, to_values(shell.site_scalar(number(1))), perm, gauge, ok(twoS, twoS), errors);
      compare("qdiff", e.qdiff, to_values(shell.site_scalar(number(1) + (-1.0) * number(0))), perm, gauge, ok(twoS, twoS), errors);
    }
  }
  for (const auto &e : errors) ADD_FAILURE() << e;
}

// ISO, ISO2: SU(2) isospin x SU(2) spin. The tables depend on the parity of the site index NN; they are compared for
// NN = 0 and 1 with the shells of the corresponding parity of the added sites. The Mathematica tables have no
// occupations; their multiplets are the runs of consecutive combinations with the same QN, and multiplets with equal
// QN are matched by trying all assignments.

enum class Iso { ISO, ISO2, ISOSZ };

struct IsoMath {
  std::vector<Invar> In, QN;
};

IsoMath iso_math(const Iso kind, const std::size_t channels) {
  IsoMath t{std::vector<Invar>((std::size_t{1} << (2 * channels)) + 1), {}};
  t.QN = t.In;
  auto &In = t.In;
  auto &QN = t.QN;
  if (kind == Iso::ISO) {
    switch (channels) {
    case 1:
#include "iso/iso-1ch-In2.dat"
#include "iso/iso-1ch-QN.dat"
      break;
    case 2:
#include "iso/iso-2ch-In2.dat"
#include "iso/iso-2ch-QN.dat"
      break;
    case 3:
#include "iso/iso-3ch-In2.dat"
#include "iso/iso-3ch-QN.dat"
      break;
    }
  } else if (kind == Iso::ISO2) {
    switch (channels) {
    case 1:
#include "iso2/iso2-1ch-In2.dat"
#include "iso2/iso2-1ch-QN.dat"
      break;
    case 2:
#include "iso2/iso2-2ch-In2.dat"
#include "iso2/iso2-2ch-QN.dat"
      break;
    }
  } else {
    switch (channels) {
    case 1:
#include "isosz/isosz-1ch-In2.dat"
#include "isosz/isosz-1ch-QN.dat"
      break;
    case 2:
#include "isosz/isosz-2ch-In2.dat"
#include "isosz/isosz-2ch-QN.dat"
      break;
    }
  }
  return t;
}

struct IsoEvaluated {
  std::map<std::size_t, Values> offdiag;               // per channel
  std::map<std::size_t, std::array<Values, 4>> f;      // per channel: I1 = Ip + (+1,+1), (+1,-1), (-1,+1), (-1,-1)
  std::array<Values, 4> doublet;                       // Ip = I1 + (+1,+1), (+1,-1), (-1,+1), (-1,-1)
  std::array<Values, 3> triplet;                       // Ip = I1 + (0,0), (0,+2), (0,-2)
  Values spinz;                                        // global operator SZtot (ISOSZ)
  bool recalc = false;                                 // doublet and triplet tables available
};

IsoEvaluated iso_evaluate(const Iso kind, const std::size_t channels, const int ii, const int ss, const int NN) {
  IsoEvaluated e;
  const bool iso2 = kind == Iso::ISO2;
  const int ii1 = ii, ss1 = ss, iip = ii, ssp = ss, ssz1 = ss, sszp = ss; // ss: SS or SSZ
  using Rows = std::vector<std::tuple<std::size_t, std::size_t, Invar, Invar, double>>;
  using FRows = std::vector<std::tuple<std::size_t, std::size_t, double>>;
  const auto rows = [](const Rows &r) { Values v; for (const auto &[i, j, a, b, x] : r) v[{i, j}] += x; return v; };
  const auto frows = [](const FRows &r) { Values v; for (const auto &[i, j, x] : r) v[{i, j}] += x; return v; };
#define OFFDIAG(i, j, ch, f) e.offdiag[ch][{i, j}] += (f)
#define SPINZ(i, j, ch, f) e.spinz[{i, j}] += (f)
  if (kind == Iso::ISO && channels == 1) {
#include "iso/iso-1ch-offdiag.dat"
    e.f[0] = {frows(FRows{
#include "iso/iso-1ch-spinup-isoupa.dat"
              }), frows(FRows{
#include "iso/iso-1ch-spindown-isoupa.dat"
              }), frows(FRows{
#include "iso/iso-1ch-spinup-isodowna.dat"
              }), frows(FRows{
#include "iso/iso-1ch-spindown-isodowna.dat"
              })};
    e.doublet = {rows(Rows{
#include "iso/iso-1ch-doubletpp.dat"
                 }), rows(Rows{
#include "iso/iso-1ch-doubletpm.dat"
                 }), rows(Rows{
#include "iso/iso-1ch-doubletmp.dat"
                 }), rows(Rows{
#include "iso/iso-1ch-doubletmm.dat"
                 })};
    e.triplet = {rows(Rows{
#include "iso/iso-1ch-triplets.dat"
                 }), rows(Rows{
#include "iso/iso-1ch-tripletp.dat"
                 }), rows(Rows{
#include "iso/iso-1ch-tripletm.dat"
                 })};
    e.recalc = true;
  } else if (kind == Iso::ISO && channels == 2) {
#include "iso/iso-2ch-offdiag.dat"
    e.f[0] = {frows(FRows{
#include "iso/iso-2ch-spinup-isoupa.dat"
              }), frows(FRows{
#include "iso/iso-2ch-spindown-isoupa.dat"
              }), frows(FRows{
#include "iso/iso-2ch-spinup-isodowna.dat"
              }), frows(FRows{
#include "iso/iso-2ch-spindown-isodowna.dat"
              })};
    e.f[1] = {frows(FRows{
#include "iso/iso-2ch-spinup-isoupb.dat"
              }), frows(FRows{
#include "iso/iso-2ch-spindown-isoupb.dat"
              }), frows(FRows{
#include "iso/iso-2ch-spinup-isodownb.dat"
              }), frows(FRows{
#include "iso/iso-2ch-spindown-isodownb.dat"
              })};
    e.doublet = {rows(Rows{
#include "iso/iso-2ch-doubletpp.dat"
                 }), rows(Rows{
#include "iso/iso-2ch-doubletpm.dat"
                 }), rows(Rows{
#include "iso/iso-2ch-doubletmp.dat"
                 }), rows(Rows{
#include "iso/iso-2ch-doubletmm.dat"
                 })};
    e.triplet = {rows(Rows{
#include "iso/iso-2ch-triplets.dat"
                 }), rows(Rows{
#include "iso/iso-2ch-tripletp.dat"
                 }), rows(Rows{
#include "iso/iso-2ch-tripletm.dat"
                 })};
    e.recalc = true;
  } else if (kind == Iso::ISO2 && channels == 1) {
#include "iso2/iso2-1ch-offdiag.dat"
    e.f[0] = {frows(FRows{
#include "iso2/iso2-1ch-spinup-isoupa.dat"
              }), frows(FRows{
#include "iso2/iso2-1ch-spindown-isoupa.dat"
              }), frows(FRows{
#include "iso2/iso2-1ch-spinup-isodowna.dat"
              }), frows(FRows{
#include "iso2/iso2-1ch-spindown-isodowna.dat"
              })};
    e.doublet = {rows(Rows{
#include "iso2/iso2-1ch-doubletpp.dat"
                 }), rows(Rows{
#include "iso2/iso2-1ch-doubletpm.dat"
                 }), rows(Rows{
#include "iso2/iso2-1ch-doubletmp.dat"
                 }), rows(Rows{
#include "iso2/iso2-1ch-doubletmm.dat"
                 })};
    e.triplet = {rows(Rows{
#include "iso2/iso2-1ch-triplets.dat"
                 }), rows(Rows{
#include "iso2/iso2-1ch-tripletp.dat"
                 }), rows(Rows{
#include "iso2/iso2-1ch-tripletm.dat"
                 })};
    e.recalc = true;
  } else if (kind == Iso::ISO2 && channels == 2) {
#include "iso2/iso2-2ch-offdiag.dat"
    e.f[0] = {frows(FRows{
#include "iso2/iso2-2ch-spinup-isoupa.dat"
              }), frows(FRows{
#include "iso2/iso2-2ch-spindown-isoupa.dat"
              }), frows(FRows{
#include "iso2/iso2-2ch-spinup-isodowna.dat"
              }), frows(FRows{
#include "iso2/iso2-2ch-spindown-isodowna.dat"
              })};
    e.f[1] = {frows(FRows{
#include "iso2/iso2-2ch-spinup-isoupb.dat"
              }), frows(FRows{
#include "iso2/iso2-2ch-spindown-isoupb.dat"
              }), frows(FRows{
#include "iso2/iso2-2ch-spinup-isodownb.dat"
              }), frows(FRows{
#include "iso2/iso2-2ch-spindown-isodownb.dat"
              })};
    e.doublet = {rows(Rows{
#include "iso2/iso2-2ch-doubletpp.dat"
                 }), rows(Rows{
#include "iso2/iso2-2ch-doubletpm.dat"
                 }), rows(Rows{
#include "iso2/iso2-2ch-doubletmp.dat"
                 }), rows(Rows{
#include "iso2/iso2-2ch-doubletmm.dat"
                 })};
    e.triplet = {rows(Rows{
#include "iso2/iso2-2ch-triplets.dat"
                 }), rows(Rows{
#include "iso2/iso2-2ch-tripletp.dat"
                 }), rows(Rows{
#include "iso2/iso2-2ch-tripletm.dat"
                 })};
    e.recalc = true;
  } else if (kind == Iso::ISOSZ && channels == 1) {
#include "isosz/isosz-1ch-offdiag.dat"
#include "isosz/isosz-1ch-spinz.dat"
    e.f[0] = {frows(FRows{
#include "isosz/isosz-1ch-spinup-isoupa.dat"
              }), frows(FRows{
#include "isosz/isosz-1ch-spindown-isoupa.dat"
              }), frows(FRows{
#include "isosz/isosz-1ch-spinup-isodowna.dat"
              }), frows(FRows{
#include "isosz/isosz-1ch-spindown-isodowna.dat"
              })};
    e.doublet = {rows(Rows{
#include "isosz/isosz-1ch-doubletpp.dat"
                 }), rows(Rows{
#include "isosz/isosz-1ch-doubletpm.dat"
                 }), rows(Rows{
#include "isosz/isosz-1ch-doubletmp.dat"
                 }), rows(Rows{
#include "isosz/isosz-1ch-doubletmm.dat"
                 })};
    e.triplet = {rows(Rows{
#include "isosz/isosz-1ch-triplets.dat"
                 }), rows(Rows{
#include "isosz/isosz-1ch-tripletp.dat"
                 }), rows(Rows{
#include "isosz/isosz-1ch-tripletm.dat"
                 })};
    e.recalc = true;
  } else if (kind == Iso::ISOSZ && channels == 2) {
#include "isosz/isosz-2ch-offdiag.dat"
#include "isosz/isosz-2ch-spinz.dat"
    e.f[0] = {frows(FRows{
#include "isosz/isosz-2ch-spinup-isoupa.dat"
              }), frows(FRows{
#include "isosz/isosz-2ch-spindown-isoupa.dat"
              }), frows(FRows{
#include "isosz/isosz-2ch-spinup-isodowna.dat"
              }), frows(FRows{
#include "isosz/isosz-2ch-spindown-isodowna.dat"
              })};
    e.f[1] = {frows(FRows{
#include "isosz/isosz-2ch-spinup-isoupb.dat"
              }), frows(FRows{
#include "isosz/isosz-2ch-spindown-isoupb.dat"
              }), frows(FRows{
#include "isosz/isosz-2ch-spinup-isodownb.dat"
              }), frows(FRows{
#include "isosz/isosz-2ch-spindown-isodownb.dat"
              })};
    e.doublet = {rows(Rows{
#include "isosz/isosz-2ch-doubletpp.dat"
                 }), rows(Rows{
#include "isosz/isosz-2ch-doubletpm.dat"
                 }), rows(Rows{
#include "isosz/isosz-2ch-doubletmp.dat"
                 }), rows(Rows{
#include "isosz/isosz-2ch-doubletmm.dat"
                 })};
    e.triplet = {rows(Rows{
#include "isosz/isosz-2ch-triplets.dat"
                 }), rows(Rows{
#include "isosz/isosz-2ch-tripletp.dat"
                 }), rows(Rows{
#include "isosz/isosz-2ch-tripletm.dat"
                 })};
    e.recalc = true;
  }
#undef OFFDIAG
#undef SPINZ
  static_cast<void>(iso2); static_cast<void>(ssz1); static_cast<void>(sszp);
  static_cast<void>(ii1); static_cast<void>(ss1); static_cast<void>(iip); static_cast<void>(ssp); static_cast<void>(NN);
  return e;
}

// Compare all tables for the assignment perm (Mathematica combination -> runtime combination); returns the errors.
std::vector<std::string> iso_compare(const Iso kind, const std::size_t channels, const std::array<SU2Shell::Shell, 2> &shells,
                                     const std::vector<std::size_t> &perm) {
  const bool iso2 = kind == Iso::ISO2;
  using SU2Shell::Qn;
  std::vector<std::string> errors;
  constexpr std::array<Qn, 4> dshift{Qn{1, 1}, Qn{1, -1}, Qn{-1, 1}, Qn{-1, -1}};
  constexpr std::array<Qn, 3> tshift{Qn{0, 0}, Qn{0, 2}, Qn{0, -2}};
  const auto add = [](const Qn &a, const Qn &b) { return Qn{a[0] + b[0], a[1] + b[1]}; };
  for (const int NN : {0, 1}) {
    const std::size_t p = std::size_t(NN + 1) % 2;
    const auto &shell = shells[p];
    Gauge gauge; // the phases of the multiplets of the shell of parity p
    // valid combinations: bra and ket (iso)spins J1, Jp, rank k of the operator; anc: the operator also couples the
    // ancestors (recalculation of an operator of the previous sites)
    const auto ok = [&shell](const Qn J1, const Qn Jp, const Qn k, const bool anc) {
      return [&shell, J1, Jp, k, anc](const std::size_t i, const std::size_t j) {
        const auto tri = [](const int a, const int b, const int c) { return c >= std::abs(a - b) && c <= a + b && (a + b + c) % 2 == 0; };
        for (std::size_t g = 0; g < shell.groups(); ++g) { // SU(2) factors (U(1): charge conservation is automatic)
          const int ta = J1[g] + shell.tds(i)[g], tb = Jp[g] + shell.tds(j)[g];
          if (J1[g] < 0 || Jp[g] < 0 || ta < 0 || tb < 0 || !tri(J1[g], Jp[g], k[g]) || (anc && !tri(ta, tb, k[g]))) return false;
          // the ancestor and the multiplet of the added sites couple to the new subspace
          if (!tri(ta, shell.multiplet(i).twoj[g], J1[g]) || !tri(tb, shell.multiplet(j).twoj[g], Jp[g])) return false;
        }
        return true;
      };
    };
    for (int ii = 1; ii <= 6; ++ii)
      for (int ss = (kind == Iso::ISOSZ ? -5 : 1); ss <= 6; ++ss) {
        const Qn J{ii - 1, kind == Iso::ISOSZ ? ss : ss - 1};
        const auto e = iso_evaluate(kind, channels, ii, ss, NN);
        const std::string where = fmt::format(" (NN={} II={} SS={})", NN, ii, ss);
        for (std::size_t ch = 0; ch < channels; ++ch) {
          // Hamiltonian: the Mathematica table has the upper triangle in its numbering
          Values hop;
          for (const auto &[i, j, x] : SU2Shell::ISO::hop(shell, ch, p, iso2, J, false)) hop[{i, j}] = x;
          compare("offdiag" + where, e.offdiag.count(ch) ? e.offdiag.at(ch) : Values{}, hop, perm, gauge,
                  [&](const std::size_t i, const std::size_t j) {
                    std::size_t mi = 0, mj = 0;
                    for (std::size_t k = 1; k < perm.size(); ++k) {
                      if (perm[k] == i) mi = k;
                      if (perm[k] == j) mj = k;
                    }
                    return mi < mj && ok(J, J, Qn{0, 0}, false)(i, j);
                  }, errors);
          for (std::size_t k = 0; k < 4; ++k)
            compare("f" + std::to_string(k) + where, e.f.at(ch)[k], to_values(SU2Shell::ISO::recalc_f(shell, ch, p, iso2, add(J, dshift[k]), J)), perm,
                    gauge, ok(add(J, dshift[k]), J, Qn{1, 1}, false), errors);
        }
        if (kind == Iso::ISOSZ) {
          AbelianShell::Operator sz;
          for (std::size_t ch = 0; ch < channels; ++ch) sz = sz + AbelianShell::spinz(ch);
          compare("spinz" + where, e.spinz, to_values(shell.site_scalar(sz)), perm, gauge, ok(J, J, Qn{0, 0}, false), errors);
        }
        if (e.recalc) {
          for (std::size_t k = 0; k < 4; ++k)
            compare("doublet" + std::to_string(k) + where, e.doublet[k], to_values(shell.recalc_tensor(Qn{1, 1}, J, add(J, dshift[k]), true)), perm,
                    gauge, ok(J, add(J, dshift[k]), Qn{1, 1}, true), errors);
          for (std::size_t k = 0; k < 3; ++k)
            compare("triplet" + std::to_string(k) + where, e.triplet[k], to_values(shell.recalc_tensor(Qn{0, 2}, J, add(J, tshift[k]), false)), perm,
                    gauge, ok(J, add(J, tshift[k]), Qn{0, 2}, true), errors);
        }
      }
  }
  return errors;
}

void check_iso(const Iso kind, const std::size_t channels) {
  const bool iso2 = kind == Iso::ISO2;
  const auto spec = [&](const std::size_t p) { return kind == Iso::ISOSZ ? SU2Shell::ISO::spec_sz(channels, p) : SU2Shell::ISO::spec(channels, p, iso2); };
  const std::array<SU2Shell::Shell, 2> shells{SU2Shell::Shell(channels, spec(0)), SU2Shell::Shell(channels, spec(1))};
  for (std::size_t i = 1; i <= shells[0].size(); ++i)
    ASSERT_TRUE(shells[0].in(i) == shells[1].in(i) && shells[0].qn(i) == shells[1].qn(i));
  const auto t = iso_math(kind, channels);
  const auto &shell = shells[0];
  // Mathematica multiplets: runs of combinations with the same QN of length (2I+1)(2S+1), or 2I+1 for ISOSZ
  std::vector<std::vector<std::size_t>> mm;
  for (std::size_t i = 1; i <= shell.size();) {
    const std::size_t len = std::size_t(t.QN[i].getqn(0) * (kind == Iso::ISOSZ ? 1 : t.QN[i].getqn(1)));
    mm.emplace_back();
    for (std::size_t k = 0; k < len; ++k) mm.back().push_back(i + k);
    i += len;
  }
  // runtime multiplets and their combinations
  std::map<const SU2Shell::Multiplet *, std::vector<std::size_t>> rm;
  for (std::size_t i = 1; i <= shell.size(); ++i) rm[&shell.multiplet(i)].push_back(i);
  // classes of multiplets with the same QN
  std::map<std::vector<int>, std::vector<std::size_t>> mclass;    // QN -> Mathematica multiplets
  std::map<std::vector<int>, std::vector<std::vector<std::size_t>>> rclass; // QN -> runtime multiplets
  for (std::size_t k = 0; k < mm.size(); ++k) mclass[qns(t.QN[mm[k].front()])].push_back(k);
  for (const auto &[m, combs] : rm) rclass[qns(shell.qn(combs.front()))].push_back(combs);
  ASSERT_EQ(mclass.size(), rclass.size());
  std::vector<std::vector<int>> keys;
  std::map<std::vector<int>, std::vector<std::size_t>> assignment; // QN -> permutation of the runtime multiplets
  for (const auto &[q, ms] : mclass) {
    ASSERT_EQ(ms.size(), rclass[q].size()) << "number of multiplets";
    keys.push_back(q);
    assignment[q].resize(ms.size());
    std::iota(assignment[q].begin(), assignment[q].end(), std::size_t{0});
  }
  std::vector<std::string> first_errors;
  std::size_t tried = 0;
  while (true) {
    std::vector<std::size_t> perm(shell.size() + 1, 0);
    bool consistent = true;
    for (const auto &q : keys)
      for (std::size_t k = 0; k < mclass[q].size(); ++k) {
        const auto &mcombs = mm[mclass[q][k]];
        const auto &rcombs = rclass[q][assignment[q][k]];
        for (const auto mi : mcombs) {
          std::size_t found = 0;
          for (const auto ri : rcombs)
            if (shell.in(ri) == t.In[mi]) found = ri;
          if (found == 0) consistent = false;
          perm[mi] = found;
        }
      }
    ASSERT_TRUE(consistent) << "combinations of a multiplet do not match";
    const auto errors = iso_compare(kind, channels, shells, perm);
    ++tried;
    if (errors.empty()) return; // a consistent assignment
    if (first_errors.empty()) first_errors = errors;
    // next assignment
    std::size_t c = 0;
    for (; c < keys.size(); ++c)
      if (std::next_permutation(assignment[keys[c]].begin(), assignment[keys[c]].end())) break;
    if (c == keys.size()) break;
  }
  ADD_FAILURE() << "no assignment of the multiplets reproduces the Mathematica tables (" << tried << " tried); first errors:";
  for (std::size_t k = 0; k < std::min<std::size_t>(first_errors.size(), 20); ++k) ADD_FAILURE() << first_errors[k];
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

TEST(SU2Shell, ISOOneChannel) { check_iso(Iso::ISO, 1); }
TEST(SU2Shell, ISOTwoChannels) { check_iso(Iso::ISO, 2); }
TEST(SU2Shell, ISO2OneChannel) { check_iso(Iso::ISO2, 1); }
TEST(SU2Shell, ISO2TwoChannels) { check_iso(Iso::ISO2, 2); }
TEST(SU2Shell, ISOSZOneChannel) { check_iso(Iso::ISOSZ, 1); }
TEST(SU2Shell, ISOSZTwoChannels) { check_iso(Iso::ISOSZ, 2); }
// Three channels: same combinations (In, QN) as the Mathematica tables (degenerate multiplets, no unique basis).
TEST(SU2Shell, ISOThreeChannels) {
  const SU2Shell::Shell shell(3, SU2Shell::ISO::spec(3, 0, false));
  const auto t = iso_math(Iso::ISO, 3);
  std::multiset<std::pair<std::vector<int>, std::vector<int>>> math, runtime;
  for (std::size_t i = 1; i <= shell.size(); ++i) {
    math.insert({qns(t.In[i]), qns(t.QN[i])});
    runtime.insert({qns(shell.in(i)), qns(shell.qn(i))});
  }
  EXPECT_EQ(math, runtime);
}
