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

// Search for an assignment of the Mathematica multiplets (runs mm of combinations) to the runtime multiplets with the
// same key (mkey of the first combination of a Mathematica multiplet, rkey of a runtime combination: QN and, where
// available, occupations) for which compare(perm) reports no errors.
template<typename MKey, typename RKey, typename Cmp>
void search_assignment(const SU2Shell::Shell &shell, const std::vector<Invar> &mathIn, const std::vector<std::vector<std::size_t>> &mm, MKey mkey,
                       RKey rkey, Cmp compare) {
  using MultKey = decltype(mkey(std::size_t{}));
  std::map<const SU2Shell::Multiplet *, std::vector<std::size_t>> rm; // runtime multiplets and their combinations
  for (std::size_t i = 1; i <= shell.size(); ++i) rm[&shell.multiplet(i)].push_back(i);
  std::map<MultKey, std::vector<std::size_t>> mclass;              // key -> Mathematica multiplets
  std::map<MultKey, std::vector<std::vector<std::size_t>>> rclass; // key -> runtime multiplets
  for (std::size_t k = 0; k < mm.size(); ++k) mclass[mkey(mm[k].front())].push_back(k);
  for (const auto &[m, combs] : rm) rclass[rkey(combs.front())].push_back(combs);
  ASSERT_EQ(mclass.size(), rclass.size()) << "classes of multiplets";
  std::vector<MultKey> keys;
  std::map<MultKey, std::vector<std::size_t>> assignment; // key -> permutation of the runtime multiplets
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
            if (shell.in(ri) == mathIn[mi]) found = ri;
          if (found == 0) consistent = false;
          perm[mi] = found;
        }
      }
    ASSERT_TRUE(consistent) << "combinations of a multiplet do not match";
    const std::vector<std::string> errors = compare(perm);
    ++tried;
    if (errors.empty()) return; // a consistent assignment
    if (first_errors.empty()) first_errors = errors;
    std::size_t c = 0; // next assignment
    for (; c < keys.size(); ++c)
      if (std::next_permutation(assignment[keys[c]].begin(), assignment[keys[c]].end())) break;
    if (c == keys.size()) break;
  }
  ADD_FAILURE() << "no assignment of the multiplets reproduces the Mathematica tables (" << tried << " tried); first errors:";
  for (std::size_t k = 0; k < std::min<std::size_t>(first_errors.size(), 20); ++k) ADD_FAILURE() << first_errors[k];
}

// Mathematica multiplets: runs of combinations with the same QN of length len(QN)
template<typename Len>
std::vector<std::vector<std::size_t>> math_multiplets(const std::vector<Invar> &QN, const std::size_t n, Len len) {
  std::vector<std::vector<std::size_t>> mm;
  for (std::size_t i = 1; i <= n;) {
    const auto l = std::size_t(len(QN[i]));
    mm.emplace_back();
    for (std::size_t k = 0; k < l; ++k) mm.back().push_back(i + k);
    i += l;
  }
  return mm;
}

void check_iso(const Iso kind, const std::size_t channels) {
  const bool iso2 = kind == Iso::ISO2;
  const auto spec = [&](const std::size_t p) { return kind == Iso::ISOSZ ? SU2Shell::ISO::spec_sz(channels, p) : SU2Shell::ISO::spec(channels, p, iso2); };
  const std::array<SU2Shell::Shell, 2> shells{SU2Shell::Shell(channels, spec(0)), SU2Shell::Shell(channels, spec(1))};
  for (std::size_t i = 1; i <= shells[0].size(); ++i)
    ASSERT_TRUE(shells[0].in(i) == shells[1].in(i) && shells[0].qn(i) == shells[1].qn(i));
  const auto t = iso_math(kind, channels);
  const auto &shell = shells[0];
  // Mathematica multiplets: length (2I+1)(2S+1), or 2I+1 for ISOSZ
  const auto mm = math_multiplets(t.QN, shell.size(), [kind](const Invar &q) { return q.getqn(0) * (kind == Iso::ISOSZ ? 1 : q.getqn(1)); });
  search_assignment(shell, t.In, mm, [&t](const std::size_t i) { return qns(t.QN[i]); }, [&shell](const std::size_t i) { return qns(shell.qn(i)); },
                    [&](const std::vector<std::size_t> &perm) { return iso_compare(kind, channels, shells, perm); });
}

// QSLR: QS with the mirror parity P (two channels). The Mathematica tables do not depend on P; they are compared with
// the runtime tables for both parities of the new subspace. Multiplets are matched by QN and the expectation values of
// the numbers of electrons in the channels (DIAG).

SU2Shell::Shell qslr_shell(const bool charge) {
  auto spec = SU2Shell::spin_spec(2, charge);
  spec.mirror = true;
  return SU2Shell::Shell(2, spec);
}

struct QslrTables {
  std::vector<Invar> In, QN;
  std::map<std::pair<std::size_t, std::size_t>, double> diag;
};

QslrTables qslr_math(const bool charge) {
  QslrTables t{std::vector<Invar>(17), {}, {}};
  t.QN = t.In;
  auto &In = t.In;
  auto &QN = t.QN;
#define DIAG(i, ch, number) t.diag[{i, ch}] = number
  if (charge) {
#include "qslr/qslr-2ch-In2.dat"
#include "qslr/qslr-2ch-QN.dat"
#include "qslr/qslr-2ch-diag.dat"
  } else {
#include "spsu2lr/spsu2lr-2ch-In2.dat"
#include "spsu2lr/spsu2lr-2ch-QN.dat"
#include "spsu2lr/spsu2lr-2ch-diag.dat"
  }
#undef DIAG
  return t;
}

struct QslrEvaluated {
  std::map<std::size_t, Values> offdiag, anomalous, isospinx; // per channel
  std::map<std::size_t, std::array<Values, 4>> f; // per channel: I1 = (SSp+1, Pp), (SSp-1, Pp), (SSp+1, -Pp), (SSp-1, -Pp)
  std::array<Values, 2> doublet;                  // Ip = (SS1+1, P1), (SS1-1, P1)
  std::array<Values, 3> triplet;                  // Ip = (SS1, P1), (SS1+2, P1), (SS1-2, P1)
};

QslrEvaluated qslr_evaluate(const bool charge, const int ss, const int p) {
  QslrEvaluated e;
  const int ss1 = ss, ssp = ss, q1 = 0, p1 = p;
  using Rows = std::vector<std::tuple<std::size_t, std::size_t, Invar, Invar, double>>;
  using FRows = std::vector<std::tuple<std::size_t, std::size_t, double>>;
  const auto rows = [](const Rows &r) { Values v; for (const auto &[i, j, a, b, x] : r) v[{i, j}] += x; return v; };
  const auto frows = [](const FRows &r) { Values v; for (const auto &[i, j, x] : r) v[{i, j}] += x; return v; };
#define OFFDIAG(i, j, ch, f) e.offdiag[ch][{i, j}] += (f)
#define ANOMALOUS(i, j, ch, f) e.anomalous[ch][{i, j}] += (f)
#define ISOSPINX(i, j, ch, f) e.isospinx[ch][{i, j}] += (f)
  if (charge) {
#include "qslr/qslr-2ch-offdiag.dat"
  e.f[0] = {frows(FRows{
#include "qslr/qslr-2ch-spinupa.dat"
            }), frows(FRows{
#include "qslr/qslr-2ch-spindowna.dat"
            }), frows(FRows{
#include "qslr/qslr-2ch-spinupdiffa.dat"
            }), frows(FRows{
#include "qslr/qslr-2ch-spindowndiffa.dat"
            })};
  e.f[1] = {frows(FRows{
#include "qslr/qslr-2ch-spinupb.dat"
            }), frows(FRows{
#include "qslr/qslr-2ch-spindownb.dat"
            }), frows(FRows{
#include "qslr/qslr-2ch-spinupdiffb.dat"
            }), frows(FRows{
#include "qslr/qslr-2ch-spindowndiffb.dat"
            })};
  e.doublet = {rows(Rows{
#include "qslr/qslr-2ch-doubletp.dat"
               }), rows(Rows{
#include "qslr/qslr-2ch-doubletm.dat"
               })};
  e.triplet = {rows(Rows{
#include "qslr/qslr-2ch-triplets.dat"
               }), rows(Rows{
#include "qslr/qslr-2ch-tripletp.dat"
               }), rows(Rows{
#include "qslr/qslr-2ch-tripletm.dat"
               })};
  } else {
#include "spsu2lr/spsu2lr-2ch-offdiag.dat"
#include "spsu2lr/spsu2lr-2ch-anomalous.dat"
#include "spsu2lr/spsu2lr-2ch-isospinx.dat"
  e.f[0] = {frows(FRows{
#include "spsu2lr/spsu2lr-2ch-spinupa.dat"
            }), frows(FRows{
#include "spsu2lr/spsu2lr-2ch-spindowna.dat"
            }), frows(FRows{
#include "spsu2lr/spsu2lr-2ch-spinupdiffa.dat"
            }), frows(FRows{
#include "spsu2lr/spsu2lr-2ch-spindowndiffa.dat"
            })};
  e.f[1] = {frows(FRows{
#include "spsu2lr/spsu2lr-2ch-spinupb.dat"
            }), frows(FRows{
#include "spsu2lr/spsu2lr-2ch-spindownb.dat"
            }), frows(FRows{
#include "spsu2lr/spsu2lr-2ch-spinupdiffb.dat"
            }), frows(FRows{
#include "spsu2lr/spsu2lr-2ch-spindowndiffb.dat"
            })};
  e.doublet = {rows(Rows{
#include "spsu2lr/spsu2lr-2ch-doubletp.dat"
               }), rows(Rows{
#include "spsu2lr/spsu2lr-2ch-doubletm.dat"
               })};
  e.triplet = {rows(Rows{
#include "spsu2lr/spsu2lr-2ch-triplets.dat"
               }), rows(Rows{
#include "spsu2lr/spsu2lr-2ch-tripletp.dat"
               }), rows(Rows{
#include "spsu2lr/spsu2lr-2ch-tripletm.dat"
               })};
  }
#undef OFFDIAG
#undef ANOMALOUS
#undef ISOSPINX
  static_cast<void>(ss1); static_cast<void>(ssp); static_cast<void>(q1); static_cast<void>(p1);
  return e;
}

std::vector<std::string> qslr_compare(const bool charge, const SU2Shell::Shell &shell, const QslrTables &t, const std::vector<std::size_t> &perm) {
  using SU2Shell::Qn;
  using AbelianShell::Spin;
  std::vector<std::string> errors;
  for (std::size_t i = 1; i <= shell.size(); ++i)
    for (std::size_t ch = 0; ch < 2; ++ch) {
      const double x = t.diag.count({i, ch}) ? t.diag.at({i, ch}) : 0.0;
      if (std::abs(shell.occupancy(perm[i], ch) - x) > 1e-10) errors.push_back(fmt::format("DIAG {} {}", i, ch));
    }
  Gauge gauge;
  // valid combinations: spins J1, Jp of bra and ket, rank k (twice the spin) of the operator; anc: it also couples the
  // ancestors (recalculation of an operator of the previous sites)
  const auto ok = [&shell](const int J1, const int Jp, const int k, const bool anc) {
    return [&shell, J1, Jp, k, anc](const std::size_t i, const std::size_t j) {
      const auto tri = [](const int a, const int b, const int c) { return c >= std::abs(a - b) && c <= a + b && (a + b + c) % 2 == 0; };
      const int ta = J1 + shell.tds(i)[0], tb = Jp + shell.tds(j)[0];
      return J1 >= 0 && Jp >= 0 && ta >= 0 && tb >= 0 && tri(J1, Jp, k) && (!anc || tri(ta, tb, k)) && tri(ta, shell.multiplet(i).twoj[0], J1)
          && tri(tb, shell.multiplet(j).twoj[0], Jp);
    };
  };
  for (const int p : {1, -1})
    for (int ss = 1; ss <= 7; ++ss) {
      const int twoS = ss - 1;
      const Qn J{twoS, p};
      const auto e = qslr_evaluate(charge, ss, p);
      const std::string where = fmt::format(" (P={} SS={})", p, ss);
      for (std::size_t ch = 0; ch < 2; ++ch) {
        const auto hop = shell.coupling({{Qn{1, 0}, 1.0, &shell.c(ch, Spin::up)}, {Qn{-1, 0}, 1.0, &shell.c(ch, Spin::down)}}, Qn{1, 0}, J);
        compare("offdiag" + where, e.offdiag.at(ch), to_values(hop), perm, gauge, ok(twoS, twoS, 0, false), errors);
        if (!charge) {
          const auto an = shell.coupling({{Qn{1, 0}, 1.0, &shell.cdag(ch, Spin::down)}, {Qn{-1, 0}, -1.0, &shell.cdag(ch, Spin::up)}}, Qn{1, 0}, J);
          compare("anomalous" + where, e.anomalous.count(ch) ? e.anomalous.at(ch) : Values{}, to_values(an), perm, gauge, ok(twoS, twoS, 0, false), errors);
          std::vector<AbelianShell::Entry<double>> upper; // Hamiltonian: upper triangle
          for (const auto &x : shell.site_scalar(AbelianShell::isospinx(ch)))
            if (x.i < x.j) upper.push_back(x);
          compare("isospinx" + where, e.isospinx.count(ch) ? e.isospinx.at(ch) : Values{}, to_values(upper), perm, gauge, ok(twoS, twoS, 0, false), errors);
        }
        const std::vector<SU2Shell::Component> comps{{Qn{1, 0}, shell.cdag(ch, Spin::up)}, {Qn{-1, 0}, shell.cdag(ch, Spin::down)}};
        for (std::size_t k = 0; k < 4; ++k) {
          const Qn J1{twoS + (k % 2 == 0 ? 1 : -1), k < 2 ? p : -p};
          compare("f" + std::to_string(k) + where, e.f.at(ch)[k], to_values(shell.recalc_site(comps, Qn{1, 0}, J1, J)), perm, gauge,
                  ok(J1[0], twoS, 1, false), errors);
        }
      }
      for (std::size_t k = 0; k < 2; ++k) {
        const int Jp = twoS + (k == 0 ? 1 : -1);
        compare("doublet" + std::to_string(k) + where, e.doublet[k], to_values(shell.recalc_tensor(Qn{1, 1}, J, Qn{Jp, p}, true)), perm, gauge,
                ok(twoS, Jp, 1, true), errors);
      }
      for (std::size_t k = 0; k < 3; ++k) {
        const int Jp = twoS + std::array{0, 2, -2}[k];
        compare("triplet" + std::to_string(k) + where, e.triplet[k], to_values(shell.recalc_tensor(Qn{2, 1}, J, Qn{Jp, p}, false)), perm, gauge,
                ok(twoS, Jp, 2, true), errors);
      }
    }
  return errors;
}

// ISOLR: ISO with the mirror parity P (two channels). The tables are compared for both parities NN of the site index and
// both parities P of the new subspace.
//
// ISO2LR (iso2): the Mathematica tables label the parity of the ancestor as P' = P p; with the parities of the highest
// weights (as in nrginit and SU2Shell), P' = P p (-1)^(I' + i - I). Their In labels are converted, and the coefficients,
// which do not depend on the parities, are compared with the rows regrouped accordingly: the <||f||> tables as the union
// over both parities of I1, the doublet tables with Ip of parity -P1 for I_p = I_1 + 1/2.

struct IsoLRTables {
  std::vector<Invar> In, QN;
};

IsoLRTables isolr_math(const bool sz, const bool iso2) {
  IsoLRTables t{std::vector<Invar>(17), {}};
  t.QN = t.In;
  auto &In = t.In;
  auto &QN = t.QN;
  if (iso2) {
#include "iso2lr/iso2lr-2ch-In2.dat"
#include "iso2lr/iso2lr-2ch-QN.dat"
    for (std::size_t i = 1; i < In.size(); ++i) {
      const int odd = ((In[i].getqn(0) + QN[i].getqn(0) - 1) / 2) % 2; // I' - I + i
      In[i] = Invar(In[i].getqn(0), In[i].getqn(1), odd != 0 ? -In[i].getqn(2) : In[i].getqn(2));
    }
  } else if (!sz) {
#include "isolr/isolr-2ch-In2.dat"
#include "isolr/isolr-2ch-QN.dat"
  } else {
#include "isoszlr/isoszlr-2ch-In2.dat"
#include "isoszlr/isoszlr-2ch-QN.dat"
  }
  return t;
}

struct IsoLREvaluated {
  std::map<std::size_t, Values> offdiag;          // per channel
  std::map<std::size_t, std::array<Values, 8>> f; // per channel: I1 = Ip + (+1,+1), (+1,-1), (-1,+1), (-1,-1), same parity, then opposite parity
  std::array<Values, 4> doublet;                  // Ip = I1 + (+1,+1), (+1,-1), (-1,+1), (-1,-1)
  std::array<Values, 3> triplet;                  // Ip = I1 + (0,0), (0,+2), (0,-2)
};

IsoLREvaluated isolr_evaluate(const bool sz, const bool iso2, const int ii, const int ss, const int p, const int NN) {
  IsoLREvaluated e;
  const int ii1 = ii, ss1 = ss, iip = ii, ssp = ss, ssz1 = ss, sszp = ss, p1 = p; // ss: SS or SSZ
  using Rows = std::vector<std::tuple<std::size_t, std::size_t, Invar, Invar, double>>;
  using FRows = std::vector<std::tuple<std::size_t, std::size_t, double>>;
  const auto rows = [](const Rows &r) { Values v; for (const auto &[i, j, a, b, x] : r) v[{i, j}] += x; return v; };
  const auto frows = [](const FRows &r) { Values v; for (const auto &[i, j, x] : r) v[{i, j}] += x; return v; };
#define OFFDIAG(i, j, ch, f) e.offdiag[ch][{i, j}] += (f)
  if (iso2) {
#include "iso2lr/iso2lr-2ch-offdiag.dat"
  e.f[0] = {frows(FRows{
#include "iso2lr/iso2lr-2ch-spinup-isoupa.dat"
            }), frows(FRows{
#include "iso2lr/iso2lr-2ch-spindown-isoupa.dat"
            }), frows(FRows{
#include "iso2lr/iso2lr-2ch-spinup-isodowna.dat"
            }), frows(FRows{
#include "iso2lr/iso2lr-2ch-spindown-isodowna.dat"
            }), frows(FRows{
#include "iso2lr/iso2lr-2ch-spinup-isoupdiffa.dat"
            }), frows(FRows{
#include "iso2lr/iso2lr-2ch-spindown-isoupdiffa.dat"
            }), frows(FRows{
#include "iso2lr/iso2lr-2ch-spinup-isodowndiffa.dat"
            }), frows(FRows{
#include "iso2lr/iso2lr-2ch-spindown-isodowndiffa.dat"
            })};
  e.f[1] = {frows(FRows{
#include "iso2lr/iso2lr-2ch-spinup-isoupb.dat"
            }), frows(FRows{
#include "iso2lr/iso2lr-2ch-spindown-isoupb.dat"
            }), frows(FRows{
#include "iso2lr/iso2lr-2ch-spinup-isodownb.dat"
            }), frows(FRows{
#include "iso2lr/iso2lr-2ch-spindown-isodownb.dat"
            }), frows(FRows{
#include "iso2lr/iso2lr-2ch-spinup-isoupdiffb.dat"
            }), frows(FRows{
#include "iso2lr/iso2lr-2ch-spindown-isoupdiffb.dat"
            }), frows(FRows{
#include "iso2lr/iso2lr-2ch-spinup-isodowndiffb.dat"
            }), frows(FRows{
#include "iso2lr/iso2lr-2ch-spindown-isodowndiffb.dat"
            })};
  e.doublet = {rows(Rows{
#include "iso2lr/iso2lr-2ch-doubletpp.dat"
               }), rows(Rows{
#include "iso2lr/iso2lr-2ch-doubletpm.dat"
               }), rows(Rows{
#include "iso2lr/iso2lr-2ch-doubletmp.dat"
               }), rows(Rows{
#include "iso2lr/iso2lr-2ch-doubletmm.dat"
               })};
  e.triplet = {rows(Rows{
#include "iso2lr/iso2lr-2ch-triplets.dat"
               }), rows(Rows{
#include "iso2lr/iso2lr-2ch-tripletp.dat"
               }), rows(Rows{
#include "iso2lr/iso2lr-2ch-tripletm.dat"
               })};
  } else if (!sz) {
#include "isolr/isolr-2ch-offdiag.dat"
  e.f[0] = {frows(FRows{
#include "isolr/isolr-2ch-spinup-isoupa.dat"
            }), frows(FRows{
#include "isolr/isolr-2ch-spindown-isoupa.dat"
            }), frows(FRows{
#include "isolr/isolr-2ch-spinup-isodowna.dat"
            }), frows(FRows{
#include "isolr/isolr-2ch-spindown-isodowna.dat"
            }), frows(FRows{
#include "isolr/isolr-2ch-spinup-isoupdiffa.dat"
            }), frows(FRows{
#include "isolr/isolr-2ch-spindown-isoupdiffa.dat"
            }), frows(FRows{
#include "isolr/isolr-2ch-spinup-isodowndiffa.dat"
            }), frows(FRows{
#include "isolr/isolr-2ch-spindown-isodowndiffa.dat"
            })};
  e.f[1] = {frows(FRows{
#include "isolr/isolr-2ch-spinup-isoupb.dat"
            }), frows(FRows{
#include "isolr/isolr-2ch-spindown-isoupb.dat"
            }), frows(FRows{
#include "isolr/isolr-2ch-spinup-isodownb.dat"
            }), frows(FRows{
#include "isolr/isolr-2ch-spindown-isodownb.dat"
            }), frows(FRows{
#include "isolr/isolr-2ch-spinup-isoupdiffb.dat"
            }), frows(FRows{
#include "isolr/isolr-2ch-spindown-isoupdiffb.dat"
            }), frows(FRows{
#include "isolr/isolr-2ch-spinup-isodowndiffb.dat"
            }), frows(FRows{
#include "isolr/isolr-2ch-spindown-isodowndiffb.dat"
            })};
  e.doublet = {rows(Rows{
#include "isolr/isolr-2ch-doubletpp.dat"
               }), rows(Rows{
#include "isolr/isolr-2ch-doubletpm.dat"
               }), rows(Rows{
#include "isolr/isolr-2ch-doubletmp.dat"
               }), rows(Rows{
#include "isolr/isolr-2ch-doubletmm.dat"
               })};
  e.triplet = {rows(Rows{
#include "isolr/isolr-2ch-triplets.dat"
               }), rows(Rows{
#include "isolr/isolr-2ch-tripletp.dat"
               }), rows(Rows{
#include "isolr/isolr-2ch-tripletm.dat"
               })};
  } else {
#include "isoszlr/isoszlr-2ch-offdiag.dat"
  e.f[0] = {frows(FRows{
#include "isoszlr/isoszlr-2ch-spinup-isoupa.dat"
            }), frows(FRows{
#include "isoszlr/isoszlr-2ch-spindown-isoupa.dat"
            }), frows(FRows{
#include "isoszlr/isoszlr-2ch-spinup-isodowna.dat"
            }), frows(FRows{
#include "isoszlr/isoszlr-2ch-spindown-isodowna.dat"
            }), frows(FRows{
#include "isoszlr/isoszlr-2ch-spinup-isoupdiffa.dat"
            }), frows(FRows{
#include "isoszlr/isoszlr-2ch-spindown-isoupdiffa.dat"
            }), frows(FRows{
#include "isoszlr/isoszlr-2ch-spinup-isodowndiffa.dat"
            }), frows(FRows{
#include "isoszlr/isoszlr-2ch-spindown-isodowndiffa.dat"
            })};
  e.f[1] = {frows(FRows{
#include "isoszlr/isoszlr-2ch-spinup-isoupb.dat"
            }), frows(FRows{
#include "isoszlr/isoszlr-2ch-spindown-isoupb.dat"
            }), frows(FRows{
#include "isoszlr/isoszlr-2ch-spinup-isodownb.dat"
            }), frows(FRows{
#include "isoszlr/isoszlr-2ch-spindown-isodownb.dat"
            }), frows(FRows{
#include "isoszlr/isoszlr-2ch-spinup-isoupdiffb.dat"
            }), frows(FRows{
#include "isoszlr/isoszlr-2ch-spindown-isoupdiffb.dat"
            }), frows(FRows{
#include "isoszlr/isoszlr-2ch-spinup-isodowndiffb.dat"
            }), frows(FRows{
#include "isoszlr/isoszlr-2ch-spindown-isodowndiffb.dat"
            })};
  e.doublet = {rows(Rows{
#include "isoszlr/isoszlr-2ch-doubletpp.dat"
               }), rows(Rows{
#include "isoszlr/isoszlr-2ch-doubletpm.dat"
               }), rows(Rows{
#include "isoszlr/isoszlr-2ch-doubletmp.dat"
               }), rows(Rows{
#include "isoszlr/isoszlr-2ch-doubletmm.dat"
               })};
  e.triplet = {rows(Rows{
#include "isoszlr/isoszlr-2ch-triplets.dat"
               }), rows(Rows{
#include "isoszlr/isoszlr-2ch-tripletp.dat"
               }), rows(Rows{
#include "isoszlr/isoszlr-2ch-tripletm.dat"
               })};
  }
#undef OFFDIAG
  static_cast<void>(ii1); static_cast<void>(ss1); static_cast<void>(iip); static_cast<void>(ssp); static_cast<void>(p1); static_cast<void>(NN);
  static_cast<void>(ssz1); static_cast<void>(sszp);
  return e;
}

SU2Shell::Shell isolr_shell(const bool sz, const bool iso2, const std::size_t p) {
  auto spec = sz ? SU2Shell::ISO::spec_sz(2, p) : SU2Shell::ISO::spec(2, p, iso2);
  spec.mirror = true;
  if (iso2) spec.mirror_ladder = 0;
  return SU2Shell::Shell(2, spec);
}

std::vector<std::string> isolr_compare(const bool sz, const bool iso2, const std::array<SU2Shell::Shell, 2> &shells, const std::vector<std::size_t> &perm) {
  using SU2Shell::Qn;
  std::vector<std::string> errors;
  constexpr std::array<Qn, 4> dshift{Qn{1, 1}, Qn{1, -1}, Qn{-1, 1}, Qn{-1, -1}};
  constexpr std::array<Qn, 3> tshift{Qn{0, 0}, Qn{0, 2}, Qn{0, -2}};
  for (const int NN : {0, 1}) {
    const std::size_t pp = std::size_t(NN + 1) % 2;
    const auto &shell = shells[pp];
    Gauge gauge;
    const auto ok = [&shell](const Qn J1, const Qn Jp, const Qn k, const bool anc) {
      return [&shell, J1, Jp, k, anc](const std::size_t i, const std::size_t j) {
        const auto tri = [](const int a, const int b, const int c) { return c >= std::abs(a - b) && c <= a + b && (a + b + c) % 2 == 0; };
        for (std::size_t g = 0; g < shell.groups(); ++g) { // SU(2) factors
          const int ta = J1[g] + shell.tds(i)[g], tb = Jp[g] + shell.tds(j)[g];
          if (J1[g] < 0 || Jp[g] < 0 || ta < 0 || tb < 0 || !tri(J1[g], Jp[g], k[g]) || (anc && !tri(ta, tb, k[g]))) return false;
          if (!tri(ta, shell.multiplet(i).twoj[g], J1[g]) || !tri(tb, shell.multiplet(j).twoj[g], Jp[g])) return false;
        }
        return true;
      };
    };
    for (const int p : {1, -1})
      for (int ii = 1; ii <= 5; ++ii)
        for (int ss = (sz ? -4 : 1); ss <= 5; ++ss) {
          const Qn J{ii - 1, sz ? ss : ss - 1, p};
          const auto e = isolr_evaluate(sz, iso2, ii, ss, p, NN);
          const std::string where = fmt::format(" (NN={} P={} II={} SS={})", NN, p, ii, ss);
          for (std::size_t ch = 0; ch < 2; ++ch) {
            Values hop;
            for (const auto &[i, j, x] : SU2Shell::ISO::hop(shell, ch, pp, iso2, J, false)) hop[{i, j}] = x;
            compare("offdiag" + where, e.offdiag.count(ch) ? e.offdiag.at(ch) : Values{}, hop, perm, gauge,
                    [&](const std::size_t i, const std::size_t j) {
                      std::size_t mi = 0, mj = 0;
                      for (std::size_t k = 1; k < perm.size(); ++k) {
                        if (perm[k] == i) mi = k;
                        if (perm[k] == j) mj = k;
                      }
                      return mi < mj && ok(J, J, Qn{0, 0}, false)(i, j);
                    }, errors);
            for (std::size_t k = 0; k < 8; ++k) {
              const auto &d = dshift[k % 4];
              const Qn J1{J[0] + d[0], J[1] + d[1], k < 4 ? p : -p};
              if (!iso2) {
                compare("f" + std::to_string(k) + where, e.f.at(ch)[k], to_values(SU2Shell::ISO::recalc_f(shell, ch, pp, false, J1, J)), perm, gauge,
                        ok(J1, J, Qn{1, 1}, false), errors);
              } else if (k < 4) { // both parities of I1
                const Qn J1o{J1[0], J1[1], -p};
                Values math = e.f.at(ch)[k], runtime = to_values(SU2Shell::ISO::recalc_f(shell, ch, pp, true, J1, J));
                for (const auto &[key, x] : e.f.at(ch)[k + 4]) math[key] += x;
                for (const auto &[key, x] : to_values(SU2Shell::ISO::recalc_f(shell, ch, pp, true, J1o, J))) runtime[key] += x;
                compare("f" + std::to_string(k) + where, math, runtime, perm, gauge, ok(J1, J, Qn{1, 1}, false), errors);
              }
            }
          }
          for (std::size_t k = 0; k < 4; ++k) {
            const Qn Jp{J[0] + dshift[k][0], J[1] + dshift[k][1], iso2 && dshift[k][0] > 0 ? -p : p};
            // The Mathematica doublet tables of ISOLR (not those of ISOSZLR and ISO2LR) lack the fermionic sign (-1)^n of the added
            // sites (as did those of P); it is applied here.
            Values math = e.doublet[k];
            if (!sz && !iso2)
              for (auto &[key, x] : math)
                if (perm[key.first] != 0 && shell.multiplet(perm[key.first]).parity != 0) x = -x;
            compare("doublet" + std::to_string(k) + where, math, to_values(shell.recalc_tensor(Qn{1, 1, 1}, J, Jp, true)), perm, gauge,
                    ok(J, Jp, Qn{1, 1}, true), errors);
          }
          for (std::size_t k = 0; k < 3; ++k) {
            const Qn Jp{J[0] + tshift[k][0], J[1] + tshift[k][1], p};
            compare("triplet" + std::to_string(k) + where, e.triplet[k], to_values(shell.recalc_tensor(Qn{0, 2, 1}, J, Jp, false)), perm, gauge,
                    ok(J, Jp, Qn{0, 2}, true), errors);
          }
        }
  }
  return errors;
}

// QSZLR: charge, S_z, and the mirror parity (no SU(2) factor); no doublet and triplet tables.
SU2Shell::Shell qszlr_shell() {
  AbelianShell::Operator twosz;
  for (std::size_t ch = 0; ch < 2; ++ch) twosz = twosz + 2.0 * AbelianShell::spinz(ch);
  return SU2Shell::Shell(2, SU2Shell::Spec{{}, {twosz}, true, true, true, {}, true, {}, -1});
}

QslrTables qszlr_math() {
  QslrTables t{std::vector<Invar>(17), {}, {}};
  t.QN = t.In;
  auto &In = t.In;
  auto &QN = t.QN;
#define DIAG(i, ch, number) t.diag[{i, ch}] = number
#include "qszlr/qszlr-2ch-In2.dat"
#include "qszlr/qszlr-2ch-QN.dat"
#include "qszlr/qszlr-2ch-diag.dat"
#undef DIAG
  return t;
}

std::vector<std::string> qszlr_compare(const SU2Shell::Shell &shell, const QslrTables &t, const std::vector<std::size_t> &perm) {
  using SU2Shell::Qn;
  using AbelianShell::Spin;
  using FRows = std::vector<std::tuple<std::size_t, std::size_t, double>>;
  const auto frows = [](const FRows &r) { Values v; for (const auto &[i, j, x] : r) v[{i, j}] += x; return v; };
  std::vector<std::string> errors;
  for (std::size_t i = 1; i <= shell.size(); ++i)
    for (std::size_t ch = 0; ch < 2; ++ch) {
      const double x = t.diag.count({i, ch}) ? t.diag.at({i, ch}) : 0.0;
      if (std::abs(shell.occupancy(perm[i], ch) - x) > 1e-10) errors.push_back(fmt::format("DIAG {} {}", i, ch));
    }
  std::map<std::size_t, Values> offdiag;
#define OFFDIAG(i, j, ch, f) offdiag[ch][{i, j}] += (f)
#include "qszlr/qszlr-2ch-offdiag.dat"
#undef OFFDIAG
  std::map<std::size_t, std::array<Values, 4>> f;
  f[0] = {frows(FRows{
#include "qszlr/qszlr-2ch-spinupa.dat"
          }), frows(FRows{
#include "qszlr/qszlr-2ch-spindowna.dat"
          }), frows(FRows{
#include "qszlr/qszlr-2ch-spinupdiffa.dat"
          }), frows(FRows{
#include "qszlr/qszlr-2ch-spindowndiffa.dat"
          })};
  f[1] = {frows(FRows{
#include "qszlr/qszlr-2ch-spinupb.dat"
          }), frows(FRows{
#include "qszlr/qszlr-2ch-spindownb.dat"
          }), frows(FRows{
#include "qszlr/qszlr-2ch-spinupdiffb.dat"
          }), frows(FRows{
#include "qszlr/qszlr-2ch-spindowndiffb.dat"
          })};
  Gauge gauge;
  const auto all = [](const std::size_t, const std::size_t) { return true; };
  for (const int p : {1, -1})
    for (int ssz = -3; ssz <= 3; ++ssz) {
      const Qn J{ssz, p};
      const std::string where = fmt::format(" (P={} SSZ={})", p, ssz);
      for (std::size_t ch = 0; ch < 2; ++ch) {
        const auto hop = shell.coupling({{Qn{1, 0}, 1.0, &shell.c(ch, Spin::up)}, {Qn{-1, 0}, 1.0, &shell.c(ch, Spin::down)}}, Qn{}, J);
        compare("offdiag" + where, offdiag.at(ch), to_values(hop), perm, gauge, all, errors);
        const std::vector<SU2Shell::Component> comps{{Qn{1, 0}, shell.cdag(ch, Spin::up)}, {Qn{-1, 0}, shell.cdag(ch, Spin::down)}};
        for (std::size_t k = 0; k < 4; ++k) {
          const Qn J1{ssz + (k % 2 == 0 ? 1 : -1), k < 2 ? p : -p};
          compare("f" + std::to_string(k) + where, f.at(ch)[k], to_values(shell.recalc_site(comps, Qn{}, J1, J)), perm, gauge, all, errors);
        }
      }
    }
  return errors;
}

// SPU1LR: S_z and the mirror parity without charge conservation (one or two channels).
SU2Shell::Shell spu1lr_shell(const std::size_t K) {
  AbelianShell::Operator twosz;
  for (std::size_t ch = 0; ch < K; ++ch) twosz = twosz + 2.0 * AbelianShell::spinz(ch);
  return SU2Shell::Shell(K, SU2Shell::Spec{{}, {twosz}, false, true, true, {}, true, {}, -1});
}

QslrTables spu1lr_math(const std::size_t K) {
  QslrTables t{std::vector<Invar>((std::size_t{1} << (2 * K)) + 1), {}, {}};
  t.QN = t.In;
  auto &In = t.In;
  auto &QN = t.QN;
#define DIAG(i, ch, number) t.diag[{i, ch}] = number
  if (K == 1) {
#include "spu1lr/spu1lr-1ch-In2.dat"
#include "spu1lr/spu1lr-1ch-QN.dat"
#include "spu1lr/spu1lr-1ch-diag.dat"
  } else {
#include "spu1lr/spu1lr-2ch-In2.dat"
#include "spu1lr/spu1lr-2ch-QN.dat"
#include "spu1lr/spu1lr-2ch-diag.dat"
  }
#undef DIAG
  return t;
}

std::vector<std::string> spu1lr_compare(const std::size_t K, const SU2Shell::Shell &shell, const QslrTables &t, const std::vector<std::size_t> &perm) {
  using SU2Shell::Qn;
  using AbelianShell::Spin;
  using Rows = std::vector<std::tuple<std::size_t, std::size_t, Invar, Invar, double>>;
  using FRows = std::vector<std::tuple<std::size_t, std::size_t, double>>;
  const auto rows = [](const Rows &r) { Values v; for (const auto &[i, j, a, b, x] : r) v[{i, j}] += x; return v; };
  const auto frows = [](const FRows &r) { Values v; for (const auto &[i, j, x] : r) v[{i, j}] += x; return v; };
  std::vector<std::string> errors;
  for (std::size_t i = 1; i <= shell.size(); ++i)
    for (std::size_t ch = 0; ch < K; ++ch) {
      const double x = t.diag.count({i, ch}) ? t.diag.at({i, ch}) : 0.0;
      if (std::abs(shell.occupancy(perm[i], ch) - x) > 1e-10) errors.push_back(fmt::format("DIAG {} {}", i, ch));
    }
  Gauge gauge;
  const auto all = [](const std::size_t, const std::size_t) { return true; };
  for (const int p : {1, -1})
    for (int ssz = -3; ssz <= 3; ++ssz) {
      const Qn J{ssz, p};
      const int ssz1 = ssz, p1 = p;
      std::map<std::size_t, Values> offdiag, anomalous, isospinx, ixtot;
      auto *isox = &isospinx;
      Values qtot, iztot, iptot, imtot;
      std::map<std::size_t, std::array<Values, 4>> f;
      std::array<Values, 2> doublet;
      std::array<Values, 3> triplet;
#define OFFDIAG(i, j, ch, x) offdiag[ch][{i, j}] += (x)
#define ANOMALOUS(i, j, ch, x) anomalous[ch][{i, j}] += (x)
#define ISOSPINX(i, j, ch, x) (*isox)[ch][{i, j}] += (x)
#define CHARGE(i, j, ch, x) qtot[{i, j}] += (x)
#define ISOSPINZ(i, j, ch, x) iztot[{i, j}] += (x)
#define ISOSPINP(i, j, ch, x) iptot[{i, j}] += (x)
#define ISOSPINM(i, j, ch, x) imtot[{i, j}] += (x)
      if (K == 1) {
#include "spu1lr/spu1lr-1ch-offdiag.dat"
#include "spu1lr/spu1lr-1ch-anomalous.dat"
#include "spu1lr/spu1lr-1ch-isospinx.dat"
#include "spu1lr/spu1lr-1ch-Qtot.dat"
#include "spu1lr/spu1lr-1ch-Iztot.dat"
#include "spu1lr/spu1lr-1ch-Iptot.dat"
#include "spu1lr/spu1lr-1ch-Imtot.dat"
    isox = &ixtot;
#include "spu1lr/spu1lr-1ch-Ixtot.dat"
    f[0] = {frows(FRows{
#include "spu1lr/spu1lr-1ch-spinupa.dat"
            }), frows(FRows{
#include "spu1lr/spu1lr-1ch-spindowna.dat"
            }), Values{}, Values{}};
    doublet = {rows(Rows{
#include "spu1lr/spu1lr-1ch-doubletp.dat"
               }), rows(Rows{
#include "spu1lr/spu1lr-1ch-doubletm.dat"
               })};
    triplet = {rows(Rows{
#include "spu1lr/spu1lr-1ch-triplets.dat"
               }), rows(Rows{
#include "spu1lr/spu1lr-1ch-tripletp.dat"
               }), rows(Rows{
#include "spu1lr/spu1lr-1ch-tripletm.dat"
               })};
      } else {
#include "spu1lr/spu1lr-2ch-offdiag.dat"
#include "spu1lr/spu1lr-2ch-anomalous.dat"
#include "spu1lr/spu1lr-2ch-isospinx.dat"
#include "spu1lr/spu1lr-2ch-Qtot.dat"
#include "spu1lr/spu1lr-2ch-Iztot.dat"
#include "spu1lr/spu1lr-2ch-Iptot.dat"
#include "spu1lr/spu1lr-2ch-Imtot.dat"
    isox = &ixtot;
#include "spu1lr/spu1lr-2ch-Ixtot.dat"
    f[0] = {frows(FRows{
#include "spu1lr/spu1lr-2ch-spinupa.dat"
            }), frows(FRows{
#include "spu1lr/spu1lr-2ch-spindowna.dat"
            }), frows(FRows{
#include "spu1lr/spu1lr-2ch-spinupdiffa.dat"
            }), frows(FRows{
#include "spu1lr/spu1lr-2ch-spindowndiffa.dat"
            })};
    f[1] = {frows(FRows{
#include "spu1lr/spu1lr-2ch-spinupb.dat"
            }), frows(FRows{
#include "spu1lr/spu1lr-2ch-spindownb.dat"
            }), frows(FRows{
#include "spu1lr/spu1lr-2ch-spinupdiffb.dat"
            }), frows(FRows{
#include "spu1lr/spu1lr-2ch-spindowndiffb.dat"
            })};
    doublet = {rows(Rows{
#include "spu1lr/spu1lr-2ch-doubletp.dat"
               }), rows(Rows{
#include "spu1lr/spu1lr-2ch-doubletm.dat"
               })};
    triplet = {rows(Rows{
#include "spu1lr/spu1lr-2ch-triplets.dat"
               }), rows(Rows{
#include "spu1lr/spu1lr-2ch-tripletp.dat"
               }), rows(Rows{
#include "spu1lr/spu1lr-2ch-tripletm.dat"
               })};
      }
#undef OFFDIAG
#undef ANOMALOUS
#undef ISOSPINX
#undef CHARGE
#undef ISOSPINZ
#undef ISOSPINP
#undef ISOSPINM
      static_cast<void>(ssz1); static_cast<void>(p1);
      const std::string where = fmt::format(" (P={} SSZ={})", p, ssz);
      AbelianShell::Operator q, iz, ix, ip, im;
      for (std::size_t ch = 0; ch < K; ++ch) {
        compare("offdiag" + where, offdiag[ch],
                to_values(shell.coupling({{Qn{1, 0}, 1.0, &shell.c(ch, Spin::up)}, {Qn{-1, 0}, 1.0, &shell.c(ch, Spin::down)}}, Qn{}, J)), perm, gauge, all, errors);
        compare("anomalous" + where, anomalous[ch],
                to_values(shell.coupling({{Qn{1, 0}, 1.0, &shell.cdag(ch, Spin::down)}, {Qn{-1, 0}, -1.0, &shell.cdag(ch, Spin::up)}}, Qn{}, J)), perm, gauge,
                all, errors);
        std::vector<AbelianShell::Entry<double>> upper; // Hamiltonian: upper triangle
        for (const auto &x : shell.site_scalar(AbelianShell::isospinx(ch)))
          if (x.i < x.j) upper.push_back(x);
        compare("isospinx" + where, isospinx[ch], to_values(upper), perm, gauge, all, errors);
        const std::vector<SU2Shell::Component> comps{{Qn{1, 0}, shell.cdag(ch, Spin::up)}, {Qn{-1, 0}, shell.cdag(ch, Spin::down)}};
        for (std::size_t k = 0; k < 4; ++k) {
          const Qn J1{ssz + (k % 2 == 0 ? 1 : -1), k < 2 ? p : -p};
          compare("f" + std::to_string(k) + where, f[ch][k], to_values(shell.recalc_site(comps, Qn{}, J1, J)), perm, gauge, all, errors);
        }
        q = q + AbelianShell::charge(ch);
        iz = iz + AbelianShell::isospinz(ch);
        ix = ix + AbelianShell::isospinx(ch);
        ip = ip + AbelianShell::isospinplus(ch);
        im = im + AbelianShell::isospinminus(ch);
      }
      Values ixsum;
      for (const auto &[ch, v] : ixtot)
        for (const auto &[k, x] : v) ixsum[k] += x;
      compare("Qtot" + where, qtot, to_values(shell.site_scalar(q)), perm, gauge, all, errors);
      compare("Iztot" + where, iztot, to_values(shell.site_scalar(iz)), perm, gauge, all, errors);
      compare("Ixtot" + where, ixsum, to_values(shell.site_scalar(ix)), perm, gauge, all, errors);
      compare("Iptot" + where, iptot, to_values(shell.site_scalar(ip)), perm, gauge, all, errors);
      compare("Imtot" + where, imtot, to_values(shell.site_scalar(im)), perm, gauge, all, errors);
      for (std::size_t k = 0; k < 2; ++k)
        compare("doublet" + std::to_string(k) + where, doublet[k], to_values(shell.recalc_tensor(Qn{0, 1}, J, Qn{ssz + (k == 0 ? 1 : -1), p}, true)), perm,
                gauge, all, errors);
      for (std::size_t k = 0; k < 3; ++k)
        compare("triplet" + std::to_string(k) + where, triplet[k], to_values(shell.recalc_tensor(Qn{0, 1}, J, Qn{ssz + std::array{0, 2, -2}[k], p}, false)),
                perm, gauge, all, errors);
    }
  return errors;
}

// SU2: isospin only; two isospinors (types) per channel. Compared for both parities NN of the site index.
std::array<SU2Shell::Shell, 2> su2_shells(const std::size_t K) {
  return {SU2Shell::Shell(K, SU2Shell::ISO::spec_isospin(K, 0)), SU2Shell::Shell(K, SU2Shell::ISO::spec_isospin(K, 1))};
}

IsoLRTables su2_math(const std::size_t K) {
  IsoLRTables t{std::vector<Invar>((std::size_t{1} << (2 * K)) + 1), {}};
  t.QN = t.In;
  auto &In = t.In;
  auto &QN = t.QN;
  if (K == 1) {
#include "su2/su2-1ch-In2.dat"
#include "su2/su2-1ch-QN.dat"
  } else {
#include "su2/su2-2ch-In2.dat"
#include "su2/su2-2ch-QN.dat"
  }
  return t;
}

std::vector<std::string> su2_compare(const std::size_t K, const std::array<SU2Shell::Shell, 2> &shells, const std::vector<std::size_t> &perm) {
  using SU2Shell::Qn;
  using Rows = std::vector<std::tuple<std::size_t, std::size_t, Invar, Invar, double>>;
  using FRows = std::vector<std::tuple<std::size_t, std::size_t, double>>;
  const auto rows = [](const Rows &r) { Values v; for (const auto &[i, j, a, b, x] : r) v[{i, j}] += x; return v; };
  const auto frows = [](const FRows &r) { Values v; for (const auto &[i, j, x] : r) v[{i, j}] += x; return v; };
  std::vector<std::string> errors;
  for (const int NN : {0, 1}) {
    const std::size_t pp = std::size_t(NN + 1) % 2;
    const auto &shell = shells[pp];
    Gauge gauge;
    const auto ok = [&shell](const int J1, const int Jp, const int k, const bool anc) {
      return [&shell, J1, Jp, k, anc](const std::size_t i, const std::size_t j) {
        const auto tri = [](const int a, const int b, const int c) { return c >= std::abs(a - b) && c <= a + b && (a + b + c) % 2 == 0; };
        const int ta = J1 + shell.tds(i)[0], tb = Jp + shell.tds(j)[0];
        return J1 >= 0 && Jp >= 0 && ta >= 0 && tb >= 0 && tri(J1, Jp, k) && (!anc || tri(ta, tb, k)) && tri(ta, shell.multiplet(i).twoj[0], J1)
            && tri(tb, shell.multiplet(j).twoj[0], Jp);
      };
    };
    for (int ii = 1; ii <= 7; ++ii) {
      const int twoI = ii - 1, ii1 = ii, iip = ii;
      std::map<std::size_t, std::array<Values, 2>> offdiag; // [ch][type]
      std::map<std::size_t, std::array<Values, 4>> f;       // [ch][type 1 up, type 1 down, type 2 up, type 2 down]
      std::array<Values, 2> doublet;
      Values spinx, spinz;
#define OFFDIAG_1(i, j, ch, x) offdiag[ch][0][{i, j}] += (x)
#define OFFDIAG_2(i, j, ch, x) offdiag[ch][1][{i, j}] += (x)
#define SPINX(i, j, ch, x) spinx[{i, j}] += (x)
#define SPINZ(i, j, ch, x) spinz[{i, j}] += (x)
      if (K == 1) {
#include "su2/su2-1ch-offdiag-1.dat"
#include "su2/su2-1ch-offdiag-2.dat"
#include "su2/su2-1ch-spinx.dat"
#include "su2/su2-1ch-spinz.dat"
    f[0] = {frows(FRows{
#include "su2/su2-1ch-type1-isoup-a.dat"
          }), frows(FRows{
#include "su2/su2-1ch-type1-isodown-a.dat"
          }), frows(FRows{
#include "su2/su2-1ch-type2-isoup-a.dat"
          }), frows(FRows{
#include "su2/su2-1ch-type2-isodown-a.dat"
          })};
    doublet = {rows(Rows{
#include "su2/su2-1ch-doubletp.dat"
               }), rows(Rows{
#include "su2/su2-1ch-doubletm.dat"
               })};
      } else {
#include "su2/su2-2ch-offdiag-1.dat"
#include "su2/su2-2ch-offdiag-2.dat"
#include "su2/su2-2ch-spinx.dat"
#include "su2/su2-2ch-spinz.dat"
    f[0] = {frows(FRows{
#include "su2/su2-2ch-type1-isoup-a.dat"
          }), frows(FRows{
#include "su2/su2-2ch-type1-isodown-a.dat"
          }), frows(FRows{
#include "su2/su2-2ch-type2-isoup-a.dat"
          }), frows(FRows{
#include "su2/su2-2ch-type2-isodown-a.dat"
          })};
    f[1] = {frows(FRows{
#include "su2/su2-2ch-type1-isoup-b.dat"
          }), frows(FRows{
#include "su2/su2-2ch-type1-isodown-b.dat"
          }), frows(FRows{
#include "su2/su2-2ch-type2-isoup-b.dat"
          }), frows(FRows{
#include "su2/su2-2ch-type2-isodown-b.dat"
          })};
    doublet = {rows(Rows{
#include "su2/su2-2ch-doubletp.dat"
               }), rows(Rows{
#include "su2/su2-2ch-doubletm.dat"
               })};
      }
#undef OFFDIAG_1
#undef OFFDIAG_2
#undef SPINX
#undef SPINZ
      static_cast<void>(ii1); static_cast<void>(iip);
      const std::string where = fmt::format(" (NN={} II={})", NN, ii);
      AbelianShell::Operator sx, sz;
      for (std::size_t ch = 0; ch < K; ++ch) {
        for (int type = 1; type <= 2; ++type) {
          Values hop;
          for (const auto &[i, j, x] : SU2Shell::ISO::hop_type(shell, ch, pp, type, twoI, false)) hop[{i, j}] = x;
          compare("offdiag" + std::to_string(type) + where, offdiag[ch][std::size_t(type - 1)], hop, perm, gauge,
                  [&](const std::size_t i, const std::size_t j) {
                    std::size_t mi = 0, mj = 0;
                    for (std::size_t k = 1; k < perm.size(); ++k) {
                      if (perm[k] == i) mi = k;
                      if (perm[k] == j) mj = k;
                    }
                    return mi < mj && ok(twoI, twoI, 0, false)(i, j);
                  }, errors);
          for (std::size_t k = 0; k < 2; ++k) {
            const int J1 = twoI + (k == 0 ? 1 : -1);
            compare("f" + std::to_string(type) + std::to_string(k) + where, f[ch][std::size_t(2 * (type - 1)) + k],
                    to_values(SU2Shell::ISO::recalc_f_type(shell, ch, pp, type, J1, twoI)), perm, gauge, ok(J1, twoI, 1, false), errors);
          }
        }
        sx = sx + AbelianShell::spinx(ch);
        sz = sz + AbelianShell::spinz(ch);
      }
      compare("spinx" + where, spinx, to_values(shell.site_scalar(sx)), perm, gauge, ok(twoI, twoI, 0, false), errors);
      compare("spinz" + where, spinz, to_values(shell.site_scalar(sz)), perm, gauge, ok(twoI, twoI, 0, false), errors);
      for (std::size_t k = 0; k < 2; ++k) {
        const int Jp = twoI + (k == 0 ? 1 : -1);
        compare("doublet" + std::to_string(k) + where, doublet[k], to_values(shell.recalc_tensor(1, twoI, Jp, true)), perm, gauge, ok(twoI, Jp, 1, true),
                errors);
      }
    }
  }
  return errors;
}

// DBLSU2: one isospin per channel (two channels), two isospinors (types) per channel.
std::array<SU2Shell::Shell, 2> dblsu2_shells(const bool sz) {
  return {SU2Shell::Shell(2, SU2Shell::ISO::spec_isospin_channels(2, 0, sz)), SU2Shell::Shell(2, SU2Shell::ISO::spec_isospin_channels(2, 1, sz))};
}

IsoLRTables dblsu2_math() {
  IsoLRTables t{std::vector<Invar>(17), {}};
  t.QN = t.In;
  auto &In = t.In;
  auto &QN = t.QN;
#include "dblsu2/dblsu2-2ch-In2.dat"
#include "dblsu2/dblsu2-2ch-QN.dat"
  return t;
}

std::vector<std::string> dblsu2_compare(const std::array<SU2Shell::Shell, 2> &shells, const std::vector<std::size_t> &perm, const bool hamiltonian) {
  using SU2Shell::Qn;
  using Rows = std::vector<std::tuple<std::size_t, std::size_t, Invar, Invar, double>>;
  using FRows = std::vector<std::tuple<std::size_t, std::size_t, double>>;
  const auto rows = [](const Rows &r) { Values v; for (const auto &[i, j, a, b, x] : r) v[{i, j}] += x; return v; };
  const auto frows = [](const FRows &r) { Values v; for (const auto &[i, j, x] : r) v[{i, j}] += x; return v; };
  std::vector<std::string> errors;
  for (const int NN : {0, 1}) {
    const std::size_t pp = std::size_t(NN + 1) % 2;
    const auto &shell = shells[pp];
    Gauge gauge;
    const auto ok = [&shell](const Qn J1, const Qn Jp, const Qn k, const bool anc) {
      return [&shell, J1, Jp, k, anc](const std::size_t i, const std::size_t j) {
        const auto tri = [](const int a, const int b, const int c) { return c >= std::abs(a - b) && c <= a + b && (a + b + c) % 2 == 0; };
        for (std::size_t g = 0; g < 2; ++g) {
          const int ta = J1[g] + shell.tds(i)[g], tb = Jp[g] + shell.tds(j)[g];
          if (J1[g] < 0 || Jp[g] < 0 || ta < 0 || tb < 0 || !tri(J1[g], Jp[g], k[g]) || (anc && !tri(ta, tb, k[g]))) return false;
          if (!tri(ta, shell.multiplet(i).twoj[g], J1[g]) || !tri(tb, shell.multiplet(j).twoj[g], Jp[g])) return false;
        }
        return true;
      };
    };
    for (int i1 = 1; i1 <= 5; ++i1)
      for (int i2 = 1; i2 <= 5; ++i2) {
        const Qn J{i1 - 1, i2 - 1};
        const int ii1 = i1, ii2 = i2, ii1p = i1, ii2p = i2, ii11 = i1, ii21 = i2;
        std::map<std::size_t, std::array<Values, 2>> offdiag; // [ch][type]
        std::map<std::size_t, std::array<Values, 4>> f;       // [ch][type 1 up, type 1 down, type 2 up, type 2 down]
        std::array<Values, 4> doublet;                        // Ip = I1 + (-1,0), (+1,0), (0,-1), (0,+1)
        Values spinx, spinz;
#define OFFDIAG_1(i, j, ch, x) offdiag[ch][0][{i, j}] += (x)
#define OFFDIAG_2(i, j, ch, x) offdiag[ch][1][{i, j}] += (x)
#define SPINX(i, j, ch, x) spinx[{i, j}] += (x)
#define SPINZ(i, j, ch, x) spinz[{i, j}] += (x)
#include "dblsu2/dblsu2-2ch-offdiag-1.dat"
#include "dblsu2/dblsu2-2ch-offdiag-2.dat"
#include "dblsu2/dblsu2-2ch-spinx.dat"
#include "dblsu2/dblsu2-2ch-spinz.dat"
#undef OFFDIAG_1
#undef OFFDIAG_2
#undef SPINX
#undef SPINZ
        f[0] = {frows(FRows{
#include "dblsu2/dblsu2-2ch-type1-isoup-a.dat"
                }), frows(FRows{
#include "dblsu2/dblsu2-2ch-type1-isodown-a.dat"
                }), frows(FRows{
#include "dblsu2/dblsu2-2ch-type2-isoup-a.dat"
                }), frows(FRows{
#include "dblsu2/dblsu2-2ch-type2-isodown-a.dat"
                })};
        f[1] = {frows(FRows{
#include "dblsu2/dblsu2-2ch-type1-isoup-b.dat"
                }), frows(FRows{
#include "dblsu2/dblsu2-2ch-type1-isodown-b.dat"
                }), frows(FRows{
#include "dblsu2/dblsu2-2ch-type2-isoup-b.dat"
                }), frows(FRows{
#include "dblsu2/dblsu2-2ch-type2-isodown-b.dat"
                })};
        doublet = {rows(Rows{
#include "dblsu2/dblsu2-2ch-doubletm0.dat"
                   }), rows(Rows{
#include "dblsu2/dblsu2-2ch-doubletp0.dat"
                   }), rows(Rows{
#include "dblsu2/dblsu2-2ch-doublet0m.dat"
                   }), rows(Rows{
#include "dblsu2/dblsu2-2ch-doublet0p.dat"
                   })};
        static_cast<void>(ii1); static_cast<void>(ii2); static_cast<void>(ii1p); static_cast<void>(ii2p); static_cast<void>(ii11); static_cast<void>(ii21);
        const std::string where = fmt::format(" (NN={} II1={} II2={})", NN, i1, i2);
        for (std::size_t ch = 0; ch < 2; ++ch) {
          Qn k{};
          k[ch] = 1;
          for (int type = 1; type <= 2; ++type) {
            if (hamiltonian) {
              Values hop;
              for (const auto &[i, j, x] : SU2Shell::ISO::hop_isospinor(shell, ch, pp, type, ch, -1, J, false)) hop[{i, j}] = x;
              compare("offdiag" + std::to_string(type) + where, offdiag[ch][std::size_t(type - 1)], hop, perm, gauge,
                      [&](const std::size_t i, const std::size_t j) {
                        std::size_t mi = 0, mj = 0;
                        for (std::size_t q = 1; q < perm.size(); ++q) {
                          if (perm[q] == i) mi = q;
                          if (perm[q] == j) mj = q;
                        }
                        return mi < mj && ok(J, J, Qn{}, false)(i, j);
                      }, errors);
            }
            for (std::size_t d = 0; d < 2; ++d) {
              Qn J1 = J;
              J1[ch] += d == 0 ? 1 : -1;
              compare("f" + std::to_string(type) + std::to_string(d) + where, f[ch][std::size_t(2 * (type - 1)) + d],
                      to_values(SU2Shell::ISO::recalc_f_isospinor(shell, ch, pp, type, ch, -1, J1, J)), perm, gauge, ok(J1, J, k, false), errors);
            }
          }
        }
        AbelianShell::Operator sx, sz;
        for (std::size_t ch = 0; ch < 2; ++ch) {
          sx = sx + AbelianShell::spinx(ch);
          sz = sz + AbelianShell::spinz(ch);
        }
        compare("spinx" + where, spinx, to_values(shell.site_scalar(sx)), perm, gauge, ok(J, J, Qn{}, false), errors);
        compare("spinz" + where, spinz, to_values(shell.site_scalar(sz)), perm, gauge, ok(J, J, Qn{}, false), errors);
        const std::array<Qn, 4> shifts{Qn{-1, 0}, Qn{1, 0}, Qn{0, -1}, Qn{0, 1}};
        for (std::size_t q = 0; q < 4; ++q) {
          const Qn Jp{J[0] + shifts[q][0], J[1] + shifts[q][1]};
          const Qn k = q < 2 ? Qn{1, 0} : Qn{0, 1};
          compare("doublet" + std::to_string(q) + where, doublet[q], to_values(shell.recalc_tensor(k, J, Jp, true)), perm, gauge, ok(J, Jp, k, true), errors);
        }
      }
  }
  return errors;
}

void check_dblsu2(const bool hamiltonian) {
  const auto shells = dblsu2_shells(false);
  for (std::size_t i = 1; i <= shells[0].size(); ++i)
    ASSERT_TRUE(shells[0].in(i) == shells[1].in(i) && shells[0].qn(i) == shells[1].qn(i));
  const auto t = dblsu2_math();
  const auto mm = math_multiplets(t.QN, shells[0].size(), [](const Invar &q) { return q.getqn(0) * q.getqn(1); });
  search_assignment(shells[0], t.In, mm, [&t](const std::size_t i) { return qns(t.QN[i]); }, [&](const std::size_t i) { return qns(shells[0].qn(i)); },
                    [&](const std::vector<std::size_t> &perm) { return dblsu2_compare(shells, perm, hamiltonian); });
}

// DBLISOSZ: one isospin per channel and S_z (two channels).
IsoLRTables dblisosz_math() {
  IsoLRTables t{std::vector<Invar>(17), {}};
  t.QN = t.In;
  auto &In = t.In;
  auto &QN = t.QN;
#include "dblisosz/dblisosz-2ch-In2.dat"
#include "dblisosz/dblisosz-2ch-QN.dat"
  return t;
}

std::vector<std::string> dblisosz_compare(const std::array<SU2Shell::Shell, 2> &shells, const std::vector<std::size_t> &perm) {
  using SU2Shell::Qn;
  using Rows = std::vector<std::tuple<std::size_t, std::size_t, Invar, Invar, double>>;
  using FRows = std::vector<std::tuple<std::size_t, std::size_t, double>>;
  const auto rows = [](const Rows &r) { Values v; for (const auto &[i, j, a, b, x] : r) v[{i, j}] += x; return v; };
  const auto frows = [](const FRows &r) { Values v; for (const auto &[i, j, x] : r) v[{i, j}] += x; return v; };
  std::vector<std::string> errors;
  for (const int NN : {0, 1}) {
    const std::size_t pp = std::size_t(NN + 1) % 2;
    const auto &shell = shells[pp];
    Gauge gauge;
    const auto ok = [&shell](const Qn J1, const Qn Jp, const Qn k, const bool anc) {
      return [&shell, J1, Jp, k, anc](const std::size_t i, const std::size_t j) {
        const auto tri = [](const int a, const int b, const int c) { return c >= std::abs(a - b) && c <= a + b && (a + b + c) % 2 == 0; };
        for (std::size_t g = 0; g < 2; ++g) {
          const int ta = J1[g] + shell.tds(i)[g], tb = Jp[g] + shell.tds(j)[g];
          if (J1[g] < 0 || Jp[g] < 0 || ta < 0 || tb < 0 || !tri(J1[g], Jp[g], k[g]) || (anc && !tri(ta, tb, k[g]))) return false;
          if (!tri(ta, shell.multiplet(i).twoj[g], J1[g]) || !tri(tb, shell.multiplet(j).twoj[g], Jp[g])) return false;
        }
        return true;
      };
    };
    for (int i1 = 1; i1 <= 4; ++i1)
      for (int i2 = 1; i2 <= 4; ++i2)
        for (int ssz = -3; ssz <= 3; ++ssz) {
          const Qn J{i1 - 1, i2 - 1, ssz};
          const int ii1p = i1, ii2p = i2, ii11 = i1, ii21 = i2, ssz1 = ssz;
          std::map<std::size_t, Values> offdiag;
          std::map<std::size_t, std::array<Values, 4>> f; // [ch][type1 up, type2 up, type1 down, type2 down]
          std::array<Values, 8> doublet;
          Values spinz;
#define OFFDIAG(i, j, ch, x) offdiag[ch][{i, j}] += (x)
#define SPINZ(i, j, ch, x) spinz[{i, j}] += (x)
#include "dblisosz/dblisosz-2ch-offdiag.dat"
#include "dblisosz/dblisosz-2ch-spinz.dat"
#undef OFFDIAG
#undef SPINZ
          f[0] = {frows(FRows{
#include "dblisosz/dblisosz-2ch-type1-isoup-a.dat"
                  }), frows(FRows{
#include "dblisosz/dblisosz-2ch-type2-isoup-a.dat"
                  }), frows(FRows{
#include "dblisosz/dblisosz-2ch-type1-isodown-a.dat"
                  }), frows(FRows{
#include "dblisosz/dblisosz-2ch-type2-isodown-a.dat"
                  })};
          f[1] = {frows(FRows{
#include "dblisosz/dblisosz-2ch-type1-isoup-b.dat"
                  }), frows(FRows{
#include "dblisosz/dblisosz-2ch-type2-isoup-b.dat"
                  }), frows(FRows{
#include "dblisosz/dblisosz-2ch-type1-isodown-b.dat"
                  }), frows(FRows{
#include "dblisosz/dblisosz-2ch-type2-isodown-b.dat"
                  })};
          doublet = {rows(Rows{
#include "dblisosz/dblisosz-2ch-doubletm0m.dat"
                     }), rows(Rows{
#include "dblisosz/dblisosz-2ch-doubletm0p.dat"
                     }), rows(Rows{
#include "dblisosz/dblisosz-2ch-doubletp0m.dat"
                     }), rows(Rows{
#include "dblisosz/dblisosz-2ch-doubletp0p.dat"
                     }), rows(Rows{
#include "dblisosz/dblisosz-2ch-doublet0mm.dat"
                     }), rows(Rows{
#include "dblisosz/dblisosz-2ch-doublet0mp.dat"
                     }), rows(Rows{
#include "dblisosz/dblisosz-2ch-doublet0pm.dat"
                     }), rows(Rows{
#include "dblisosz/dblisosz-2ch-doublet0pp.dat"
                     })};
          static_cast<void>(ii1p); static_cast<void>(ii2p); static_cast<void>(ii11); static_cast<void>(ii21); static_cast<void>(ssz1);
          const std::string where = fmt::format(" (NN={} II1={} II2={} SSZ={})", NN, i1, i2, ssz);
          for (std::size_t ch = 0; ch < 2; ++ch) {
            Values hop;
            for (const auto &[i, j, x] : SU2Shell::ISO::hop_isospinor(shell, ch, pp, 0, ch, 2, J, false)) hop[{i, j}] = x;
            compare("offdiag" + where, offdiag[ch], hop, perm, gauge,
                    [&](const std::size_t i, const std::size_t j) {
                      std::size_t mi = 0, mj = 0;
                      for (std::size_t q = 1; q < perm.size(); ++q) {
                        if (perm[q] == i) mi = q;
                        if (perm[q] == j) mj = q;
                      }
                      return mi < mj && ok(J, J, Qn{}, false)(i, j);
                    }, errors);
            Qn k{};
            k[ch] = 1;
            for (std::size_t q = 0; q < 4; ++q) { // (iso up, spin up), (iso up, spin down), (iso down, spin up), (iso down, spin down)
              Qn J1 = J;
              J1[ch] += q < 2 ? 1 : -1;
              J1[2] += q % 2 == 0 ? 1 : -1;
              compare("f" + std::to_string(q) + where, f[ch][q], to_values(SU2Shell::ISO::recalc_f_isospinor(shell, ch, pp, 0, ch, 2, J1, J)), perm, gauge,
                      ok(J1, J, k, false), errors);
            }
          }
          compare("spinz" + where, spinz, to_values(shell.site_scalar(AbelianShell::spinz(0) + AbelianShell::spinz(1))), perm, gauge, ok(J, J, Qn{}, false),
                  errors);
          const std::array<Qn, 8> shifts{Qn{-1, 0, -1}, Qn{-1, 0, 1}, Qn{1, 0, -1}, Qn{1, 0, 1}, Qn{0, -1, -1}, Qn{0, -1, 1}, Qn{0, 1, -1}, Qn{0, 1, 1}};
          for (std::size_t q = 0; q < 8; ++q) {
            const Qn Jp{J[0] + shifts[q][0], J[1] + shifts[q][1], J[2] + shifts[q][2]};
            const Qn k = q < 4 ? Qn{1, 0, 0} : Qn{0, 1, 0};
            compare("doublet" + std::to_string(q) + where, doublet[q], to_values(shell.recalc_tensor(k, J, Jp, true)), perm, gauge, ok(J, Jp, k, true), errors);
          }
        }
  }
  return errors;
}

// DBLQSZ: charges of the two channels and S_z (three U(1) factors).
SU2Shell::Shell dblqsz_shell() {
  using namespace AbelianShell;
  return SU2Shell::Shell(2, SU2Shell::Spec{{}, {charge(0), charge(1), 2.0 * (spinz(0) + spinz(1))}, false, true, false, {}, true, {}, -1});
}

std::vector<std::string> dblqsz_compare(const SU2Shell::Shell &shell, const QslrTables &t, const std::vector<std::size_t> &perm) {
  using SU2Shell::Qn;
  using AbelianShell::Spin;
  using Rows = std::vector<std::tuple<std::size_t, std::size_t, Invar, Invar, double>>;
  using FRows = std::vector<std::tuple<std::size_t, std::size_t, double>>;
  const auto rows = [](const Rows &r) { Values v; for (const auto &[i, j, a, b, x] : r) v[{i, j}] += x; return v; };
  const auto frows = [](const FRows &r) { Values v; for (const auto &[i, j, x] : r) v[{i, j}] += x; return v; };
  std::vector<std::string> errors;
  for (std::size_t i = 1; i <= shell.size(); ++i)
    for (std::size_t ch = 0; ch < 2; ++ch) {
      const double x = t.diag.count({i, ch}) ? t.diag.at({i, ch}) : 0.0;
      if (std::abs(shell.electrons(perm[i], ch) - x) > 1e-10) errors.push_back(fmt::format("DIAG {} {}", i, ch));
    }
  Gauge gauge;
  const auto all = [](const std::size_t, const std::size_t) { return true; };
  for (int q1 = -2; q1 <= 2; ++q1)
    for (int q2 = -2; q2 <= 2; ++q2)
      for (int ssz = -3; ssz <= 3; ++ssz) {
        const Qn J{q1, q2, ssz};
        const int q11 = q1, q21 = q2, ssz1 = ssz;
        std::map<std::size_t, Values> offdiag;
        Values spinz;
#define OFFDIAG(i, j, ch, x) offdiag[ch][{i, j}] += (x)
#define SPINZ(i, j, ch, x) spinz[{i, j}] += (x)
#include "dblqsz/dblqsz-2ch-offdiag.dat"
#include "dblqsz/dblqsz-2ch-spinz.dat"
#undef OFFDIAG
#undef SPINZ
        const std::array<std::array<Values, 2>, 2> f{{{frows(FRows{
#include "dblqsz/dblqsz-2ch-spinup-a.dat"
                                                       }), frows(FRows{
#include "dblqsz/dblqsz-2ch-spindown-a.dat"
                                                       })}, {frows(FRows{
#include "dblqsz/dblqsz-2ch-spinup-b.dat"
                                                       }), frows(FRows{
#include "dblqsz/dblqsz-2ch-spindown-b.dat"
                                                       })}}};
        const std::array<Values, 4> doublet{rows(Rows{
#include "dblqsz/dblqsz-2ch-doubletm0p.dat"
                                            }), rows(Rows{
#include "dblqsz/dblqsz-2ch-doubletm0m.dat"
                                            }), rows(Rows{
#include "dblqsz/dblqsz-2ch-doublet0mp.dat"
                                            }), rows(Rows{
#include "dblqsz/dblqsz-2ch-doublet0mm.dat"
                                            })};
        static_cast<void>(q11); static_cast<void>(q21); static_cast<void>(ssz1);
        const std::string where = fmt::format(" (Q1={} Q2={} SSZ={})", q1, q2, ssz);
        for (std::size_t ch = 0; ch < 2; ++ch) {
          Qn up{}, down{};
          up[ch] = down[ch] = 1;
          up[2] = 1;
          down[2] = -1;
          compare("offdiag" + where, offdiag[ch], to_values(shell.coupling({{up, 1.0, &shell.c(ch, Spin::up)}, {down, 1.0, &shell.c(ch, Spin::down)}}, Qn{}, J)), perm,
                  gauge, all, errors);
          const std::vector<SU2Shell::Component> comps{{up, shell.cdag(ch, Spin::up)}, {down, shell.cdag(ch, Spin::down)}};
          for (std::size_t k = 0; k < 2; ++k) {
            const auto &d = k == 0 ? up : down;
            compare("f" + std::to_string(k) + where, f[ch][k], to_values(shell.recalc_site(comps, Qn{}, Qn{q1 + d[0], q2 + d[1], ssz + d[2]}, J)), perm, gauge, all,
                    errors);
          }
        }
        compare("spinz" + where, spinz, to_values(shell.site_scalar(AbelianShell::spinz(0) + AbelianShell::spinz(1))), perm, gauge, all, errors);
        const std::array<Qn, 4> shifts{Qn{-1, 0, 1}, Qn{-1, 0, -1}, Qn{0, -1, 1}, Qn{0, -1, -1}};
        for (std::size_t k = 0; k < 4; ++k)
          compare("doublet" + std::to_string(k) + where, doublet[k],
                  to_values(shell.recalc_tensor(Qn{}, J, Qn{q1 + shifts[k][0], q2 + shifts[k][1], ssz + shifts[k][2]}, true)), perm, gauge, all, errors);
      }
  return errors;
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

void check_lr(const bool charge) {
  const auto shell = qslr_shell(charge);
  const auto t = qslr_math(charge);
  const auto mm = math_multiplets(t.QN, shell.size(), [charge](const Invar &q) { return q.getqn(charge ? 1 : 0); });
  const auto nkey = [](const double x) { return int(std::lround(2 * x)); };
  search_assignment(
     shell, t.In, mm,
     [&](const std::size_t i) {
       auto k = qns(t.QN[i]);
       for (std::size_t ch = 0; ch < 2; ++ch) k.push_back(nkey(t.diag.count({i, ch}) ? t.diag.at({i, ch}) : 0.0));
       return k;
     },
     [&](const std::size_t i) {
       auto k = qns(shell.qn(i));
       for (std::size_t ch = 0; ch < 2; ++ch) k.push_back(nkey(shell.occupancy(i, ch)));
       return k;
     },
     [&](const std::vector<std::size_t> &perm) { return qslr_compare(charge, shell, t, perm); });
}

TEST(SU2Shell, QSLR) { check_lr(true); }
TEST(SU2Shell, SPSU2LR) { check_lr(false); }

void check_isolr(const bool sz, const bool iso2 = false) {
  const std::array<SU2Shell::Shell, 2> shells{isolr_shell(sz, iso2, 0), isolr_shell(sz, iso2, 1)};
  for (std::size_t i = 1; i <= shells[0].size(); ++i)
    ASSERT_TRUE(shells[0].in(i) == shells[1].in(i) && shells[0].qn(i) == shells[1].qn(i));
  const auto t = isolr_math(sz, iso2);
  const auto mm = math_multiplets(t.QN, shells[0].size(), [sz](const Invar &q) { return q.getqn(0) * (sz ? 1 : q.getqn(1)); });
  search_assignment(shells[0], t.In, mm, [&t](const std::size_t i) { return qns(t.QN[i]); }, [&](const std::size_t i) { return qns(shells[0].qn(i)); },
                    [&](const std::vector<std::size_t> &perm) { return isolr_compare(sz, iso2, shells, perm); });
}

TEST(SU2Shell, ISOLR) { check_isolr(false); }
TEST(SU2Shell, ISOSZLR) { check_isolr(true); }
TEST(SU2Shell, ISO2LR) { check_isolr(false, true); }

TEST(SU2Shell, QSZLR) {
  const auto shell = qszlr_shell();
  const auto t = qszlr_math();
  const auto mm = math_multiplets(t.QN, shell.size(), [](const Invar &) { return 1; });
  const auto nkey = [](const double x) { return int(std::lround(2 * x)); };
  search_assignment(
     shell, t.In, mm,
     [&](const std::size_t i) {
       auto k = qns(t.QN[i]);
       for (std::size_t ch = 0; ch < 2; ++ch) k.push_back(nkey(t.diag.count({i, ch}) ? t.diag.at({i, ch}) : 0.0));
       return k;
     },
     [&](const std::size_t i) {
       auto k = qns(shell.qn(i));
       for (std::size_t ch = 0; ch < 2; ++ch) k.push_back(nkey(shell.occupancy(i, ch)));
       return k;
     },
     [&](const std::vector<std::size_t> &perm) { return qszlr_compare(shell, t, perm); });
}

void check_spu1lr(const std::size_t K) {
  const auto shell = spu1lr_shell(K);
  const auto t = spu1lr_math(K);
  const auto mm = math_multiplets(t.QN, shell.size(), [](const Invar &) { return 1; });
  const auto nkey = [](const double x) { return int(std::lround(2 * x)); };
  search_assignment(
     shell, t.In, mm,
     [&](const std::size_t i) {
       auto k = qns(t.QN[i]);
       for (std::size_t ch = 0; ch < K; ++ch) k.push_back(nkey(t.diag.count({i, ch}) ? t.diag.at({i, ch}) : 0.0));
       return k;
     },
     [&](const std::size_t i) {
       auto k = qns(shell.qn(i));
       for (std::size_t ch = 0; ch < K; ++ch) k.push_back(nkey(shell.occupancy(i, ch)));
       return k;
     },
     [&](const std::vector<std::size_t> &perm) { return spu1lr_compare(K, shell, t, perm); });
}

TEST(SU2Shell, SPU1LROneChannel) { check_spu1lr(1); }
TEST(SU2Shell, SPU1LRTwoChannels) { check_spu1lr(2); }

void check_su2(const std::size_t K) {
  const auto shells = su2_shells(K);
  for (std::size_t i = 1; i <= shells[0].size(); ++i)
    ASSERT_TRUE(shells[0].in(i) == shells[1].in(i) && shells[0].qn(i) == shells[1].qn(i));
  const auto t = su2_math(K);
  const auto mm = math_multiplets(t.QN, shells[0].size(), [](const Invar &q) { return q.getqn(0); });
  search_assignment(shells[0], t.In, mm, [&t](const std::size_t i) { return qns(t.QN[i]); }, [&](const std::size_t i) { return qns(shells[0].qn(i)); },
                    [&](const std::vector<std::size_t> &perm) { return su2_compare(K, shells, perm); });
}

TEST(SU2Shell, SU2OneChannel) { check_su2(1); }
TEST(SU2Shell, SU2TwoChannels) { check_su2(2); }

TEST(SU2Shell, DBLSU2) { check_dblsu2(true); }

TEST(SU2Shell, DBLISOSZ) {
  const auto shells = dblsu2_shells(true);
  for (std::size_t i = 1; i <= shells[0].size(); ++i)
    ASSERT_TRUE(shells[0].in(i) == shells[1].in(i) && shells[0].qn(i) == shells[1].qn(i));
  const auto t = dblisosz_math();
  const auto mm = math_multiplets(t.QN, shells[0].size(), [](const Invar &q) { return q.getqn(0) * q.getqn(1); });
  search_assignment(shells[0], t.In, mm, [&t](const std::size_t i) { return qns(t.QN[i]); }, [&](const std::size_t i) { return qns(shells[0].qn(i)); },
                    [&](const std::vector<std::size_t> &perm) { return dblisosz_compare(shells, perm); });
}

TEST(SU2Shell, DBLQSZ) {
  const auto shell = dblqsz_shell();
  QslrTables t{std::vector<Invar>(17), {}, {}};
  {
    t.QN = t.In;
    auto &In = t.In;
    auto &QN = t.QN;
#define DIAG(i, ch, number) t.diag[{i, ch}] = number
#include "dblqsz/dblqsz-2ch-In2.dat"
#include "dblqsz/dblqsz-2ch-QN.dat"
#include "dblqsz/dblqsz-2ch-diag.dat"
#undef DIAG
  }
  const auto mm = math_multiplets(t.QN, shell.size(), [](const Invar &) { return 1; });
  search_assignment(shell, t.In, mm, [&t](const std::size_t i) { return qns(t.QN[i]); }, [&](const std::size_t i) { return qns(shell.qn(i)); },
                    [&](const std::vector<std::size_t> &perm) { return dblqsz_compare(shell, t, perm); });
}

// QSTZ and QSZTZ (three channels with orbital charges +1, 0, -1): same combinations (In, QN) as the Mathematica tables.
// Degenerate multiplets make the basis non-unique; the coefficients are checked by test/unit/recalc (QSTZ triplets)
// and the convention tests (conv_doublet_3ch_QSTZ1, conv_spinresolved_3ch_QSZTZ*).
TEST(SU2Shell, QSTZ_QSZTZ_combinations) {
  using namespace AbelianShell;
  auto qstz = SU2Shell::spin_spec(3, true);
  qstz.abelian = {number(0) + (-1.0) * number(2)};
  const SU2Shell::Shell shells[2] = {SU2Shell::Shell(3, qstz),
                                     SU2Shell::Shell(3, SU2Shell::Spec{{}, {2.0 * (spinz(0) + spinz(1) + spinz(2)), number(0) + (-1.0) * number(2)}, true, true, false, {}, true, {}, -1})};
  for (int k = 0; k < 2; ++k) {
    std::vector<Invar> In(65), QN(65);
    if (k == 0) {
#include "qstz/qstz-In2.dat"
#include "qstz/qstz-QN.dat"
    } else {
#include "qsztz/qsztz-In2.dat"
#include "qsztz/qsztz-QN.dat"
    }
    std::multiset<std::pair<std::vector<int>, std::vector<int>>> math, runtime;
    for (std::size_t i = 1; i <= 64; ++i) {
      math.insert({qns(In[i]), qns(QN[i])});
      runtime.insert({qns(shells[k].in(i)), qns(shells[k].qn(i))});
    }
    EXPECT_EQ(math, runtime) << (k == 0 ? "QSTZ" : "QSZTZ");
  }
}

// QST (orbital SU(2) of three channels, label T): same combinations (In, QN) as the Mathematica tables.
TEST(SU2Shell, QST_combinations) {
  const SU2Shell::Shell shell(3, SU2Shell::Orbital::spec(true));
  std::vector<Invar> In(65), QN(65);
#include "qst/qst-In2.dat"
#include "qst/qst-QN.dat"
  std::multiset<std::pair<std::vector<int>, std::vector<int>>> math, runtime;
  for (std::size_t i = 1; i <= 64; ++i) {
    math.insert({qns(In[i]), qns(QN[i])});
    runtime.insert({qns(shell.in(i)), qns(shell.qn(i))});
  }
  EXPECT_EQ(math, runtime);
}

// QJ (total angular momentum of three p-like channels): same combinations (In, QN) as the Mathematica tables.
TEST(SU2Shell, QJ_combinations) {
  const SU2Shell::Shell shell(3, SU2Shell::QJ::spec());
  std::vector<Invar> In(65), QN(65);
#include "qj/qj-In2.dat"
#include "qj/qj-QN.dat"
  std::multiset<std::pair<std::vector<int>, std::vector<int>>> math, runtime;
  for (std::size_t i = 1; i <= 64; ++i) {
    math.insert({qns(In[i]), qns(QN[i])});
    runtime.insert({qns(shell.in(i)), qns(shell.qn(i))});
  }
  EXPECT_EQ(math, runtime);
}
