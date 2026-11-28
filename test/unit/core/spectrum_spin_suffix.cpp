#include <gtest/gtest.h>

#include <stdexcept>
#include <string>

#include <core.hpp>

namespace {
using namespace NRG;

// Symmetry types that conserve S_z but not S (Symmetry::isfield()) compute the doublet spectra per spin only. An
// unsuffixed name of a pair of doublet operators would produce no output, so it is rejected.
template <typename F> void with_spectrum(const std::string &symtype, F set, const std::string &names, const bool throws) {
  Params P;
  set(P) = names;
  auto Sym = set_symmetry<double>(P, symtype, 1);
  Operators<double> a;
  a.opd["A"] = {};
  a.opd["B"] = {};
  a.ops["n"] = {};
  MemTime mt;
  SCOPED_TRACE(symtype + ": " + names);
  if (throws)
    EXPECT_THROW(Oprecalc<double>(RUNTYPE::NRG, a, Sym, mt, P), std::invalid_argument);
  else
    EXPECT_NO_THROW(Oprecalc<double>(RUNTYPE::NRG, a, Sym, mt, P));
}

TEST(SpectrumSpinSuffix, FieldTypesRequireSpinSuffix) {
  const auto specd = [](Params &P) -> param<std::string> & { return P.specd; };
  const auto specgt = [](Params &P) -> param<std::string> & { return P.specgt; };
  const auto speci1t = [](Params &P) -> param<std::string> & { return P.speci1t; };
  const auto speci2t = [](Params &P) -> param<std::string> & { return P.speci2t; };
  with_spectrum("QSZ", specd, "A-A", true);
  with_spectrum("QSZ", specd, "A-A-u B-A-d", false);
  with_spectrum("QSZ", specd, "A-B-u A-B", true);
  with_spectrum("QSZ", specgt, "A-A", true);
  with_spectrum("QSZ", speci1t, "A-A", true);
  with_spectrum("QSZ", speci2t, "A-A", true);
  // Names that are not pairs of doublet operators are not checked here.
  with_spectrum("QSZ", specd, "n-n X-Y", false);
  // Types with SU(2) spin symmetry use the unsuffixed names.
  with_spectrum("QS", specd, "A-A", false);
  with_spectrum("QS", specgt, "A-A", false);
}

} // namespace
