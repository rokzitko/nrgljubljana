#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

#include "abelian-cran.hpp"

namespace NRG {

// Fermion parity of each of two channels: Z_2 x Z_2 symmetry for two channels with superconducting pairing and
// arbitrary spin interactions, but no tunneling between the channels. The coefficient tables are generated at run
// time (abelian-cran.hpp, abelian_shell.hpp); the Mathematica tables in coefnew/pp are the reference for
// test/unit/symmetry/abelian_shell.cpp.
template<typename SC>
class SymmetryPP : public SymmetryCRAN<SC> {
  public:
   SymmetryPP(const Params &P) : SymmetryCRAN<SC>(P, AbelianShell::Kind::PP, Invar(1, 1), Invar(-1, 1), true) {
     initInvar({
       {"Pa", multiplicative}, // fermion parity in channel a
       {"Pb", multiplicative}  // fermion parity in channel b
     });
   }

  bool triangle_inequality(const Invar &I1, const Invar &I2, const Invar &I3) const override {
    return z2_equality(I1.get("Pa"), I2.get("Pa"), I3.get("Pa")) && z2_equality(I1.get("Pb"), I2.get("Pb"), I3.get("Pb"));
  }

  // A fermion operator of channel a (b) changes the parity Pa (Pb).
  [[nodiscard]] Invar fermion_qn(const std::size_t ch) const override { return ch == 0 ? Invar(-1, 1) : Invar(1, -1); }

  // The parity labels of a doublet operator are not determined by the symmetry type.
  MatrixElements<SC> recalc_doublet(const DiagInfo<SC> &, const SubspaceStructure &, const MatrixElements<SC> &) const override {
    throw std::invalid_argument("Symmetry type PP does not support doublet operators.");
  }
};

}
