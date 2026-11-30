#ifndef NRG_SPIN1_KONDO_HPP
#define NRG_SPIN1_KONDO_HPP

#include <cstddef>
#include <iosfwd>

namespace NRG {

class Params;

struct Spin1Kondo {
  size_t channels;
  double jz;
  double jperp;
  double anisotropy;
  bool bath_only;
  bool complex_data;
};

// Writes the data header, site-zero eigensystem, reduced chain-end fermion
// and (unscaled) seed ground energy. The caller appends the Wilson data.
void write_spin1_kondo_seed(std::ostream &out, Params &P, size_t nmax, const Spin1Kondo &model);

} // namespace NRG
#endif
