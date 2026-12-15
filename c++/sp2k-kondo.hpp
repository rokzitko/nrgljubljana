#ifndef NRG_SP2K_KONDO_HPP
#define NRG_SP2K_KONDO_HPP

#include <cstddef>
#include <complex>
#include <iosfwd>
#include <vector>

namespace NRG {

class Params;

struct SP2KKondo {
  size_t channels;
  double jz;
  double jperp;
  double anisotropy;
  bool bath_only;
  bool complex_data;
  double field = 0.; // local Zeeman energy, +B S_z
  int twice_spin = 2;
  double quartic = 0.; // D4 S_z^4
  std::vector<double> exchange{}; // one isotropic coupling per group in SP2KGSU2 and SP2KGSZ
  double rhombic = 0., bx = 0., by = 0.;
  std::vector<std::complex<double>> spin_matrix{}; // additional local term in ascending m order
};

// Writes the data header, site-zero eigensystem, reduced chain-end fermion,
// requested impurity operators and unscaled ground energy. The caller appends the Wilson data.
void write_sp2k_kondo_seed(std::ostream &out, Params &P, size_t nmax, const SP2KKondo &model);

} // namespace NRG
#endif
