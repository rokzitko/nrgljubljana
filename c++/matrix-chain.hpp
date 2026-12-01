#ifndef _matrix_chain_hpp_
#define _matrix_chain_hpp_

#include <array>
#include <complex>
#include <string>
#include <vector>

#include "traits.hpp"

namespace NRG::MatrixChain {

using Complex = std::complex<double>;
using Matrix = EigenMatrix<Complex>;

struct Header {
  unsigned modes, last;
  double z, lambda, band;
  bool complex;
  unsigned version;
};

struct Chain {
  Header header;
  std::vector<Matrix> onsite, hopping, pairing, anomalous;
};

[[nodiscard]] Header read_header(const std::string &filename);
[[nodiscard]] Chain read(const std::string &filename, const std::string &symmetry, std::size_t channels, std::size_t spins,
                         std::size_t seed_site, bool substeps);

} // namespace NRG::MatrixChain

#endif
