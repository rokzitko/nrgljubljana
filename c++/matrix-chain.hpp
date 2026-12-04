#ifndef _matrix_chain_hpp_
#define _matrix_chain_hpp_

#include <array>
#include <complex>
#include <iosfwd>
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
  Matrix coupling; // V 0 in the physical modes, empty if the file has none
};

[[nodiscard]] Header read_header(const std::string &filename);
[[nodiscard]] Chain read(const std::string &filename, const std::string &symmetry, std::size_t channels, std::size_t spins,
                         std::size_t seed_site, bool substeps);
[[nodiscard]] Chain read_derivative(std::istream &input, Header header, const std::string &symmetry,
                                    std::size_t channels, std::size_t spins, std::size_t seed_site, bool substeps,
                                    bool allow_complex);

} // namespace NRG::MatrixChain

#endif
