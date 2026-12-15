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

// The coupling block V projected onto what the symmetry allows, checked as a hopping onto site 0 (the impurity modes in
// the order of the channels and spins): throws std::invalid_argument, naming the entry, when the projection changes an
// entry by more than 1e-12 of the largest entry of V. The solver does not read V; this is the check of the seed.
[[nodiscard]] Matrix check_coupling(const Matrix &coupling, const std::string &filename, const std::string &symmetry,
                                    std::size_t channels, std::size_t spins, bool substeps);

} // namespace NRG::MatrixChain

#endif
