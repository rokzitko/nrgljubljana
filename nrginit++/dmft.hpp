#ifndef NRGLJUBLJANA_INIT_DMFT_HPP
#define NRGLJUBLJANA_INIT_DMFT_HPP

#include "expression.hpp"
#include "nrgchain/nrgchain.hpp"

#include <cstddef>

namespace NRG::Initializer {

struct DmftStar {
  Tools::NrgChain::StarData star;
  double theta;
};

DmftStar discretize_dmft_star(const Wolfram::Expression &gamma, std::size_t channel, double lambda, double z, unsigned mmax,
                             double checksum_tolerance, Tools::NrgChain::FlatBandDiscretization scheme);
void set_cosine_z_poles(Tools::NrgChain::StarData &star, double lambda, double z, const Wolfram::Location &location);

} // namespace NRG::Initializer

#endif
