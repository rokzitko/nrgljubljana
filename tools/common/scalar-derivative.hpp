#ifndef NRGLJUBLJANA_TOOLS_SCALAR_DERIVATIVE_HPP
#define NRGLJUBLJANA_TOOLS_SCALAR_DERIVATIVE_HPP

#include <Eigen/Core>

#include "params.hpp"
#include "z_stencil.hpp"

#include <cmath>
#include <complex>
#include <filesystem>
#include <iomanip>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <vector>

namespace NRG::Tools {

inline void write_scalar_seed_derivatives(std::ostream &out, const std::filesystem::path &data, const Params &params,
                                          const std::size_t channels, const std::size_t nmax, const auto &matrices) {
  out << std::setprecision(std::numeric_limits<double>::max_digits10) << "NRGLJUBLJANA-DHDZ 1\n"
      << checkpoint_file_fingerprint(data.string()) << ' ' << params.z.value() << ' ' << params.Lambda.value() << ' '
      << params.bandrescale.value() << ' ' << params.symtype.value() << ' ' << channels << ' ' << nmax
      << "\nseed " << matrices.size() << '\n';
  for (const auto &[sector, matrix] : matrices) {
    if (!matrix.allFinite()) throw std::invalid_argument("Nonfinite seed Hamiltonian derivative");
    out << sector << ' ' << matrix.rows() << '\n';
    for (::Eigen::Index row = 0; row < matrix.rows(); ++row)
      for (::Eigen::Index column = 0; column < matrix.cols(); ++column)
        out << std::real(matrix(row, column)) << ' ' << std::imag(matrix(row, column)) << '\n';
  }
}

template<typename Channel>
void write_scalar_chain_derivatives(std::ostream &out, const std::size_t nmax, const ZStencil &stencil,
                                    const std::vector<Channel> &base, const std::vector<Channel> &first,
                                    const std::vector<Channel> &second) {
  out << "chain\n";
  for (const auto table : {&Channel::xi, &Channel::zeta})
    for (std::size_t channel = 0; channel < base.size(); ++channel) {
      out << nmax << '\n';
      const auto &a = base[channel].*table;
      const auto &b = first.at(channel).*table;
      const auto &c = second.at(channel).*table;
      for (std::size_t site = 0; site <= nmax; ++site) {
        const auto value = stencil.derivative(std::real(a.at(site)), std::real(b.at(site)), std::real(c.at(site)));
        if (!std::isfinite(value)) throw std::invalid_argument("Nonfinite scalar Wilson chain derivative");
        out << value << '\n';
      }
    }
}

} // namespace NRG::Tools

#endif
