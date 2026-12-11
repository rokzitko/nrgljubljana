#ifndef _read_input_hpp_
#define _read_input_hpp_

#include <algorithm>
#include <cctype>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdlib>
#include <fstream>
#include <ios>
#include <istream>
#include <memory>
#include <ostream>
#include <sstream>
#include <string>
#include <string_view>
#include <iostream>
#include <stdexcept>
#include <tuple>
#include <utility>

#include "traits.hpp"
#include "constants.hpp"
#include "symmetry.hpp"
#include "params.hpp"
#include "eigen.hpp"
#include "operators.hpp"
#include "doublet_transfer.hpp"
#include "floquet.hpp"
#include "coef.hpp"
#include "chain-length.hpp"
#include "tridiag.hpp"
#include "mk_sym.hpp"
#include "symplectic.hpp"

#include <fmt/format.h>

namespace NRG {

struct DataHeader {
  std::string symtype;
  size_t channels;
  size_t Nmax;
  size_t nsubs;
  int sp_convention = 0;
};

inline auto read_data_header(std::istream &fdata, const int expected_version = 9) {
  std::string sym_string;
  int dataversion = -1;
  int sp_convention = 0;
  while (fdata.peek() == '#') {
    fdata.ignore();
    if (fdata.peek() == '!') {
      fdata.ignore();
      fdata >> dataversion;
    } else {
      std::string line;
      std::getline(fdata, line);
      if (line.starts_with(" sp_convention "))
        sp_convention = from_string<int>(strip_whitespace(line.substr(15)));
      if (const auto pos = line.find("symtype", 1); pos != std::string::npos) {
        if (const auto p = line.find_last_of(" \t"); p != std::string::npos && p < line.size() - 1)
          sym_string = line.substr(p + 1);
      }
    }
    if (fdata.peek() == '\n') fdata.ignore();
  }
  my_assert(dataversion == expected_version);
  return DataHeader{sym_string, read_one<size_t>(fdata), read_one<size_t>(fdata), read_one<size_t>(fdata), sp_convention};
}

// Determine Nmax & Nlen, taking into account P.substeps. Must be called after the
// tridiagonalization routines if not using the tables in the data file.
template<scalar S>
void determine_Nmax_Nlen(const Coef<S> &coef, const size_t Nmax0, Params &P) { // Params is non-const !
  const auto length_coef_table = coef.xi.max(0); // all channels have the same nr. of coefficients
  my_assert(length_coef_table == Nmax0); // check consistency
  P.Nmax = !P.substeps ? Nmax0 : P.channels * Nmax0;
  P.Nlen = P.Nmax;
  if (!P.silent) std::cout << "\nlength_coef_table=" << length_coef_table << " Nmax0=" << Nmax0 << " Nmax=" << P.Nmax << "\n\n";
  my_assert(P.Nlen < MAX_NDX);
}

// The pairing (delta) and anomalous-hopping (kappa) coefficients of the 'Z' block enter the Hamiltonian only for
// symmetry types that implement these terms (Symmetry::uses_pairing(), Symmetry::uses_anomalous_hopping()). Any
// nonzero value would otherwise be ignored without notice. As for gap and globalh, only a literal zero is accepted.
template<scalar S>
void validate_pairing_coefficients(const Coef<S> &coef, const Symmetry<S> &Sym, const Params &P) {
  const auto check = [&P](const set_of_coef_tables<S> &table, const std::string_view name, const bool used) {
    if (used) return;
    for (size_t ch = 0; ch < table.nr_tabs(); ++ch)
      for (size_t n = 0; n <= table.max(ch); ++n)
        if (std::abs(table(n, ch)) != 0.0)
          throw std::invalid_argument(fmt::format("symtype={} does not support {} coefficients, but the data file has a nonzero "
                                                  "value in coefficient set {} at index {}.", P.symtype.value(), name, ch, n));
  };
  check(coef.delta, "pairing (delta)", Sym.uses_pairing());
  check(coef.kappa, "anomalous hopping (kappa)", Sym.uses_anomalous_hopping());
}

template<scalar S>
void validate_equal_bath_chains(const Coef<S> &coef, const Params &P) {
  const auto &symtype = P.symtype.value();
  if (symtype != "QST" && symtype != "QSTZ" && symtype != "QSZTZ" && symtype != "QJ") return;
  const auto requirement = fmt::format("{}: only equal normalized bath chains (xi/zeta) are supported", symtype);
  const auto tables = {std::pair{"xi", &coef.xi}, std::pair{"zeta", &coef.zeta}};
  // These runtimes reuse channel 0 for all three orbitals; other coefficient arrays are not used.
  for (const auto &[name, table] : tables) {
    if (table->nr_tabs() < 3)
      throw std::invalid_argument(fmt::format("{}; missing {} channel {} at coefficient index 0.", requirement, name, table->nr_tabs()));
    for (size_t ch = 0; ch < 3; ++ch) {
      if (table->max(ch) != table->max(0))
        throw std::invalid_argument(fmt::format("{}; {} channel {} has length {}, channel 0 has length {} "
                                               "(first unmatched coefficient index {}).",
                                               requirement, name, ch, table->max(ch) + 1, table->max(0) + 1,
                                               std::min(table->max(ch), table->max(0)) + 1));
      // max() is the last valid index, not the number of coefficients.
      for (size_t n = 0; n <= table->max(0); ++n) {
        const auto value = (*table)(n, ch);
        if (!std::isfinite(std::real(value)) || !std::isfinite(std::imag(value)))
          throw std::invalid_argument(fmt::format("{}; nonfinite {} channel {} at coefficient index {}.", requirement, name, ch, n));
      }
    }
  }
  constexpr double tolerance = 1e-12;
  const auto norm = [](const auto value) { return std::max(std::abs(std::real(value)), std::abs(std::imag(value))); };
  for (const auto &[name, table] : tables)
    for (size_t ch = 1; ch < 3; ++ch)
      for (size_t n = 0; n <= table->max(0); ++n) {
        const auto reference = (*table)(n, 0), value = (*table)(n, ch);
        auto scale = std::max(norm(reference), norm(value));
        if (table == &coef.zeta) {
          // DIAG uses zeta(N+1) alongside xi(N): allow onsite roundoff on that local scale, with no absolute floor.
          const auto k = std::min(n == 0 ? 0 : n - 1, coef.xi.max(0));
          scale = std::max({scale, norm(coef.xi(k, 0)), norm(coef.xi(k, ch))});
        }
        if (norm(value - reference) > tolerance * scale)
          throw std::invalid_argument(fmt::format("{}; {} channel {} differs from channel 0 at coefficient index {}.",
                                                 requirement, name, ch, n));
      }
}

// The symplectic hopping contracts all channels and both Nambu components.
// Any coefficient that distinguishes them must be rejected before iteration.
template<scalar S>
void validate_symplectic_chain(const Coef<S> &coef, const Params &P, const size_t Nmax) {
  if (!is_symplectic(P.symtype.value())) return;
  if (coef.xi.nr_tabs() != P.channels || coef.zeta.nr_tabs() != P.channels)
    throw std::invalid_argument("Symplectic symmetry requires xi/zeta for each channel");
  for (const auto ch : range0(P.channels)) {
    if (coef.xi.max(ch) != Nmax || coef.zeta.max(ch) != Nmax)
      throw std::invalid_argument("Symplectic xi/zeta lengths must match the data header");
    for (size_t n = 0; n <= Nmax; ++n) {
      const auto t = coef.xi(n,ch);
      if (!std::isfinite(std::real(t)) || std::imag(t) != 0. || t != coef.xi(n,0))
        throw std::invalid_argument(fmt::format("Symplectic symmetry requires identical real hoppings (channel {}, index {})", ch, n));
      if (coef.zeta(n,ch) != S{})
        throw std::invalid_argument(fmt::format("Symplectic symmetry requires zero onsite energy (channel {}, index {})", ch, n));
    }
  }
}

inline void validate_symplectic_options(const Params &P) {
  if (!is_symplectic(P.symtype.value())) return;
  if (P.Ninit.value() != 0 || P.substeps ||
      (!P.matrix_chain_requested() && (P.tri != "old" || P.rungs || P.pol2x2 || P.polarized)))
    throw std::invalid_argument("Symplectic symmetry requires the site-zero seed and an unpolarized, channel-symmetric chain (tri=old)");
  const bool local_ops = !P.ops.value().empty() || !P.specs.value().empty();
  if (P.dm || P.discarded_weight_sweep() || P.floquet || !P.project.value().empty() || P.checksumrules ||
      (local_ops && P.symtype != "SP2KSZ") || !P.specd.value().empty() || !P.spect.value().empty() ||
      !P.specq.value().empty() || !P.specot.value().empty() || P.susceptibility_requested() || P.transport_requested())
    throw std::invalid_argument("Symplectic symmetry supports energy flows, shell thermodynamics and SP2KSZ longitudinal singlets in forward NRG. "
                                "Disable density-matrix, projection, Floquet and unsupported operator requests.");
  std::istringstream names(P.ops.value());
  for (std::string op; names >> op;)
    if (op != "Sz_imp" && op != "Qzz_imp") throw std::invalid_argument("Unsupported SP2KSZ impurity operator: " + op);
  if (!P.specs.value().empty() && !P.finite && !P.finitemats)
    throw std::invalid_argument("SP2KSZ singlet spectra require finite=true or finitemats=true");
}

template<scalar S>
class InputData {
private:
  static auto read_next_block(std::istream &fdata) {
    while (!fdata.eof() && std::isspace(fdata.peek())) fdata.get();
    char ch = char(fdata.get());
    std::string opname;
    std::getline(fdata, opname);
    return std::make_pair(ch, opname);
  }

  void initialize_symmetry(Params &P, const DataHeader &header) {
    my_assert(header.symtype == P.symtype.value());
    validate_symplectic_options(P);
    if (is_symplectic(header.symtype) && header.sp_convention != Symplectic::convention)
      throw std::invalid_argument("Unsupported symplectic basis convention. Regenerate data with instantiate --spin1-kondo.");
    Sym = set_symmetry<S>(P, header.symtype, header.channels);
  }

  void read_seed_data(std::istream &fdata, const DataHeader &header, Params &P) {
    diag = DiagInfo<S>(fdata, header.nsubs, P);
    if (is_symplectic(header.symtype))
      for (const auto &[sector, eig] : diag)
        if (!Sym->Invar_allowed(sector) || !eig.getnrstored() || !std::all_of(eig.values.all_rel().begin(), eig.values.all_rel().end(),
                                                                            [](double e) { return std::isfinite(e); }))
          throw std::invalid_argument("Invalid symplectic seed sector " + sector.name());
    if (!P.silent)
      diag.states_report(Sym->multfnc());
    operators.opch = Opch<S>(fdata, diag, P);
  }

  void read_blocks(std::istream &fdata, Params &P) {
    while (true) {
      const auto [ch, opname] = read_next_block(fdata);
      if (fdata.eof()) break;
      const bool axial_scalar = P.symtype == "SP2KSZ" && ch == 's' && (opname == "Sz_imp" || opname == "Qzz_imp");
      if (is_symplectic(P.symtype.value()) && !axial_scalar && ch != '#' && ch != 'e' && ch != 'z' && ch != 'Z' &&
          (!P.matrix_chain_requested() || (ch != 'X' && ch != 'T')))
        throw std::invalid_argument(fmt::format("Unsupported block {} in symplectic data", ch));
      if (ch != '#' && !P.silent) std::cout << "Reading <||" << opname << "||> (" << ch << ")" << std::endl;
      switch (ch) {
      case '#':
        break;
      case 'e': GS_energy = read_one<double>(fdata); break;
      case 's': {
        if (axial_scalar && operators.ops.contains(opname)) throw std::invalid_argument("Duplicate SP2KSZ impurity operator: " + opname);
        auto blocks = MatrixElements<S>(fdata, diag);
        if (axial_scalar)
          for (const auto &[sectors, matrix] : blocks)
            if (sectors.first != sectors.second || !matrix.allFinite() || !matrix.isApprox(matrix.adjoint(), 1e-12))
              throw std::invalid_argument("Invalid Hermitian SP2KSZ scalar block: " + opname);
        operators.ops[opname] = std::move(blocks);
        break;
      }
      case 'p': operators.opsp[opname] = MatrixElements<S>(fdata, diag); break;
      case 'g': operators.opsg[opname] = MatrixElements<S>(fdata, diag); break;
      case 'd': operators.opd[opname]  = MatrixElements<S>(fdata, diag); break;
      case 't': operators.opt[opname]  = MatrixElements<S>(fdata, diag); break;
      case 'o': operators.opot[opname] = MatrixElements<S>(fdata, diag); break;
      case 'q': operators.opq[opname]  = MatrixElements<S>(fdata, diag); break;
      case 'z':
        coef.xi.read(fdata, P.channels, P.coeffactor);
        coef.zeta.read(fdata, P.channels, P.coeffactor);
        break;
      case 'Z':
        coef.delta.read(fdata, P.channels, P.coeffactor);
        coef.kappa.read(fdata, P.channels, P.coeffactor);
        break;
      case 'X':
        coef.xiR.read(fdata, P.channels, P.coeffactor);
        coef.zetaR.read(fdata, P.channels, P.coeffactor);
        break;
      case 'T':
        coef.ep.read(fdata, P.channels, P.coeffactor);
        coef.em.read(fdata, P.channels, P.coeffactor);
        coef.u0p.read(fdata, P.channels, P.coeffactor);
        coef.u0m.read(fdata, P.channels, P.coeffactor);
        break;
      default: throw std::invalid_argument(fmt::format("Unknown block {} in data file.", ch));
      }
    }
  }

  void load_matrix_chain(Params &P) {
    const auto &filename = P.chain_file.value();
    auto chain = MatrixChain::read(filename, P.symtype.value(), P.channels, P.spin, P.Ninit, P.substeps);
    const auto &header = chain.header;
    const auto equal = [](double a, double b) {
      return std::isfinite(b) && std::abs(a-b) <= 1e-13 * std::max(std::abs(a), std::abs(b));
    };
    if (!equal(header.z, P.z) || !equal(header.lambda, P.Lambda) || !equal(header.band, P.bandrescale))
      throw std::invalid_argument(filename + ": z, Lambda and bandrescale must match param.");
    const auto last = resolve_wilson_chain_length(P.matrix_chain_length_parameters, header.last);
    if (last > header.last)
      throw std::invalid_argument(fmt::format("{}: requested final site {}, but the chain ends at {}.", filename, last, header.last));
    if (last <= P.Ninit.value())
      throw std::invalid_argument(filename + ": requested final site must be greater than Ninit.");
    const auto steps = P.substeps ? P.channels : std::size_t{1};
    if (!steps || last > (MAX_NDX-1) / steps)
      throw std::invalid_argument(filename + ": matrix chain exceeds the supported number of iterations.");
    if constexpr (!is_complex<S>::value) {
      if (header.complex) throw std::invalid_argument(filename + ": complex matrix chain requires complex solver arithmetic.");
    } else {
      const auto eigensolver = P.diag.value();
      if (eigensolver == "dsyev" || eigensolver == "dsyevd" || eigensolver == "dsyevr") P.diag = "zheev" + eigensolver.substr(5);
      if (eigensolver == "cuda_dsyevd") P.diag = "cuda_zheevd";
    }
    P.Nmax = P.Nlen = last * steps;
    coef.matrix_chain = std::move(chain);
    P.validate_after_data_file();
    if (!P.silent)
      fmt::print("Reading Wilson coefficients from {} (last site {}). Legacy chain settings and tables in data are overridden.\n", filename, last);
  }

  void finalize_coefficients(Params &P, const DataHeader &header) {
    if (P.matrix_chain_requested()) return load_matrix_chain(P);
    if (std::string(P.tri) == "cpp") Tridiag<S>(coef, header.Nmax, P);
    validate_pairing_coefficients(coef, *Sym, P);
    validate_equal_bath_chains(coef, P);
    validate_symplectic_chain(coef, P, header.Nmax);
    determine_Nmax_Nlen(coef, header.Nmax, P);
    P.validate_after_data_file();
  }

  void read(std::istream &fdata, Params &P) {
    const auto header = read_data_header(fdata);
    initialize_symmetry(P, header);
    read_seed_data(fdata, header, P);
    read_blocks(fdata, P);
    if (P.symtype == "SP2KSZ") {
      std::istringstream names(P.ops.value()), pairs(P.specs.value());
      for (std::string op; names >> op;)
        if (!operators.ops.contains(op)) throw std::invalid_argument("Missing seed operator " + op + "; regenerate data with instantiate --spin1-kondo");
      for (std::string pair; pairs >> pair;) {
        const auto sep = pair.find('-');
        if (sep == std::string::npos || !operators.ops.contains(pair.substr(0,sep)) || !operators.ops.contains(pair.substr(sep+1)))
          throw std::invalid_argument("Unknown SP2KSZ correlator " + pair + "; include both operators in ops and regenerate data");
      }
    }
    operators.doublet_masks = doublet_transfer::seed_masks<S>(operators.opd, P, [this](const auto &name, const auto &seed) {
      return Sym->doublet_transfer_mask(name, seed);
    });
    if (P.floquet)
      P.set_floquet_mode_bounds(validate_floquet_mode_operator(diag, operators));
    finalize_coefficients(P, header);
  }
public:
  std::shared_ptr<Symmetry<S>> Sym;
  DiagInfo<S> diag;
  Operators<S> operators;
  Coef<S> coef;
  double GS_energy = 0.0;
  InputData(Params &P, std::istream &fdata) : coef(P) {
    read(fdata, P);
  }
  InputData(Params &P, const std::string &filename = "data") : coef(P) {
    std::ifstream fdata(filename);
    if (!fdata) throw std::runtime_error(fmt::format("Can't load initial data from {}.", filename));
    read(fdata, P);
  };
};

} // namespace

#endif
