#ifndef _read_input_hpp_
#define _read_input_hpp_

#include <algorithm>
#include <cctype>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <ios>
#include <istream>
#include <memory>
#include <numeric>
#include <optional>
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
#include "impurity_subsystem.hpp"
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
  std::string sp_groups;
  std::optional<ImpuritySubsystem> impurity;
};

inline auto read_data_header(std::istream &fdata, const int expected_version = 9) {
  std::string sym_string;
  std::string sp_groups;
  std::optional<ImpuritySubsystem> impurity;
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
      if (line.starts_with(" sp_groups ")) {
        if (!sp_groups.empty()) throw std::invalid_argument("Duplicate sp_groups header");
        sp_groups = line.substr(11);
      }
      if (line.starts_with(ImpuritySubsystem::header)) {
        if (impurity) throw std::invalid_argument("Duplicate impurity_entanglement header in data");
        impurity = ImpuritySubsystem::parse(line.substr(ImpuritySubsystem::header.size()));
      }
      if (const auto pos = line.find("symtype", 1); pos != std::string::npos) {
        if (const auto p = line.find_last_of(" \t"); p != std::string::npos && p < line.size() - 1)
          sym_string = line.substr(p + 1);
      }
    }
    if (fdata.peek() == '\n') fdata.ignore();
  }
  if (dataversion != expected_version)
    throw std::invalid_argument(fmt::format("data has format version {}, expected {}. Generate it with the same release as nrg.",
                                            dataversion, expected_version));
  return DataHeader{sym_string, read_one<size_t>(fdata), read_one<size_t>(fdata), read_one<size_t>(fdata), sp_convention, sp_groups, impurity};
}

// Determine Nmax & Nlen, taking into account P.substeps. Must be called after the
// tridiagonalization routines if not using the tables in the data file.
template<scalar S>
void determine_Nmax_Nlen(const Coef<S> &coef, const size_t Nmax0, Params &P) { // Params is non-const !
  const auto length_coef_table = coef.xi.max(0); // all channels have the same nr. of coefficients
  if (length_coef_table != Nmax0)
    throw std::invalid_argument(fmt::format("The last index in the tables of Wilson-chain coefficients is {}, expected {}. Use the same tri in param "
                                            "as for the generation of data, or generate data again.", length_coef_table, Nmax0));
  P.Nmax = !P.substeps ? Nmax0 : P.channels * Nmax0;
  P.Nlen = P.Nmax;
  if (!P.silent) std::cout << "\nlength_coef_table=" << length_coef_table << " Nmax0=" << Nmax0 << " Nmax=" << P.Nmax << "\n\n";
  if (P.Nlen >= MAX_NDX)
    throw std::invalid_argument(fmt::format("The calculation has {} iterations, the maximum is {}. Shorten the chain{}.", P.Nlen, MAX_NDX - 1,
                                            P.substeps ? "; with substeps=true each channel counts as an iteration" : ""));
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
  const bool spin_mixed = is_spin_mixed_symplectic(P.symtype.value());
  if ((is_grouped_symplectic(P.symtype.value()) || spin_mixed) && P.matrix_chain_requested())
    throw std::invalid_argument(P.symtype.value() + " requires a scalar Wilson chain");
  if (spin_mixed && (!P.spect.value().empty() || !P.specd.value().empty() || P.transport_requested()))
    throw std::invalid_argument(P.symtype.value() + " supports specs for symmetry-preserving impurity operators");
  if (P.symtype == "SP2KGSZ" && !P.spect.value().empty())
    throw std::invalid_argument("Use specs for the longitudinal SP2KGSZ spin operators");
  if (P.Ninit.value() != 0 || P.substeps ||
      (!P.matrix_chain_requested() && ((P.tri != "old" && P.tri != "rkpw") || P.rungs || P.pol2x2 || P.polarized)))
    throw std::invalid_argument("Symplectic symmetry requires the site-zero seed and an unpolarized, channel-symmetric chain (tri=old or rkpw)");
  const bool axial = P.symtype == "SP2KSZ";
  const bool axial_fdm = axial && (P.fdm || P.fdmmats || P.fdmgt || P.fdmls);
  if ((P.dm && !axial_fdm) || P.need_rho() || P.fdmexpv || !P.tdnrg.value().empty() ||
      P.discarded_weight_sweep() || P.floquet || !P.project.value().empty() || P.checksumrules ||
      (axial && (!P.spect.value().empty() || P.transport_requested() || (axial_fdm && !P.specd.value().empty()))) ||
      !P.specq.value().empty() || !P.specot.value().empty() || P.susceptibility_requested() || !P.speci1t.value().empty() || !P.speci2t.value().empty())
    throw std::invalid_argument("Unsupported symplectic response. Only SP2KSZ bosonic spectra support density-matrix calculations (FDM).");
  if ((!P.specs.value().empty() || !P.spect.value().empty() || !P.specd.value().empty()) && !P.finite && !P.finitemats && !axial_fdm)
    throw std::invalid_argument("Select finite or finitemats for symplectic spectra, or an FDM spectral algorithm for SP2KSZ");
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
    if (header.symtype != P.symtype.value())
      throw std::invalid_argument(fmt::format("param has symtype={}, but data was generated for symtype={}. Correct param or generate data again.",
                                              P.symtype.value(), header.symtype));
    validate_symplectic_options(P);
    if (is_symplectic(header.symtype) && header.sp_convention != Symplectic::convention)
      throw std::invalid_argument("Unsupported symplectic basis convention. Regenerate data with instantiate.");
    if (is_grouped_symplectic(header.symtype)) {
      P.sp_groups = Symplectic::parse_groups(header.sp_groups,header.channels);
      if (const auto it = P.extra_params.find("groups"); it != P.extra_params.end() &&
          Symplectic::parse_groups(it->second,header.channels) != P.sp_groups)
        throw std::invalid_argument("Symplectic groups disagree with data; regenerate with instantiate");
    } else if (!header.sp_groups.empty()) {
      throw std::invalid_argument("sp_groups requires grouped symplectic symmetry");
    }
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

  static void validate_spin_tensor(const MatrixElements<S> &blocks, const std::string &name, const int rank, const size_t channels) {
    for (const auto &[pair, matrix] : blocks) {
      const auto &[bra, ket] = pair;
      const int b = bra.getqn(0), a = ket.getqn(0); // spin multiplicities
      for (const auto i : range1(channels))
        if (bra.getqn(i) != ket.getqn(i)) throw std::invalid_argument("Spin tensor changes the bath irrep: " + name);
      if (!su2_triangle_inequality(b,a,2*rank+1) || (b-a)%2 || !matrix.allFinite())
        throw std::invalid_argument("Invalid SU(2) tensor block: " + name);
      // Hermiticity of T_0 in the physical basis, with CG-normalized reduced elements.
      const double factor = ((std::abs(b-a)/2)%2 ? -1. : 1.) * std::sqrt(double(a)/b);
      const auto reverse = blocks.find({ket,bra});
      if (reverse == blocks.end() || (matrix-factor*reverse->second.adjoint()).norm() > 1e-12*(1.+matrix.norm()))
        throw std::invalid_argument("Non-Hermitian SU(2) tensor: " + name);
    }
  }

  static void check_sp_blocks(const MatrixElements<S> &blocks, const std::string &name, const int spin, const Symplectic::Weight &mu,
                              const int copy, const Params &P, const Symplectic::Coefficients &coefficients, const size_t group = 0) {
    const bool grouped = is_grouped_symplectic(P.symtype.value());
    const auto offset = grouped ? std::accumulate(P.sp_groups.begin(),P.sp_groups.begin()+group,size_t{}) : 0;
    const size_t rank = grouped ? P.sp_groups.at(group) : P.channels;
    const auto first = offset + (P.symtype == "SP2K" ? 0 : 1);
    const auto weight = [first,rank](const Invar &sector) {
      Symplectic::Weight labels{};
      for (const auto i : range0(rank)) labels[i] = sector.getqn(first+i);
      return Symplectic::from_dynkin(labels,int(rank));
    };
    for (const auto &[pair,matrix] : blocks) {
      const auto &[bra,ket] = pair;
      if (grouped)
        for (const auto i : range0(P.channels))
          if ((i < offset || i >= offset+rank) && bra.getqn(i+1) != ket.getqn(i+1))
            throw std::invalid_argument("Symplectic fermion changes a spectator group: " + name);
      const int a = bra.getqn(0), b = ket.getqn(0);
      const bool axial = P.symtype == "SP2KSZ" || P.symtype == "SP2KGSZ";
      const auto transfer = int64_t(a)-b;
      bool allowed = true;
      if (axial) allowed = transfer == spin;
      else if (is_sp_rotation(P.symtype.value())) allowed = (transfer-spin)%4 == 0;
      else if (P.symtype != "SP2K") allowed = su2_triangle_inequality(a,b,spin+1) && (transfer+spin)%2 == 0;
      const auto w = weight(bra), v = weight(ket);
      if (mu[0] > w[0]+v[0]) throw std::invalid_argument("Forbidden symplectic tensor block: " + name);
      const auto product = coefficients.fuse(v,mu);
      const auto it = product.find(w);
      if (!allowed || it == product.end() || copy >= it->second || !matrix.allFinite())
        throw std::invalid_argument("Invalid symplectic tensor block: " + name);
    }
  }

  void read_blocks(std::istream &fdata, Params &P) {
    std::optional<Symplectic::Coefficients> sp;
    const bool grouped = is_grouped_symplectic(P.symtype.value());
    if (grouped) {
      for (const auto g : range0(P.sp_groups.size())) {
        const auto &blocks = operators.opch[g][0];
        if (blocks.empty()) throw std::invalid_argument("Missing symplectic group chain end");
        check_sp_blocks(blocks,"chain end",1,{1},0,P,Symplectic::Coefficients(P.sp_groups[g]),g);
      }
    } else if (is_symplectic(P.symtype.value())) {
      sp.emplace(int(P.channels));
      check_sp_blocks(operators.opch[0][0],"chain end",1,{1},0,P,*sp);
    }
    while (true) {
      const auto [ch, opname] = read_next_block(fdata);
      if (fdata.eof()) break;
      const bool spin_tensor = (P.symtype == "SP2KGSU2" || P.symtype == "SP2KSU2") && (ch == 't' || ch == '5');
      const bool fermion = P.symtype == "SP2KSU2" && ch == 'd';
      if ((sp || grouped) && ch != '#' && ch != 'e' && ch != 'z' && ch != 'Z' && (!P.matrix_chain_requested() || (ch != 'X' && ch != 'T'))) {
        if (ch != 's' && ch != 'r' && !spin_tensor && !fermion)
          throw std::invalid_argument(fmt::format("Unsupported block {} in symplectic data", ch));
        if (!Symplectic::valid_name(opname) || operators.ops.contains(opname) || operators.opt.contains(opname) ||
            operators.opquint.contains(opname) || operators.opd.contains(opname) || operators.tensors.contains(opname))
          throw std::invalid_argument("Invalid or duplicate SP2K operator: " + opname);
      }
      if (ch != '#' && !P.silent) std::cout << "Reading <||" << opname << "||> (" << ch << ")" << std::endl;
      switch (ch) {
      case '#':
        break;
      case 'e': GS_energy = read_one<double>(fdata); break;
      case 'r': {
        if (!sp && !grouped) throw std::invalid_argument("Reduced tensor block requires symplectic symmetry");
        if (is_spin_mixed_symplectic(P.symtype.value())) throw std::invalid_argument("Expected a symmetry-preserving scalar operator: " + opname);
        const int spin = read_one<int>(fdata), parity = read_one<int>(fdata);
        Symplectic::Weight labels{};
        for (const auto i : range0(P.channels)) labels[i] = read_one<int>(fdata);
        const auto mu = grouped ? labels : Symplectic::from_dynkin(labels,int(P.channels));
        const auto copies = read_one<int>(fdata);
        if (grouped && (spin != 1 || parity != -1 || copies != 1))
          throw std::invalid_argument("Expected a grouped symplectic fermion: " + opname);
        if (copies < 0 || (parity != 1 && parity != -1) || (P.symtype == "SP2KSU2" && spin < 0) ||
            std::abs(int64_t(spin)) > std::numeric_limits<int>::max()/4)
          throw std::invalid_argument("Invalid SP2K tensor descriptor: " + opname);
        SpTensor<S> tensor{spin,mu,parity,{}};
        for (int c = 0; c < copies; ++c) {
          const auto &blocks = tensor.copies.emplace_back(fdata,diag);
          if (grouped) {
            const auto g = Symplectic::fundamental_group(mu,P.sp_groups);
            check_sp_blocks(blocks,opname,spin,{1},c,P,Symplectic::Coefficients(P.sp_groups[g]),g);
          } else check_sp_blocks(blocks,opname,spin,mu,c,P,*sp);
        }
        operators.tensors.emplace(opname,std::move(tensor));
        break;
      }
      case 's': {
        auto blocks = MatrixElements<S>(fdata, diag);
        if (sp || grouped)
          for (const auto &[sectors, matrix] : blocks)
            if (sectors.first != sectors.second || !matrix.allFinite() || !matrix.isApprox(matrix.adjoint(), 1e-12))
              throw std::invalid_argument("Invalid Hermitian " + P.symtype.value() + " scalar block: " + opname);
        operators.ops[opname] = std::move(blocks);
        break;
      }
      case 'p': operators.opsp[opname] = MatrixElements<S>(fdata, diag); break;
      case 'g': operators.opsg[opname] = MatrixElements<S>(fdata, diag); break;
      case 'd': {
        auto blocks = MatrixElements<S>(fdata, diag);
        if (fermion) check_sp_blocks(blocks,opname,1,{1},0,P,*sp);
        operators.opd[opname] = std::move(blocks);
        break;
      }
      case 't':
      case '5': {
        if (ch == '5' && !spin_tensor) throw std::invalid_argument("Unsupported spin quintet in data");
        auto &family = ch == 't' ? operators.opt : operators.opquint;
        auto blocks = MatrixElements<S>(fdata, diag);
        if (spin_tensor) validate_spin_tensor(blocks, opname, ch == 't' ? 1 : 2, P.channels);
        family[opname] = std::move(blocks);
        break;
      }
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
    if (P.tri == "cpp") {
      if (coef.em.nr_tabs() == 0)
        throw std::invalid_argument("tri=cpp requires the tables of the discretized band, but data contains the coefficients of the chain. Use the "
                                    "same tri in param as for the generation of data, or generate data again.");
      if (P.tridiag_method == "lanczos") P.preccpp = effective_lanczos_precision(P, header.Nmax);
      Tridiag<S>(coef, header.Nmax, P);
    }
    validate_pairing_coefficients(coef, *Sym, P);
    validate_equal_bath_chains(coef, P);
    validate_symplectic_chain(coef, P, header.Nmax);
    determine_Nmax_Nlen(coef, header.Nmax, P);
    P.validate_after_data_file();
  }

  void prepare_impurity_operators(const DataHeader &header, const Params &P) {
    impurity = header.impurity;
    if (!impurity) {
      if (P.impurity_entanglement)
        throw std::invalid_argument("impurity_entanglement requires data regenerated with nrginit++ and impurity_entanglement=true.");
      return;
    }
    // Share explicitly requested operators. Keep automatically added ones out of custom, spectra and TDNRG.
    const string_token requested(P.ops);
    for (const auto &name : impurity->singlets(*find_symmetry_traits(header.symtype))) {
      const auto it = operators.ops.find(name);
      if (it == operators.ops.end() || it->second.size() != diag.size())
        throw std::invalid_argument("Missing impurity_entanglement operator " + name + "; regenerate data with nrginit++.");
      for (const auto &[sectors, matrix] : it->second)
        if (sectors.first != sectors.second || !matrix.allFinite())
          throw std::invalid_argument("Invalid impurity_entanglement block for " + name);
      if (!requested.find(name)) {
        if (P.impurity_entanglement) operators.impurity.emplace(name, std::move(it->second));
        operators.ops.erase(it);
      }
    }
  }

  void read(std::istream &fdata, Params &P) {
    const auto header = read_data_header(fdata);
    initialize_symmetry(P, header);
    read_seed_data(fdata, header, P);
    read_blocks(fdata, P);
    prepare_impurity_operators(header, P);
    if (is_symplectic(P.symtype.value())) {
      const bool axial = P.symtype == "SP2KSZ";
      const auto same_tensor = [&](const std::string &a, const std::string &b, const int parity) {
        if (!operators.tensors.contains(a) || !operators.tensors.contains(b)) return false;
        const auto &x = operators.tensors.at(a), &y = operators.tensors.at(b);
        return x.parity == parity && y.parity == parity && x.spin == y.spin && x.weight == y.weight;
      };
      std::istringstream names(P.ops.value());
      for (std::string op; names >> op;)
        if (!operators.ops.contains(op) && !operators.opt.contains(op) && !operators.opquint.contains(op) &&
            !operators.opd.contains(op) && !operators.tensors.contains(op))
          throw std::invalid_argument("Missing seed operator " + op + "; regenerate data with instantiate");
      for (const auto *list : {&P.specs,&P.spect,&P.specd,&P.specgt}) {
        std::istringstream pairs(list->value());
        for (std::string pair; pairs >> pair;) {
          const auto sep = pair.find('-');
          const auto a = pair.substr(0,sep), b = pair.substr(sep+1);
          const auto both = [&](const auto &family) { return family.contains(a) && family.contains(b); };
          const bool odd = list == &P.specd || list == &P.specgt;
          const bool ok = odd ? both(operators.opd) || ((list == &P.specd || is_grouped_symplectic(P.symtype.value())) && same_tensor(a,b,-1))
                        : list == &P.specs ? both(operators.ops) || (axial && same_tensor(a,b,1))
                        : both(operators.opt) || both(operators.opquint) || same_tensor(a,b,1);
          if (sep == std::string::npos || !ok)
            throw std::invalid_argument("Unknown " + P.symtype.value() + (odd ? " fermion" : "") + " correlator " + pair +
                                        "; check tensor ranks, include both operators in ops and regenerate data");
        }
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
  std::optional<ImpuritySubsystem> impurity;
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
