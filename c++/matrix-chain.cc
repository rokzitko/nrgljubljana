#include "matrix-chain.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <locale>
#include <map>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <tuple>

#include <fmt/format.h>

#include "basicio.hpp"
#include "constants.hpp"

namespace NRG::MatrixChain {
namespace {

double number(const std::string &token) {
  static const std::regex decimal(R"([+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?)");
  if (!std::regex_match(token, decimal)) throw std::invalid_argument("invalid number " + token);
  std::istringstream input(token);
  input.imbue(std::locale::classic());
  double value{};
  input >> value;
  // libc++ can signal range error even for representable subnormals.
  const bool subnormal = input.fail() && input.eof() && !input.bad() && std::abs(value) <= std::numeric_limits<double>::min();
  if ((!input && !subnormal) || !std::isfinite(value) ||
      (value == 0 && token.substr(0, token.find_first_of("eE")).find_first_of("123456789") != std::string::npos))
    throw std::invalid_argument("nonrepresentable number " + token);
  return value;
}

Header parse_header(std::istream &input, const std::string &file) {
  try {
    std::string line;
    if (!std::getline(input, line) || strip_whitespace(line) != "# mixchain Wilson chain" ||
        !std::getline(input, line) || !line.starts_with("# "))
      throw std::invalid_argument("expected the mixchain signature and header");
    std::map<std::string, std::string> keys;
    std::istringstream words(line.substr(2));
    for (std::string word; words >> word;) {
      const auto pos = word.find('=');
      if (pos == std::string::npos || !keys.emplace(word.substr(0, pos), word.substr(pos + 1)).second)
        throw std::invalid_argument("invalid or duplicate header field " + word);
    }
    const auto get = [&keys](const std::string &key) -> const std::string & {
      const auto it = keys.find(key);
      if (it == keys.end()) throw std::invalid_argument("missing header field " + key);
      return it->second;
    };
    const auto version = keys.contains("version") ? from_string<unsigned>(get("version")) : 1;
    if (version == 1) {
      const auto gauge = get("gauge");
      if (gauge == "nambu") throw std::invalid_argument("write Nambu chains as version 2 (mixchain chain_version=2)");
      if (gauge != "polar") throw std::invalid_argument("unsupported gauge " + gauge);
    } else if (version == 2) {
      if (keys.contains("gauge")) throw std::invalid_argument("version 2 has no gauge field");
    } else {
      throw std::invalid_argument("unsupported version " + std::to_string(version));
    }
    const auto modes = from_string<unsigned>(get("channels")), last = from_string<unsigned>(get("Nmax"));
    const auto complex = from_string<unsigned>(get("complex"));
    const double z = number(get("z")), lambda = number(get("Lambda")), band = number(get("bandrescale"));
    if (!modes || !last || last >= MAX_NDX || complex > 1 || !(z > 0 && z <= 1) || lambda <= 1 || band <= 0)
      throw std::invalid_argument("invalid dimensions, length, complex flag, or Wilson scale parameters");
    return {modes, last, z, lambda, band, complex == 1, version};
  } catch (const std::exception &error) {
    throw std::invalid_argument(file + ": " + error.what());
  }
}

// Orthogonal projections onto the allowed quadratic coefficients. All projections in each case commute.
// Isospin follows from h J + J h^T = 0 on the full chain, with the site-dependent singlet form J.
class Projector {
  const std::string_view sym;
  const std::size_t channels, spins;
  const bool substeps, mirror, iso, stagger_channels, symplectic, spin_su2, spin_z, charge, separate, orbital_z;

  using Wide = std::complex<long double>;
  using WideMatrix = EigenMatrix<Wide>;
  EigenMatrix<long double> j_half;

  [[nodiscard]] bool is(std::string_view type) const { return sym == type; }
  [[nodiscard]] long double phase(std::size_t site, std::size_t mode) const {
    return ((site + (stagger_channels ? mode / spins : 0) + mode % spins) % 2 == 0) ? 1.L : -1.L;
  }

 public:
  Projector(std::string_view type, std::size_t k, std::size_t s, bool interleaved)
      : sym(type), channels(k), spins(s), substeps(interleaved), mirror(sym.ends_with("LR")),
        iso(sym.starts_with("ISO") || is("SU2") || is("DBLSU2") || is("DBLISOSZ") || sym.starts_with("SP2K")),
        stagger_channels(sym.starts_with("ISO2")), symplectic(sym.starts_with("SP2K")),
        spin_su2(is("QS") || is("QSLR") || is("QST") || is("QSTZ") || is("SPSU2") || is("SPSU2LR") ||
                 is("ISO") || is("ISO2") || is("ISOLR") || is("ISO2LR") || is("SP2KSU2") || is("SP2KGSU2")),
        spin_z(sym.starts_with("QSZ") || sym.starts_with("SPU1") || is("SPZ4") ||
               is("ISOSZ") || is("ISOSZLR") || is("DBLISOSZ") || is("DBLQSZ") || is("SP2KSZ") || is("SP2KGSZ")),
        charge(sym.starts_with("Q") || sym.starts_with("SL") || is("U1") || is("DBLQSZ") || iso),
        separate(is("DBLQSZ") || is("DBLSU2") || is("DBLISOSZ") || is("PP") || is("SL3")),
        orbital_z(is("QSTZ") || is("QSZTZ")) {
    if (is("QJ")) {
      // Projector onto j=1/2 for (m_l=+1,0,-1) x (up,down), from P_1/2 = (1-L.sigma)/3.
      j_half = EigenMatrix<long double>::Identity(6, 6);
      for (std::size_t ch = 0; ch < 3; ++ch) {
        const auto ml = 1.L - ch;
        j_half(2*ch, 2*ch) -= ml;
        j_half(2*ch+1, 2*ch+1) += ml;
        if (ch < 2) j_half(2*ch+1, 2*ch+2) = j_half(2*ch+2, 2*ch+1) = -std::sqrt(2.L);
      }
      j_half /= 3;
    }
  }

  [[nodiscard]] Matrix project(const Matrix &input, char kind, std::size_t site, Eigen::Index &row, Eigen::Index &col,
                               long double &change) const {
    WideMatrix m = input.cast<Wide>();
    const bool pair = kind == 'D' || kind == 'A';
    const bool onsite = kind == 'E' || kind == 'D';
    const auto n = static_cast<std::size_t>(m.rows());
    if (kind == 'E') m = ((m + m.adjoint()) * 0.5L).eval();
    if (kind == 'D') m = ((m - m.transpose()) * 0.5L).eval();
    const WideMatrix original = m;
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < n; ++j) {
        const bool same_channel = i / spins == j / spins;
        const bool same_spin = i % spins == j % spins;
        if ((pair && charge) || ((separate || orbital_z || substeps) && !same_channel) ||
            ((spin_su2 || spin_z) && same_spin == pair)) {
          m(i,j) = 0;
        } else if (spin_su2) {
          m(i,j) = (original(i,j) + (pair ? -1.L : 1.L) * original(i ^ 1U,j ^ 1U)) * 0.5L;
        }
      }
    if (is("QST")) {
      const auto value = m.trace() / static_cast<long double>(n);
      m.setIdentity();
      m *= value;
    }
    if (is("QJ") && !pair) {
      const WideMatrix p = j_half.cast<Wide>();
      const WideMatrix q = WideMatrix::Identity(6, 6) - p;
      // Preserve exactly scalar inputs (including chains at tiny energy scales).
      const Wide scalar = m(0,0);
      m.diagonal().array() -= scalar;
      const auto half = (p * m).trace() / 2.L;
      const auto three_halves = (q * m).trace() / 4.L;
      m = (p * (onsite ? Wide(half.real()) : half) + q * (onsite ? Wide(three_halves.real()) : three_halves)).eval();
      m.diagonal().array() += scalar;
    }
    if (iso && !pair) {
      const WideMatrix before = m;
      for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j)
          m(i,j) = (before(i,j) - phase(site + !onsite, i) * phase(site, j) * std::conj(before(i ^ 1U,j ^ 1U))) * 0.5L;
    }
    if (symplectic && !pair) {
      Wide up{};
      for (std::size_t ch = 0; ch < channels; ++ch) up += m(2*ch,2*ch);
      up /= channels;
      const Wide down = onsite ? -std::conj(up) : std::conj(up);
      m.setZero();
      for (std::size_t ch = 0; ch < channels; ++ch) {
        m(2*ch,2*ch) = up;
        m(2*ch+1,2*ch+1) = down;
      }
    }
    if (mirror) {
      const WideMatrix before = m;
      const auto reflect = [&](std::size_t i) { return (channels - 1 - i / spins) * spins + i % spins; };
      for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j)
          m(i,j) = (before(i,j) + before(reflect(i),reflect(j))) * 0.5L;
    }

    Matrix result = m.cast<Complex>();
    // Count changes in the actual coefficients the solver will use.
    change = (result.cast<Wide>() - input.cast<Wide>()).cwiseAbs().maxCoeff(&row, &col);
    return result;
  }
};

long double magnitude(const Matrix &m) {
  return m.size() ? m.cast<std::complex<long double>>().cwiseAbs().maxCoeff() : 0.L;
}

struct Block {
  explicit Block(std::size_t modes) : values(Matrix::Zero(modes, modes)), seen(modes * modes) {}
  Matrix values;
  std::vector<bool> seen;
};

Chain read_blocks(std::istream &input, const std::string &filename, Header header, const std::string &symmetry,
                  std::size_t channels, std::size_t spins, std::size_t seed_site, bool substeps, bool derivative,
                  bool allow_complex) {
  const auto dim = header.modes;
  const auto modes = channels * spins;
  const auto last = header.last;
  if (dim != modes && dim != channels) throw std::invalid_argument(filename + ": matrix dimensions do not match seed modes");
  if (seed_site >= last) throw std::invalid_argument(filename + ": sidecar has no sites beyond Ninit");

  std::map<std::pair<char, unsigned>, Block> blocks;
  std::string line;
  const std::string_view kinds = derivative ? "ETDA" : (header.version == 2 ? "VETDA" : "VET");
  for (std::size_t line_no = derivative ? 1 : 3; std::getline(input, line); ++line_no) {
    if (is_blank_or_comment_line(line)) continue;
    try {
      std::istringstream row(line);
      std::string kind, site, i, j, re, im, trailing;
      if (!(row >> kind >> site >> i >> j >> re) || (header.complex && !(row >> im)) || row >> trailing ||
          kind.size() != 1 || kinds.find(kind[0]) == std::string_view::npos)
        throw std::invalid_argument("invalid coefficient row");
      const auto n = from_string<unsigned>(site), a = from_string<unsigned>(i), b = from_string<unsigned>(j);
      if (n > last || (kind == "V" && n != 0) || a == 0 || a > dim || b == 0 || b > dim)
        throw std::invalid_argument("site or matrix index out of range");
      if ((kind == "D" || kind == "A") && dim != modes)
        throw std::invalid_argument("pairing requires explicit physical modes");
      if (derivative) {
        const bool onsite = kind == "E" || kind == "D";
        const auto bond = onsite && n != 0 ? n - 1 : n;
        if ((onsite && n == 0) || bond < seed_site || bond >= last)
          throw std::invalid_argument("derivative block is outside the added sites");
      }
      auto &block = blocks.try_emplace({kind[0], n}, dim).first->second;
      const auto index = std::size_t(a-1)*dim+b-1;
      if (block.seen[index]) throw std::invalid_argument("duplicate matrix entry");
      block.seen[index] = true;
      const auto imaginary = header.complex ? number(im) : 0.;
      if (!allow_complex && imaginary != 0.0)
        throw std::invalid_argument("complex derivative requires complex solver arithmetic");
      block.values(a-1,b-1) = {number(re), imaginary};
    } catch (const std::exception &error) {
      throw std::invalid_argument(fmt::format("{}:{}: {}", filename, line_no, error.what()));
    }
  }
  if (input.bad()) throw std::runtime_error("Error reading " + filename);

  const auto extent = static_cast<std::size_t>(last) + 1;
  Chain chain{header, std::vector<Matrix>(extent), std::vector<Matrix>(extent), std::vector<Matrix>(extent), std::vector<Matrix>(extent),
              Matrix{}};
  for (auto &[key, block] : blocks) {
    const auto &[kind, n] = key;
    if (std::find(block.seen.begin(), block.seen.end(), false) != block.seen.end())
      throw std::invalid_argument(fmt::format("{}: incomplete {} block at site {}", filename, kind, n));
    // V 0 is not iterated by the solver; the seed generator uses it.
    auto &target = kind == 'V' ? chain.coupling
                               : (kind == 'E' ? chain.onsite : kind == 'T' ? chain.hopping : kind == 'D' ? chain.pairing : chain.anomalous)[n];
    if (dim == modes) {
      target = std::move(block.values);
    } else {
      target = Matrix::Zero(modes, modes);
      for (std::size_t i = 0; i < channels; ++i)
        for (std::size_t j = 0; j < channels; ++j)
          for (std::size_t spin = 0; spin < spins; ++spin)
            target(i*spins+spin,j*spins+spin) = block.values(i,j);
    }
  }
  for (auto n = seed_site; n < last; ++n)
    if (!chain.hopping[n].size() || !chain.onsite[n+1].size())
      throw std::invalid_argument(fmt::format("{}: required T {} or E {} block is missing", filename, n, n+1));

  std::vector<long double> bond_extent(extent);
  for (std::size_t n = 0; n < extent; ++n)
    bond_extent[n] = std::max(magnitude(chain.hopping[n]), magnitude(chain.anomalous[n]));
  const Projector projector(symmetry, channels, spins, substeps);
  std::size_t corrected = 0;
  long double worst = 0;
  for (std::size_t n = 0; n < extent; ++n) {
    const auto site_extent = std::max({magnitude(chain.onsite[n]), magnitude(chain.pairing[n]), bond_extent[n], n ? bond_extent[n-1] : 0.L});
    for (const auto &[kind, matrix, scale] : {
           std::tuple{'E', &chain.onsite[n], site_extent}, std::tuple{'D', &chain.pairing[n], site_extent},
           std::tuple{'T', &chain.hopping[n], bond_extent[n]}, std::tuple{'A', &chain.anomalous[n], bond_extent[n]}}) {
      if (!matrix->size()) continue;
      Eigen::Index i{}, j{};
      long double correction{};
      auto projected = projector.project(*matrix, kind, n, i, j, correction);
      if (!projected.allFinite() || correction > 1e-12L * scale) {
        const auto hint = substeps && i / static_cast<Eigen::Index>(spins) != j / static_cast<Eigen::Index>(spins)
                            ? " Use substeps=false for interchannel coefficients." : "";
        throw std::invalid_argument(fmt::format("{}: {} {} entry ({},{}) violates Hermiticity, pairing antisymmetry, or symtype={} "
                                               "(correction {:.6g}, scale {:.6g}).{}",
                                               filename, kind, n, i+1, j+1, symmetry, correction, scale, hint));
      }
      if (correction != 0) {
        ++corrected;
        worst = std::max(worst, correction / scale);
      }
      *matrix = std::move(projected);
    }
  }
  if (corrected)
    fmt::print("Matrix chain {}: projected {} coefficient blocks (largest relative correction {:.6g}).\n", filename, corrected, worst);
  return chain;
}

} // namespace

Header read_header(const std::string &filename) {
  auto input = safe_open_for_reading(filename);
  return parse_header(input, filename);
}

Chain read(const std::string &filename, const std::string &symmetry, std::size_t channels, std::size_t spins,
           std::size_t seed_site, bool substeps) {
  auto input = safe_open_for_reading(filename);
  const auto header = parse_header(input, filename);
  return read_blocks(input, filename, header, symmetry, channels, spins, seed_site, substeps, false, true);
}

Chain read_derivative(std::istream &input, Header header, const std::string &symmetry, std::size_t channels,
                      std::size_t spins, std::size_t seed_site, bool substeps, bool allow_complex) {
  header.modes = channels * spins;
  header.complex = true;
  return read_blocks(input, "dhdz.in matrix section", header, symmetry, channels, spins, seed_site, substeps, true, allow_complex);
}

Matrix check_coupling(const Matrix &coupling, const std::string &filename, const std::string &symmetry, std::size_t channels,
                      std::size_t spins, bool substeps) {
  if (coupling.rows() != coupling.cols() || static_cast<std::size_t>(coupling.rows()) != channels * spins)
    throw std::invalid_argument(fmt::format("{}: V 0 must be {} by {}", filename, channels * spins, channels * spins));
  const Projector projector(symmetry, channels, spins, substeps);
  Eigen::Index i{}, j{};
  long double change{};
  auto projected = projector.project(coupling, 'T', 0, i, j, change);
  const auto scale = magnitude(coupling);
  if (!projected.allFinite() || change > 1e-12L * scale)
    throw std::invalid_argument(fmt::format("{}: V 0 entry ({},{}) violates symtype={} (correction {:.6g}, scale {:.6g})",
                                           filename, i + 1, j + 1, symmetry, static_cast<double>(change), static_cast<double>(scale)));
  return projected;
}

} // namespace NRG::MatrixChain
