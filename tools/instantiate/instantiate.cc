// Initial data instantiation tool
// First production slice: in-process Wilson-chain generation.

#include <cstdlib>
#include <algorithm>
#include <cerrno>
#include <cctype>
#include <cstddef>
#include <cstdint>
#include <cmath>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <ios>
#include <istream>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <tuple>
#include <ostream>
#include <regex>
#include <stdexcept>
#include <string>
#include <string_view>
#include <sstream>
#include <system_error>
#include <streambuf>
#include <utility>
#include <vector>

#include <chain-length.hpp>
#include <diag.hpp>
#include <tridiag.hpp>
#include <read-input.hpp>
#include <sp2k-kondo.hpp>
#include <traits.hpp>
#include <workdir.hpp>
#include <parse_bool.hpp>

#include <common/version.hpp>

#include "../common/diagnostics.hpp"
#include "../common/flat_siam.hpp"
#include "../common/parser.hpp"
#include "../common/previous_seed.hpp"
#include "../common/scalar-derivative.hpp"
#include "../common/tabulated_density.hpp"
#include "matrix_evaluator.hpp"
#include "seed_eigenvectors.hpp"
#include "sp2k_band.hpp"
#include "sp2k_model.hpp"
#include "nrgchain.hpp"
#include "workflow.hpp"
#include "z_stencil.hpp"

namespace {

using std::size_t;
namespace SIAM = NRG::Tools::FlatSIAM;

struct Options {
  std::string param_filename = "param";
  std::string template_dir = "template";
  bool wilson_only = false;
  bool diag_seed_only = false;
  bool generate_temporaries = false;
  bool seed_vectors = false;
  bool sp2k_kondo = false;
  bool sp2k_fundamental_kondo = false;
  bool sp2k_anderson_hund = false;
  std::optional<std::string> sp2k_impurity;
  bool bath_only = false;
  int verbosity = 0;
};

void usage(std::ostream &out = std::cout) {
  out << "Usage: instantiate [options]\n"
      << "  --wilson-only          generate Wilson-chain files only\n"
      << "  --diag-seed-only       generate and diagonalize the seed only\n"
      << "  --sp2k-kondo           generate multichannel spin Kondo data with a symplectic bath\n"
      << "  --spin1-kondo          alias for --sp2k-kondo\n"
      << "  --sp2k-fundamental-kondo  couple a fundamental Sp(2k) moment to the bath current ([extra] channels, jsp)\n"
      << "  --sp2k-anderson-hund   generate SP2KSU2 data for equivalent impurity orbitals ([extra] channels, JH, V)\n"
      << "  --sp2k-impurity FILE   generate data from reduced SP2K multiplets and tensors\n"
      << "  --bath-only            generate the matching bath for either Kondo initializer\n"
      << "  --generate-temporaries publish legacy temporary files\n"
      << "  --seed-vectors         write seed.vec, the seed eigenvectors (for TDNRG overlaps)\n"
      << "  --param FILE           read parameters from FILE (default: param)\n"
      << "  --template-dir DIR     find template inputs under DIR (default: template)\n"
      << "  -v                     show resolved configuration on standard error\n"
      << "  -vv                    increase verbosity further\n"
      << "  -V, --version          show project version\n"
      << "  -h, --help             show this help\n";
}

Options parse_options(const int argc, char *argv[]) {
  Options options;
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    if (arg == "-h" || arg == "--help") {
      usage();
      std::exit(EXIT_SUCCESS);
    }
    if (arg.size() >= 2 && arg.front() == '-' &&
        std::all_of(arg.begin() + 1, arg.end(), [](const char ch) { return ch == 'v'; })) {
      options.verbosity += static_cast<int>(arg.size() - 1);
      continue;
    }
    if (arg == "--wilson-only") {
      options.wilson_only = true;
      continue;
    }
    if (arg == "--diag-seed-only") {
      options.diag_seed_only = true;
      continue;
    }
    if (arg == "--sp2k-kondo" || arg == "--spin1-kondo") {
      options.sp2k_kondo = true;
      continue;
    }
    if (arg == "--sp2k-impurity") {
      if (options.sp2k_impurity || i+1 >= argc) throw std::invalid_argument("--sp2k-impurity requires one filename.");
      options.sp2k_impurity = argv[++i];
      continue;
    }
    if (arg == "--sp2k-fundamental-kondo") {
      options.sp2k_fundamental_kondo = true;
      continue;
    }
    if (arg == "--sp2k-anderson-hund") {
      options.sp2k_anderson_hund = true;
      continue;
    }
    if (arg == "--bath-only") {
      options.bath_only = true;
      continue;
    }
    if (arg == "--generate-temporaries") {
      options.generate_temporaries = true;
      continue;
    }
    if (arg == "--seed-vectors") {
      options.seed_vectors = true;
      continue;
    }
    if (arg == "--param") {
      if (i + 1 >= argc) throw std::invalid_argument("--param requires a filename.");
      options.param_filename = argv[++i];
      continue;
    }
    if (arg == "--template-dir") {
      if (i + 1 >= argc) throw std::invalid_argument("--template-dir requires a directory.");
      options.template_dir = argv[++i];
      continue;
    }
    throw std::invalid_argument("Unknown argument: " + arg);
  }
  return options;
}

std::string trim(std::string value) {
  const auto first = std::find_if_not(value.begin(), value.end(), [](const unsigned char ch) { return std::isspace(ch); });
  const auto last = std::find_if_not(value.rbegin(), value.rend(), [](const unsigned char ch) { return std::isspace(ch); }).base();
  if (first >= last) return {};
  return std::string(first, last);
}

std::string read_text_file(const std::filesystem::path &filename) {
  std::ifstream in(filename);
  if (!in) throw std::runtime_error("Can't open " + filename.string() + " for reading.");
  std::ostringstream text;
  text << in.rdbuf();
  return text.str();
}

std::filesystem::path resolve_template_file(const std::filesystem::path &template_dir, const std::filesystem::path &filename) {
  if (filename.is_absolute()) return filename;
  const auto in_template_dir = template_dir / filename;

  std::error_code ec;
  if (std::filesystem::exists(in_template_dir, ec)) return in_template_dir;
  ec.clear();
  if (std::filesystem::exists(filename, ec)) return filename;
  return in_template_dir;
}

enum class NativeSiamTemplate { none, fixed_onsite, symbolic_onsite };

NativeSiamTemplate native_siam_template(const std::filesystem::path &filename) {
  if (!std::filesystem::is_regular_file(filename)) return NativeSiamTemplate::none;
  std::ifstream input(filename);
  std::string line;
  if (!std::getline(input, line) || (trim(line) != SIAM::template_marker && trim(line) != SIAM::pairing_template_marker &&
                                     trim(line) != SIAM::spin_template_marker))
    return NativeSiamTemplate::none;
  if (std::getline(input, line) && trim(line) == SIAM::template_onsite_marker) return NativeSiamTemplate::symbolic_onsite;
  return NativeSiamTemplate::fixed_onsite;
}

void validate_native_siam_onsite(const NativeSiamTemplate kind, const NRG::Tools::NrgChain::WilsonChannel &channel) {
  if (kind == NativeSiamTemplate::fixed_onsite && std::abs(channel.zeta.front()) > 1e-12 * std::abs(channel.xi.front()))
    throw std::invalid_argument("This nrginit++ SIAM template requires zero bath onsite energy at site zero.");
}

struct ParamSections {
  std::map<std::string, std::vector<std::string>> lines;
  std::map<std::string, std::map<std::string, std::string>> values;
};

using ArtifactManifest = std::map<std::filesystem::path, std::filesystem::path>;

void close_output_checked(std::ofstream &out, const std::filesystem::path &filename) {
  out.close();
  if (!out) throw std::runtime_error("Error writing " + filename.string() + ".");
}

ParamSections parse_param_sections(const std::string &filename) {
  std::ifstream in(filename);
  if (!in) throw std::runtime_error("Can't open " + filename + " for reading.");

  ParamSections sections;
  std::string section;
  std::string line;
  while (std::getline(in, line)) {
    const auto stripped = trim(line);
    if (stripped.size() >= 2 && stripped.front() == '[' && stripped.back() == ']') {
      section = stripped.substr(1, stripped.size() - 2);
    }
    if (section.empty()) continue;
    sections.lines[section].push_back(line);

    if (stripped.empty() || stripped.front() == '#' || stripped.front() == '[') continue;
    const auto eq = stripped.find('=');
    if (eq == std::string::npos) continue;
    sections.values[section][trim(stripped.substr(0, eq))] = trim(stripped.substr(eq + 1));
  }
  return sections;
}

void write_param_section_files(const ParamSections &sections, const std::string &param_filename) {
  for (const auto &[section, lines] : sections.lines) {
    std::ofstream out(param_filename + "." + section);
    if (!out) throw std::runtime_error("Can't open " + param_filename + "." + section + " for writing.");
    for (const auto &line : lines) out << line << '\n';
    close_output_checked(out, param_filename + "." + section);
  }
}

void register_artifact(ArtifactManifest &artifacts, const std::filesystem::path &staged,
                       const std::filesystem::path &destination) {
  artifacts[std::filesystem::absolute(destination)] = staged;
}

void write_staged_param_section_files(const ParamSections &sections, const std::string &param_filename,
                                      const std::filesystem::path &staging_dir, ArtifactManifest &artifacts) {
  size_t index = 0;
  for (const auto &[section, lines] : sections.lines) {
    const auto staged = staging_dir / ("param-section-" + std::to_string(index++));
    std::ofstream out(staged);
    if (!out) throw std::runtime_error("Can't open " + staged.string() + " for writing.");
    for (const auto &line : lines) out << line << '\n';
    close_output_checked(out, staged);
    register_artifact(artifacts, staged, param_filename + "." + section);
  }
}

void register_existing_artifact(ArtifactManifest &artifacts, const std::filesystem::path &staging_dir,
                                const std::filesystem::path &filename) {
  const auto staged = staging_dir / filename;
  std::error_code ec;
  const auto exists = std::filesystem::exists(staged, ec);
  if (ec) throw std::runtime_error("Can't inspect " + staged.string() + ": " + ec.message());
  if (exists) register_artifact(artifacts, staged, filename);
}

void publish_file(const std::filesystem::path &staged, const std::filesystem::path &destination) {
  std::error_code ec;
  std::filesystem::rename(staged, destination, ec);
  if (!ec) return;
  if (ec != std::errc::cross_device_link)
    throw std::runtime_error("Can't publish " + destination.string() + " from " + staged.string() + ": " + ec.message());

  NRG::Workdir local_staging(destination.parent_path().string(), true);
  const auto local_file = std::filesystem::path(local_staging.get()) / "artifact";
  ec.clear();
  std::filesystem::copy_file(staged, local_file, ec);
  if (ec)
    throw std::runtime_error("Can't stage " + destination.string() + " from " + staged.string() + ": " + ec.message());
  std::filesystem::rename(local_file, destination, ec);
  if (ec)
    throw std::runtime_error("Can't publish " + destination.string() + " from " + local_file.string() + ": " + ec.message());
}

void write_text_file_checked(const std::filesystem::path &filename, const std::string &text) {
  std::ofstream out(filename);
  if (!out) throw std::runtime_error("Can't open " + filename.string() + " for writing.");
  out << text;
  close_output_checked(out, filename);
}

std::map<std::string, double> numeric_variables(const std::map<std::string, std::string> &values) {
  std::map<std::string, double> variables;
  for (const auto &[key, value] : values) {
    char *end = nullptr;
    const auto parsed = std::strtod(value.c_str(), &end);
    if (end != value.c_str() && trim(end).empty()) variables[key] = parsed;
  }
  return variables;
}

void write_values(const std::filesystem::path &filename, const std::vector<double> &values) {
  std::ofstream out(filename);
  if (!out) throw std::runtime_error("Can't open " + filename.string() + " for writing.");
  out << std::setprecision(16);
  for (const auto value : values) out << value << '\n';
  close_output_checked(out, filename);
}

void write_scalar(const std::filesystem::path &filename, const double value) {
  std::ofstream out(filename);
  if (!out) throw std::runtime_error("Can't open " + filename.string() + " for writing.");
  out << std::setprecision(16) << value << '\n';
  close_output_checked(out, filename);
}

void write_wilson_channel(const NRG::Tools::NrgChain::WilsonChannel &channel, const size_t index,
                          const std::filesystem::path &output_dir = ".") {
  const auto suffix = std::to_string(index) + ".dat";
  write_values(output_dir / ("xi" + suffix), channel.xi);
  write_values(output_dir / ("zeta" + suffix), channel.zeta);
  write_scalar(output_dir / ("theta" + suffix), channel.theta);
}

void save_text_matrix(const std::filesystem::path &filename, const NRG::Matrix_traits<double> &matrix) {
  std::ofstream out(filename);
  if (!out) throw std::runtime_error("Can't open " + filename.string() + " for writing.");
  out << std::setprecision(18);
  for (Eigen::Index row = 0; row < matrix.rows(); ++row) {
    for (Eigen::Index col = 0; col < matrix.cols(); ++col) {
      if (col != 0) out << ' ';
      out << matrix(row, col);
    }
    out << '\n';
  }
  close_output_checked(out, filename);
}

void save_binary_matrix(const std::filesystem::path &filename, const NRG::Matrix_traits<double> &matrix) {
  if (matrix.rows() > static_cast<Eigen::Index>(std::numeric_limits<unsigned int>::max()) ||
      matrix.cols() > static_cast<Eigen::Index>(std::numeric_limits<unsigned int>::max()))
    throw std::runtime_error("Matrix too large for legacy binary format.");
  std::ofstream out(filename, std::ios::binary);
  if (!out) throw std::runtime_error("Can't open " + filename.string() + " for writing.");
  const auto rows = static_cast<unsigned int>(matrix.rows());
  const auto cols = static_cast<unsigned int>(matrix.cols());
  out.write(reinterpret_cast<const char *>(&rows), sizeof(rows));
  out.write(reinterpret_cast<const char *>(&cols), sizeof(cols));
  for (Eigen::Index row = 0; row < matrix.rows(); ++row)
    for (Eigen::Index col = 0; col < matrix.cols(); ++col) {
      const auto value = matrix(row, col);
      out.write(reinterpret_cast<const char *>(&value), sizeof(value));
    }
  close_output_checked(out, filename);
}

void save_values(const std::filesystem::path &filename, const std::vector<double> &values) {
  std::ofstream out(filename);
  if (!out) throw std::runtime_error("Can't open " + filename.string() + " for writing.");
  out << std::setprecision(18);
  for (const auto value : values) out << value << '\n';
  close_output_checked(out, filename);
}

std::vector<std::string> fields(const std::string &line) {
  std::istringstream in(line);
  std::vector<std::string> result;
  std::string field;
  while (in >> field) result.push_back(field);
  return result;
}

class DataTemplateReader {
 private:
  std::ifstream in;
  std::ostream *comments_out = nullptr;
  std::optional<double> scale_override;
  double scale_factor = -1.0;

  static std::optional<double> scale_from_comment(const std::string &line) {
    std::istringstream input(line);
    std::string hash, keyword;
    double scale = 0.0;
    input >> hash >> keyword >> scale;
    if (hash == "#" && keyword == "SCALE") return 1.0 / scale;
    return std::nullopt;
  }

 public:
  explicit DataTemplateReader(const std::filesystem::path &filename, std::ostream *comments_out_ = nullptr,
                              const std::optional<double> scale_override_ = std::nullopt)
      : in(filename), comments_out(comments_out_), scale_override(scale_override_) {
    if (!in) throw std::runtime_error("Can't open " + filename.string() + " for reading.");
  }

  std::optional<std::string> next_data_line() {
    std::string line;
    while (std::getline(in, line)) {
      const auto stripped = trim(line);
      if (stripped.empty()) continue;
      if (stripped.front() == '#') {
        if (const auto scale = scale_from_comment(stripped)) {
          scale_factor = scale_override ? 1.0 / *scale_override : *scale;
          if (comments_out && scale_override) {
            *comments_out << fmt::format("# SCALE {:.17g}\n", *scale_override);
            continue;
          }
        }
        if (comments_out != nullptr) *comments_out << line << '\n';
        continue;
      }
      return stripped;
    }
    return std::nullopt;
  }

  double factor() const {
    if (scale_factor <= 0.0) throw std::runtime_error("No # SCALE line found in template/data.in.");
    return scale_factor;
  }
};

struct TemplateHeader {
  size_t channels = 0;
  size_t chain_sites = 0;
  size_t subspaces = 0;
};

// S: double for a real template, std::complex<double> for a complex one (# COMPLEX in data.in).
template <typename S>
struct SeedSubspace {
  std::string qn_line;
  NRG::Invar qn;
  size_t dimension = 0;
  std::vector<double> eigenvalues;
  NRG::Matrix_traits<S> eigenvectors;
};

template <typename S = double>
struct SeedData {
  // FNV-1a fingerprint of the seed basis: quantum numbers, dimensions and Hamiltonian recipes of all subspaces.
  // Two instantiations with equal fingerprints use the same basis in every seed subspace.
  std::uint64_t basis_fingerprint = NRG::checkpoint_fingerprint_offset_basis;
  double factor = 1.0;
  double smallest = std::numeric_limits<double>::max();
  double ground_energy = 0.0;
  std::vector<SeedSubspace<S>> subspaces;
  std::map<NRG::Invar, size_t> dimensions;
  std::map<NRG::Invar, NRG::Matrix_traits<S>> eigenvectors;
  std::map<NRG::Invar, NRG::Matrix_traits<double>> derivatives;
};

struct SeedDerivativeEvaluators {
  NRG::ZStencil stencil;
  NRG::Spawn::MatrixEvaluator first, second;
};

template <typename S>
struct MatrixElementData {
  std::string qn_line;
  NRG::Invar bra;
  NRG::Invar ket;
  NRG::Matrix_traits<S> matrix;
};

template <typename S>
struct MatrixBlockData {
  std::string header_line;
  char block_type = '\0';
  std::vector<MatrixElementData<S>> elements;
};

template <typename S>
struct TemplateTailData {
  bool has_ground_energy = false;
  double ground_energy = 0.0;
  std::vector<MatrixBlockData<S>> matrix_blocks;
};

std::string legacy_qn_name(const NRG::Invar &qn) {
  std::ostringstream out;
  qn.insertor(out, ".");
  return out.str();
}

NRG::Invar parse_invar_line(const std::string &line, const std::string &context) {
  std::istringstream input(line);
  NRG::Invar qn;
  try {
    input >> qn;
  } catch (const std::exception &e) {
    throw std::runtime_error("Failed reading quantum numbers for " + context + ": " + e.what());
  }
  std::string extra;
  if (input >> extra) throw std::runtime_error("Too many quantum-number fields for " + context + ": " + line);
  return qn;
}

std::pair<NRG::Invar, NRG::Invar> parse_invar_pair_line(const std::string &line, const std::string &context) {
  std::istringstream input(line);
  NRG::Invar qn1;
  NRG::Invar qn2;
  try {
    input >> qn1 >> qn2;
  } catch (const std::exception &e) {
    throw std::runtime_error("Failed reading quantum-number pair for " + context + ": " + e.what());
  }
  std::string extra;
  if (input >> extra) throw std::runtime_error("Too many quantum-number fields for " + context + ": " + line);
  return {qn1, qn2};
}

size_t parse_size_t_value(const std::string &text, const std::string &context) {
  const auto stripped = trim(text);
  if (stripped.empty() || stripped.front() == '-' || stripped.front() == '+')
    throw std::runtime_error("Invalid unsigned integer for " + context + ": " + text);
  errno = 0;
  char *end = nullptr;
  const auto value = std::strtoull(stripped.c_str(), &end, 10);
  if (errno == ERANGE || end == stripped.c_str() || !trim(end).empty() || value > std::numeric_limits<size_t>::max())
    throw std::runtime_error("Invalid unsigned integer for " + context + ": " + text);
  return static_cast<size_t>(value);
}

double parse_double_value(const std::string &text, const std::string &context) {
  char *end = nullptr;
  const auto value = std::strtod(text.c_str(), &end);
  if (end == text.c_str() || !trim(end).empty() || !std::isfinite(value))
    throw std::runtime_error("Invalid number for " + context + ": " + text);
  return value;
}

std::string param_value(const ParamSections &sections, const std::string &section, const std::string &key) {
  const auto section_it = sections.values.find(section);
  if (section_it == sections.values.end()) throw std::runtime_error("Missing [" + section + "] section in param.");
  const auto value_it = section_it->second.find(key);
  if (value_it == section_it->second.end()) throw std::runtime_error("Missing parameter " + key + " in [" + section + "].");
  return value_it->second;
}

TemplateHeader read_template_header(DataTemplateReader &data_in) {
  const auto header_line = data_in.next_data_line();
  if (!header_line) throw std::runtime_error("Missing data.in header.");
  std::istringstream header_stream(*header_line);
  TemplateHeader header;
  header_stream >> header.channels >> header.chain_sites >> header.subspaces;
  if (!header_stream) throw std::runtime_error("Invalid data.in header.");
  return header;
}

using NrgChainTableMode = NRG::Tools::NrgChain::TableMode;

struct ResolvedNrgChainConfiguration {
  NrgChainTableMode mode;
  double Lambda;
  double z;
  double bandrescale;
  double xmax;
  unsigned int Nmax;
  unsigned int mMAX;
  unsigned int preccpp;
  std::string tridiag_method;
  bool adapt;
  bool hardgap;
  double boundary;
  bool rescalexi;
  std::string band;
  std::string dos;
  NRG::Tools::InterpolationMethod density_interpolation;
  bool requested_tables_save;
  bool requested_tables_load;
  bool requested_tridiagonalize;
  bool tables_save;
  bool tables_load;
  bool tridiagonalize;
};

struct NrgChainInvocation {
  std::map<std::string, std::string> parameters;
  ResolvedNrgChainConfiguration configuration;
  std::optional<NRG::Tools::NrgChain::FlatBandDiscretization> flat_band_discretization;
  std::optional<std::filesystem::path> manual_directory{};
  bool native_asymode = false;
  bool archived = false;              // template of nrginit
  std::optional<double> flat_theta{}; // with a flat band: theta including the strength Gamma
};

std::map<std::string, std::string> read_nrgchain_parameters(const std::string &filename) {
  std::ifstream input(filename);
  if (!input) throw std::runtime_error("Can't open " + filename + " for reading.");
  std::map<std::string, std::string> parameters;
  if (NRG::Tools::find_block(input, "param")) NRG::Tools::parse_key_value_block(input, parameters);
  return parameters;
}

ResolvedNrgChainConfiguration resolve_nrgchain_configuration(
  const std::map<std::string, std::string> &parameters, const NrgChainTableMode mode) {
  auto text = [&parameters](const std::string_view key) -> const std::string * {
    const auto it = parameters.find(std::string(key));
    return it == parameters.end() ? nullptr : &it->second;
  };
  auto number = [&text](const std::string_view key, const double default_value) {
    const auto *value = text(key);
    return value ? NRG::Tools::parse_parameter_double(*value, key) : default_value;
  };
  auto integer = [&text](const std::string_view key, const unsigned int default_value) {
    const auto *value = text(key);
    if (!value) return default_value;
    const auto parsed = NRG::Tools::parse_parameter_int(*value, key);
    if (parsed < 0) throw std::invalid_argument(std::string(key) + " must be nonnegative.");
    return static_cast<unsigned int>(parsed);
  };
  auto boolean = [&text](const std::string_view key, const bool default_value) {
    const auto *value = text(key);
    return value ? NRG::Tools::parse_parameter_bool(*value, key) : default_value;
  };
  auto string = [&text](const std::string_view key, std::string default_value) {
    const auto *value = text(key);
    return value ? *value : std::move(default_value);
  };

  ResolvedNrgChainConfiguration config{
    .mode = mode,
    .Lambda = number("Lambda", 2.0),
    .z = number("z", 1.0),
    .bandrescale = number("bandrescale", 1.0),
    .xmax = number("xmax", 30.0),
    .Nmax = integer("Nmax", 0),
    .mMAX = 0,
    .preccpp = integer("preccpp", 0),
    .tridiag_method = string("tridiag_method", "rkpw"),
    .adapt = boolean("adapt", false),
    .hardgap = boolean("hardgap", false),
    .boundary = number("boundary", 0.0),
    .rescalexi = boolean("rescalexi", false),
    .band = string("band", ""),
    .dos = string("dos", "Delta.dat"),
    .density_interpolation = NRG::Tools::parse_density_interpolation_method(
      string("density_interpolation", "linear")),
    .requested_tables_save = boolean("nrgchain_tables_save", false),
    .requested_tables_load = boolean("nrgchain_tables_load", false),
    .requested_tridiagonalize = parameters.contains("nrgchain_tridiag")
                                      ? boolean("nrgchain_tridiag", true)
                                      : boolean("nrgchains_tridiag", true),
    .tables_save = false,
    .tables_load = false,
    .tridiagonalize = false,
  };
  NRG::Tools::require_gap_edge(config.hardgap, parameters.contains("boundary"));
  if (!(config.Lambda > 1.0)) throw std::invalid_argument("Lambda must be greater than 1.");
  if (!(config.z > 0.0 && config.z <= 1.0)) throw std::invalid_argument("z must satisfy 0 < z <= 1.");
  if (!(config.bandrescale > 0.0)) throw std::invalid_argument("bandrescale must be positive.");
  if (!(config.xmax >= 1.0)) throw std::invalid_argument("xmax must be greater than or equal to 1.");
  if (config.hardgap && !(config.boundary >= 0.0 && config.boundary < 1.0))
    throw std::invalid_argument("boundary must be in [0,1) when hardgap=true.");
  if (config.Nmax > static_cast<unsigned int>(std::numeric_limits<int>::max() / 2))
    throw std::invalid_argument("Nmax is too large to derive mMAX.");
  const bool finite_gap = config.hardgap && config.boundary > 0.0;
  config.mMAX = integer("mMAX", config.Nmax == 0 ? 0U : NRG::Tools::default_star_length(config.Nmax, finite_gap));
  if (config.mMAX == 0) throw std::invalid_argument("mMAX must be greater than 0.");
  if (config.tridiag_method != "lanczos" && config.tridiag_method != "rkpw")
    throw std::invalid_argument("Unknown tridiag_method: " + config.tridiag_method + "; expected lanczos or rkpw.");
  if (config.tridiag_method == "lanczos" && !text("preccpp")) config.preccpp = NRG::lanczos_precision(config.Lambda, config.Nmax);
  if (config.tridiag_method == "lanczos" && config.preccpp <= 10)
    throw std::invalid_argument("preccpp must be greater than 10 for tridiag_method=lanczos.");
  config.tables_save = config.requested_tables_save;
  config.tables_load = config.requested_tables_load;
  config.tridiagonalize = config.requested_tridiagonalize;
  if (mode == NrgChainTableMode::SaveOnly) {
    config.tables_load = false;
    config.tables_save = true;
    config.tridiagonalize = false;
  } else if (mode == NrgChainTableMode::LoadAndTridiagonalize) {
    config.tables_load = true;
    config.tables_save = false;
    config.tridiagonalize = true;
  }
  if (config.tables_load && config.tables_save)
    throw std::invalid_argument("nrgchain_tables_load and nrgchain_tables_save cannot both be true.");
  if (!config.tables_load) {
    NRG::Tools::require_band(parameters);
    NRG::Tools::refuse_dos_with_flat_band(parameters);
  }
  if (!config.tables_load && config.adapt && ((config.hardgap && config.boundary > 0.0) || config.band == "flat"))
    throw std::invalid_argument("Scalar hard-gap and analytic flat-band generation require adapt=false.");
  return config;
}

void validate_instantiation_configuration(const ResolvedNrgChainConfiguration &configuration, bool wilson_only) {
  if (!wilson_only && configuration.rescalexi)
    throw std::invalid_argument("rescalexi=true is not supported for full instantiation or --diag-seed-only: "
                                "seed generation requires unrescaled Wilson coefficients. "
                                "Use rescalexi=false (the default), or --wilson-only for rescaled chain output.");
  if (!configuration.tridiagonalize)
    throw std::invalid_argument("instantiate requires nrgchain_tridiag=true.");
}

void validate_workflow_nmax(unsigned nmax) {
  if (nmax < 1 || nmax > 998) throw std::invalid_argument("Workflow nmax must be a resolved value in [1,998].");
}

void validate_workflow_tri(const std::string &tri) {
  if (tri == "cpp")
    throw std::invalid_argument("Workflow instantiate supplies Wilson coefficients; tri=cpp is not supported.");
}

NrgChainInvocation make_nrgchain_invocation(const Options &options, const NrgChainTableMode mode,
                                           const std::optional<unsigned> resolved_nmax = std::nullopt) {
  // Keep reporting and core execution on the same parser output and mode.
  auto parameters = read_nrgchain_parameters(options.param_filename);
  if (resolved_nmax) parameters["Nmax"] = std::to_string(*resolved_nmax);
  auto configuration = resolve_nrgchain_configuration(parameters, mode);
  validate_instantiation_configuration(configuration, options.wilson_only);
  return {std::move(parameters), std::move(configuration), std::nullopt};
}

NrgChainInvocation make_native_siam_invocation(const NRG::ParameterSection &settings, const NRG::Params &params,
                                               const std::string &parameter_file, const std::optional<unsigned> resolved_nmax) {
  const auto nmax = resolved_nmax ? *resolved_nmax : NRG::resolve_wilson_chain_length(settings);
  auto parameters = SIAM::chain_parameters(settings, params, nmax);
  parameters["bandrescale"] = SIAM::setting(settings, "bandrescale", "1.0");
  const bool manual = params.tri.value() == "manual";
  if (manual) parameters["band"] = "manual";
  const auto band = SIAM::setting(settings, "band", "flat");
  if (band == "asymode") {
    parameters["band"] = band;
    SIAM::copy_asymode_settings(settings, parameters);
    auto configuration = resolve_nrgchain_configuration(parameters, NrgChainTableMode::Calculate);
    return {std::move(parameters), std::move(configuration), std::nullopt, std::nullopt, true};
  }
  auto configuration = resolve_nrgchain_configuration(parameters, NrgChainTableMode::Calculate);
  if (manual)
    return {std::move(parameters), std::move(configuration), std::nullopt, std::filesystem::path(parameter_file).parent_path()};
  return {std::move(parameters), std::move(configuration), SIAM::discretization(params)};
}

// Does a file of the template contain the symbol 'name'?
bool template_contains(const std::filesystem::path &template_dir, const std::string &name) {
  const auto data_in = resolve_template_file(template_dir, "data.in");
  if (!std::filesystem::exists(data_in)) throw std::runtime_error("Can't open " + data_in.string() + " for reading.");
  const auto directory = data_in.parent_path();
  const std::regex symbol("\\b" + name + "\\b");
  for (const auto &entry : std::filesystem::directory_iterator(directory.empty() ? "." : directory)) {
    const auto filename = entry.path().filename().string();
    if (!entry.is_regular_file() || (filename != "data.in" && !filename.starts_with("ham") && !filename.starts_with("op"))) continue;
    std::ifstream input(entry.path());
    for (std::string line; std::getline(input, line);)
      if (line.find(name) != std::string::npos && std::regex_search(line, symbol)) return true;
  }
  return false;
}

// The strength of the hybridization for a template of nrginit, which contains the coupling to the bath as gammaPolCh[1],
// evaluated as sqrt(theta/pi). For the analytic flat band the chain and the coupling are those of direct generation: theta
// includes Gamma and the correction for discretization=Y. A tabulated function contains its strength.
void set_archived_hybridization(NrgChainInvocation &invocation, const Options &options, const ParamSections &sections,
                                const NRG::Params &params) {
  invocation.archived = true;
  auto &configuration = invocation.configuration;
  const auto &settings = sections.values.at("param");
  const auto extra = sections.values.find("extra");
  const auto extra_values = extra == sections.values.end() ? NRG::ParameterSection{} : extra->second;
  const auto Gamma = SIAM::model_parameters(extra_values, NRG::Tools::parse_parameter_double).Gamma;
  if (configuration.band != "flat" || configuration.tables_load) {
    if (Gamma && template_contains(options.template_dir, "gammaPolCh") && !template_contains(options.template_dir, "Gamma"))
      std::cerr << "instantiate: WARNING: Gamma is not used. The strength of the hybridization is given by the tabulated function.\n";
    return;
  }
  if (!invocation.parameters.contains("mMAX")) {
    configuration.mMAX = std::max(80U, 2 * configuration.Nmax);
    invocation.parameters["mMAX"] = std::to_string(configuration.mMAX);
  }
  invocation.flat_band_discretization = SIAM::discretization(params);
  if (!template_contains(options.template_dir, "gammaPolCh")) return;
  if (!Gamma) throw std::invalid_argument(SIAM::missing_hybridization_message(settings));
  invocation.flat_theta = M_PI * std::pow(SIAM::hybridization(*Gamma, params.bandrescale, SIAM::hybridization_correction(params)), 2);
}

// A template that contains the hybridization requires Gamma, or with a flat band Gamma1, Gamma2 or Gamma3 of the channel.
void require_hybridization(const ParamSections &sections, const std::filesystem::path &template_dir) {
  const auto &settings = sections.values.at("param");
  const auto found = sections.values.find("extra");
  const auto extra = found == sections.values.end() ? NRG::ParameterSection{} : found->second;
  if (!SIAM::missing_hybridization(settings, extra)) return;
  const auto refuse = [&](const std::string &symbol) {
    if (template_contains(template_dir, symbol)) throw std::invalid_argument(SIAM::missing_hybridization_message(settings));
  };
  refuse("gammaPolCh"); // in templates of nrginit
  refuse(std::string(SIAM::hybridization_symbol));
  const bool flat = SIAM::setting(settings, "band", "flat") == "flat";
  for (const std::string channel : {"1", "2", "3"})
    if (!flat || !extra.contains("Gamma" + channel)) refuse(std::string(SIAM::channel_hybridization_symbol) + channel);
}

NRG::Tools::NrgChain::WilsonData calculate_template_wilson(const NrgChainInvocation &invocation,
                                                          const std::filesystem::path &directory) {
  // Imported coefficients are in energy units, as written by nrgchain: bandrescale is already included.
  if (invocation.manual_directory)
    return NRG::Tools::NrgChain::load_manual_chain(*invocation.manual_directory, 1, invocation.configuration.Nmax);
  if (invocation.native_asymode) {
    auto wilson = NRG::Tools::NrgChain::calculate_asymode_from_params(invocation.parameters, directory);
    SIAM::scale_chain(wilson.channels.front(), invocation.configuration.bandrescale, false);
    return wilson;
  }
  if (!invocation.flat_band_discretization)
    return NRG::Tools::NrgChain::calculate_from_params(invocation.parameters, invocation.configuration.mode, directory);

  // Match nrginit++ by reconstructing in normalized units before rescaling.
  auto parameters = invocation.parameters;
  parameters.erase("bandrescale");
  auto wilson = NRG::Tools::NrgChain::calculate_from_params(parameters, invocation.configuration.mode, directory, nullptr,
                                                           *invocation.flat_band_discretization);
  auto &channel = wilson.channels.at(0);
  if (!invocation.archived) std::ranges::fill(channel.zeta, 0.0); // archived templates keep the coefficients of nrgchain
  SIAM::scale_chain(channel, invocation.configuration.bandrescale, false);
  write_values(directory / "xi.dat", channel.xi);
  write_values(directory / "zeta.dat", channel.zeta);
  if (invocation.flat_theta) {
    channel.theta = *invocation.flat_theta;
    write_scalar(directory / "theta.dat", channel.theta);
  }
  return wilson;
}

std::string_view nrgchain_mode_name(const NrgChainTableMode mode) {
  switch (mode) {
    case NrgChainTableMode::Calculate: return "parameter-file";
    case NrgChainTableMode::SaveOnly: return "save-only";
    case NrgChainTableMode::LoadAndTridiagonalize: return "load-and-tridiagonalize";
  }
  throw std::logic_error("Unknown nrgchain table mode.");
}

void report_configuration(const Options &options, const NrgChainInvocation &invocation,
                          const std::optional<double> scale_override = std::nullopt) {
  if (options.verbosity == 0) return;

  const auto &values = invocation.parameters;
  const auto &config = invocation.configuration;
  NRG::Tools::ConfigurationReport report("instantiate");
  report.value("verbosity", options.verbosity);
  if (options.wilson_only)
    report.value("mode", "wilson-only");
  else if (options.diag_seed_only)
    report.value("mode", "diag-seed-only");
  else
    report.resolved("mode", "full", "no restricted-mode option");
  report.value("generate_temporaries", options.generate_temporaries);
  report.value("param.file", options.param_filename);
  report.value("nrgchain.mode", invocation.manual_directory ? "manual-chain" : nrgchain_mode_name(config.mode));

  if (!options.wilson_only) {
    report.value("template.directory", options.template_dir);
    const auto data_filename = resolve_template_file(options.template_dir, "data.in");
    report.resolved("template.data", data_filename.string(), "template search");
    DataTemplateReader data_in(data_filename, nullptr, scale_override);
    const auto header = read_template_header(data_in);
    report.value("template.channels", header.channels);
    report.value("template.chain_sites", header.chain_sites);
    report.value("template.subspaces", header.subspaces);
    auto first_sector = data_in.next_data_line();
    if (first_sector && first_sector->starts_with("ENERGY_OFFSET ")) first_sector = data_in.next_data_line();
    if (!first_sector || !data_in.next_data_line() || !data_in.next_data_line())
      throw std::runtime_error("Template contains incomplete seed data after its header.");
    report.resolved("template.scale_factor", data_in.factor(), scale_override ? "current parameters" : "template # SCALE value");
    report.value("matrix.output_precision", 18);
    report.value("matrix.chop_tolerance", 1e-14);
  }

  auto parameter = [&values, &report](const std::string_view name, const std::string_view key, const auto &value,
                                     const std::string_view reason = "nrgchain default") {
    if (values.contains(std::string(key)))
      report.value(name, value);
    else
      report.resolved(name, value, reason);
  };
  auto requested_tridiagonalization = [&](const std::string_view name) {
    if (values.contains("nrgchain_tridiag")) {
      report.value(name, config.requested_tridiagonalize);
      report.value("nrgchain.tridiagonalize.parameter", "nrgchain_tridiag");
      if (values.contains("nrgchains_tridiag"))
        report.value("nrgchain.nrgchains_tridiag.ignored", values.at("nrgchains_tridiag"));
    } else if (values.contains("nrgchains_tridiag")) {
      report.resolved(name, config.requested_tridiagonalize, "legacy nrgchains_tridiag parameter");
      report.value("nrgchain.tridiagonalize.parameter", "nrgchains_tridiag (legacy)");
    } else {
      report.resolved(name, config.requested_tridiagonalize, "nrgchain default");
      report.resolved("nrgchain.tridiagonalize.parameter", "<default>", "no tridiagonalization parameter");
    }
  };

  parameter("nrgchain.Lambda", "Lambda", config.Lambda);
  parameter("nrgchain.z", "z", config.z);
  parameter("nrgchain.bandrescale", "bandrescale", config.bandrescale);
  parameter("nrgchain.xmax", "xmax", config.xmax);
  parameter("nrgchain.Nmax", "Nmax", config.Nmax);
  parameter("nrgchain.mMAX", "mMAX", config.mMAX, NRG::Tools::default_star_length_rule(config.hardgap && config.boundary > 0.0));
  parameter("nrgchain.tridiag_method", "tridiag_method", config.tridiag_method);
  if (config.tridiag_method == "lanczos")
    parameter("nrgchain.preccpp", "preccpp", config.preccpp);
  else
    report.resolved("nrgchain.preccpp", "inactive", "tridiag_method=rkpw; preccpp unused");
  report.value("nrgchain.output_precision", 16);
  parameter("nrgchain.adapt", "adapt", config.adapt);
  parameter("nrgchain.hardgap", "hardgap", config.hardgap);
  if (config.hardgap) parameter("nrgchain.boundary", "boundary", config.boundary);
  else report.resolved("nrgchain.boundary", "inactive", "hardgap=false");
  parameter("nrgchain.rescalexi", "rescalexi", config.rescalexi);
  parameter("nrgchain.band", "band", config.band);
  parameter("nrgchain.dos", "dos", config.dos);
  const auto density_method = NRG::Tools::interpolation_method_name(config.density_interpolation);
  if (config.tables_load || invocation.manual_directory) {
    report.resolved("nrgchain.density_interpolation", "inactive", "coefficient tables are loaded");
    report.resolved("nrgchain.density_integration", "inactive", "coefficient tables are loaded");
  } else if (config.band == "flat") {
    report.resolved("nrgchain.density_interpolation", density_method, "flat density is interpolation-independent");
    report.value("nrgchain.density_integration", "exact interpolant primitive");
  } else {
    parameter("nrgchain.density_interpolation", "density_interpolation", density_method);
    report.value("nrgchain.density_integration", "exact interpolant primitive");
  }

  if (invocation.manual_directory) {
    report.resolved("nrgchain.tridiagonalize", false, "tri=manual");
  } else if (config.mode == NrgChainTableMode::Calculate) {
    parameter("nrgchain.tables_save", "nrgchain_tables_save", config.tables_save);
    parameter("nrgchain.tables_load", "nrgchain_tables_load", config.tables_load);
    requested_tridiagonalization("nrgchain.tridiagonalize");
  } else {
    parameter("nrgchain.tables_save.requested", "nrgchain_tables_save", config.requested_tables_save);
    parameter("nrgchain.tables_load.requested", "nrgchain_tables_load", config.requested_tables_load);
    requested_tridiagonalization("nrgchain.tridiagonalize.requested");
    const auto reason = config.mode == NrgChainTableMode::SaveOnly ? "save-only mode override"
                                                                   : "load-and-tridiagonalize mode override";
    report.resolved("nrgchain.tables_save", config.tables_save, reason);
    report.resolved("nrgchain.tables_load", config.tables_load, reason);
    report.resolved("nrgchain.tridiagonalize", config.tridiagonalize, reason);
  }

  if (invocation.manual_directory) {
    report.value("nrgchain.density_source", "manual-coefficients");
    report.resolved("nrgchain.dos.active", false, "band=manual");
    for (const auto *name : {"xi", "zeta", "theta"})
      report.value(std::string("nrgchain.") + name + "_input", (*invocation.manual_directory / (std::string(name) + ".dat")).string());
  } else if (config.tables_load) {
    report.resolved("nrgchain.density_source", "coefficient-tables", "tables_load=true");
    report.resolved("nrgchain.dos.active", false, "coefficient tables are loaded");
    report.value("nrgchain.theta_input", "theta.dat");
  } else if (config.band == "flat") {
    report.value("nrgchain.density_source", "flat");
    report.resolved("nrgchain.dos.active", false, "flat band");
  } else {
    report.value("nrgchain.density_source", "dos-file");
    report.value("nrgchain.dos.active", true);
    report.value("nrgchain.f_positive", "FSOL.dat");
    report.value("nrgchain.f_negative", "FSOLNEG.dat");
    if (config.adapt) {
      report.value("nrgchain.g_positive", "GSOL.dat");
      report.value("nrgchain.g_negative", "GSOLNEG.dat");
    }
  }

  if (!options.wilson_only) {
    report.value("output.stdout", "E_gs");
  } else {
    report.resolved("output.stdout", "none", "wilson-only mode");
  }
  if (!options.wilson_only && !options.diag_seed_only) {
    report.value("output.data", "data");
  } else {
    report.resolved("output.data", "inactive", "restricted mode");
  }
  if (options.wilson_only || options.diag_seed_only || options.generate_temporaries) {
    report.value("output.wilson_theta", "theta1.dat");
    report.value("output.wilson_xi", "xi1.dat");
    report.value("output.wilson_zeta", "zeta1.dat");
  } else {
    report.resolved("output.wilson_files", "temporary", "full mode without --generate-temporaries");
  }
  if (options.diag_seed_only || options.generate_temporaries) {
    const auto sections = parse_param_sections(options.param_filename);
    std::string section_outputs;
    for (const auto &[section, lines] : sections.lines) {
      (void)lines;
      if (!section_outputs.empty()) section_outputs += ',';
      section_outputs += options.param_filename + "." + section;
    }
    report.value("output.parameter_sections", section_outputs.empty() ? "none" : section_outputs);
  }
  if (options.diag_seed_only) {
    report.value("output.seed_artifacts", "ham*,val,vec*");
  } else if (options.generate_temporaries) {
    report.value("output.legacy_artifacts", "parameter sections, Wilson tables, ham*, val, vec*");
  } else {
    report.resolved("output.legacy_artifacts", "inactive", "--generate-temporaries not selected");
  }
  report.write(std::cerr);
}

// A complex entry is written as (re,im), as nrginit++ writes it.
std::complex<double> parse_complex_value(const std::string &token, const std::string &context) {
  std::istringstream in(token);
  std::complex<double> value;
  if (!(in >> value) || !(in >> std::ws).eof() || !std::isfinite(value.real()) || !std::isfinite(value.imag()))
    throw std::runtime_error("Invalid complex matrix element '" + token + "' for " + context + ".");
  return value;
}

template <typename S>
NRG::Matrix_traits<S> parse_inline_matrix(const std::vector<std::string> &rows, const size_t expected_cols, const std::string &context) {
  NRG::Matrix_traits<S> matrix(static_cast<Eigen::Index>(rows.size()), static_cast<Eigen::Index>(expected_cols));
  for (size_t row = 0; row < rows.size(); ++row) {
    const auto tokens = fields(rows[row]);
    if (tokens.size() != expected_cols)
      throw std::runtime_error("Inline matrix dimension mismatch for " + context + ".");
    for (size_t col = 0; col < expected_cols; ++col) {
      auto &entry = matrix(static_cast<Eigen::Index>(row), static_cast<Eigen::Index>(col));
      if constexpr (std::is_same_v<S, double>) entry = parse_double_value(tokens[col], context);
      else entry = tokens[col].starts_with('(') ? parse_complex_value(tokens[col], context) : S(parse_double_value(tokens[col], context));
    }
  }
  return matrix;
}

double chop(const double value) { return std::abs(value) > 1e-14 ? value : 0.0; }

template <typename S>
void write_matrix(std::ostream &out, const NRG::Matrix_traits<S> &matrix) {
  out << std::setprecision(18);
  for (Eigen::Index row = 0; row < matrix.rows(); ++row) {
    for (Eigen::Index col = 0; col < matrix.cols(); ++col) {
      if (col != 0) out << ' ';
      const auto value = matrix(row, col);
      if constexpr (std::is_same_v<S, double>) out << chop(value);
      else out << S(chop(value.real()), chop(value.imag()));
    }
    out << '\n';
  }
}

// Seed eigenvectors, one per row: a real row has its first largest component positive, a complex one real and positive.
template <typename S>
auto diagonalise_seed(NRG::Matrix_traits<S> &matrix) {
  if constexpr (std::is_same_v<S, double>) {
    auto raw = NRG::diagonalise_dsyev(matrix);
    NRG::Spawn::canonicalize_seed_eigenvectors(raw.vec);
    return raw;
  } else {
    auto raw = NRG::diagonalise_zheev(matrix);
    NRG::Spawn::canonicalize_seed_eigenvectors(raw.vec);
    return raw;
  }
}

template <typename S>
SeedData<S> read_seed_data(DataTemplateReader &data_in, const size_t subspaces, NRG::Spawn::BasicMatrixEvaluator<S> &evaluator,
                           const std::filesystem::path &template_dir, const bool write_legacy_outputs,
                           const std::filesystem::path &output_dir = ".", SeedDerivativeEvaluators *derivatives = nullptr) {
  constexpr bool complex = !std::is_same_v<S, double>;
  if (complex && (write_legacy_outputs || derivatives))
    throw std::invalid_argument("A complex template supports neither --generate-temporaries, --diag-seed-only nor adaptive broadening.");
  SeedData<S> seed;
  double offset = 0.0;
  double offset_derivative = 0.0;

  for (size_t subspace = 0; subspace < subspaces; ++subspace) {
    auto qn_line = data_in.next_data_line();
    if (subspace == 0 && qn_line && qn_line->starts_with("ENERGY_OFFSET ")) {
      const auto recipe = "{{" + qn_line->substr(std::string_view("ENERGY_OFFSET ").size()) + "}}";
      const auto evaluate_offset = [&](auto &eval) {
        const auto matrix = eval.evaluate_matrix(recipe, "ENERGY_OFFSET");
        if (matrix.rows() != 1 || matrix.cols() != 1) throw std::runtime_error("ENERGY_OFFSET must be a scalar recipe.");
        const auto value = matrix(0, 0);
        if (!std::isfinite(std::real(value)) || std::imag(value) != 0.0)
          throw std::runtime_error("ENERGY_OFFSET must be finite and real.");
        return std::real(value);
      };
      offset = evaluate_offset(evaluator);
      if (derivatives) {
        const auto &stencil = derivatives->stencil;
        offset_derivative = stencil.weight_first * (evaluate_offset(derivatives->first) - offset) +
                            stencil.weight_second * (evaluate_offset(derivatives->second) - offset);
      }
      qn_line = data_in.next_data_line();
    }
    const auto size_line = data_in.next_data_line();
    const auto diag_line = data_in.next_data_line();
    if (!qn_line || !size_line || !diag_line) throw std::runtime_error("Unexpected end of data.in while reading subspaces.");
    if (subspace == 0) seed.factor = data_in.factor();

    const auto qn = parse_invar_line(*qn_line, "seed subspace");
    const auto qn_name = legacy_qn_name(qn);
    const auto expected_size = parse_size_t_value(*size_line, "subspace size for " + qn_name);
    if (expected_size == 0) throw std::runtime_error("Invalid subspace size for " + qn_name + ".");

    std::istringstream diag_stream(*diag_line);
    std::string keyword, matrix_file;
    diag_stream >> keyword >> matrix_file;
    if (keyword != "DIAG" || matrix_file.empty()) throw std::runtime_error("Expected DIAG line for " + qn_name + ".");

    const auto recipe = read_text_file(resolve_template_file(template_dir, matrix_file));
    for (const auto &text : {*qn_line, *size_line, recipe})
      for (const char ch : text + '\n') {
        seed.basis_fingerprint ^= static_cast<unsigned char>(ch);
        seed.basis_fingerprint *= NRG::checkpoint_fingerprint_prime;
      }
    auto matrix = evaluator.evaluate_matrix(recipe, matrix_file);
    if (matrix.rows() != static_cast<Eigen::Index>(expected_size) || matrix.cols() != static_cast<Eigen::Index>(expected_size))
      throw std::runtime_error("Matrix dimension mismatch for " + qn_name + ".");

    if constexpr (!complex) {
      if (write_legacy_outputs) {
        auto physical_matrix = matrix;
        physical_matrix.diagonal().array() += offset;
        save_text_matrix(output_dir / ("ham." + qn_name), physical_matrix);
        save_text_matrix(output_dir / "ham", physical_matrix);
      }
    }

    NRG::Matrix_traits<double> physical_derivative;
    if constexpr (!complex) {
      if (derivatives) {
        const auto first = derivatives->first.evaluate_matrix(recipe, matrix_file);
        const auto second = derivatives->second.evaluate_matrix(recipe, matrix_file);
        if (first.rows() != matrix.rows() || first.cols() != matrix.cols() || second.rows() != matrix.rows() || second.cols() != matrix.cols())
          throw std::invalid_argument("Neighboring twists changed the seed dimensions.");
        const auto &stencil = derivatives->stencil;
        physical_derivative = stencil.weight_first * (first - matrix) + stencil.weight_second * (second - matrix);
        physical_derivative.diagonal().array() += offset_derivative;
      }
    }
    auto raw = diagonalise_seed<S>(matrix);
    if constexpr (!complex) {
      if (derivatives) {
        const NRG::Matrix_traits<double> rotated = raw.vec * physical_derivative * raw.vec.transpose();
        seed.derivatives.emplace(qn, (rotated + rotated.transpose()) * 0.5);
      }
    }
    for (auto &value : raw.val) value *= seed.factor;
    if (!raw.val.empty()) seed.smallest = std::min(seed.smallest, raw.val.front());

    if constexpr (!complex) {
      if (write_legacy_outputs) {
        auto physical_values = raw.val;
        for (auto &value : physical_values) value += offset * seed.factor;
        save_values(output_dir / "val", physical_values);
        save_binary_matrix(output_dir / "vec", raw.vec);
        save_binary_matrix(output_dir / ("vec." + qn_name), raw.vec);
      }
    }

    if (seed.dimensions.contains(qn)) throw std::runtime_error("Duplicate seed subspace " + qn_name + ".");
    seed.dimensions[qn] = expected_size;
    seed.eigenvectors[qn] = raw.vec;
    seed.subspaces.push_back(SeedSubspace<S>{*qn_line, qn, expected_size, std::move(raw.val), std::move(raw.vec)});
  }

  if (seed.subspaces.empty() || seed.smallest == std::numeric_limits<double>::max())
    throw std::runtime_error("No seed subspaces found in data.in.");
  seed.ground_energy = seed.smallest / seed.factor + offset;
  if (!std::isfinite(seed.ground_energy)) throw std::runtime_error("Nonfinite seed ground energy.");
  return seed;
}

// seed.vec: the seed eigenvectors in the template basis, one eigenvector per row, in the order of the eigenvalues in
// data. Two runs instantiated from one template (equal basis fingerprints) give the overlap V_f V_i^T of their seed
// eigenbases, the starting point of the TDNRG overlap recursion (docs/docs/tdnrg.md).
template <typename S>
void write_seed_vectors(const std::filesystem::path &filename, const SeedData<S> &seed, const std::uint64_t data_fingerprint) {
  std::ostringstream out;
  out << "# NRG Ljubljana seed eigenvectors\n"
      << "# Per subspace: quantum numbers, dimension, eigenvalues as in data, then one eigenvector per row.\n"
      << "basis " << seed.basis_fingerprint << '\n'
      << "data " << data_fingerprint << '\n'
      << "subspaces " << seed.subspaces.size() << '\n';
  // Complex entries as real and imaginary parts.
  if constexpr (!std::is_same_v<S, double>) out << "values complex\n";
  out << std::setprecision(18);
  for (const auto &subspace : seed.subspaces) {
    out << subspace.qn_line << '\n' << subspace.dimension << '\n';
    for (size_t i = 0; i < subspace.eigenvalues.size(); ++i) out << (i ? " " : "") << subspace.eigenvalues[i] - seed.smallest;
    out << '\n';
    for (Eigen::Index row = 0; row < subspace.eigenvectors.rows(); ++row) {
      for (Eigen::Index col = 0; col < subspace.eigenvectors.cols(); ++col) {
        const auto value = subspace.eigenvectors(row, col);
        if constexpr (std::is_same_v<S, double>) out << (col ? " " : "") << value;
        else out << (col ? " " : "") << value.real() << ' ' << value.imag();
      }
      out << '\n';
    }
  }
  write_text_file_checked(filename, out.str());
}

template <typename S>
void write_seed_energy_block(std::ostream &out, const SeedData<S> &seed) {
  out << std::setprecision(18);
  for (const auto &subspace : seed.subspaces) {
    out << subspace.qn_line << '\n';
    out << subspace.dimension << '\n';
    for (size_t i = 0; i < subspace.eigenvalues.size(); ++i) {
      if (i != 0) out << ' ';
      out << subspace.eigenvalues[i] - seed.smallest;
    }
    out << '\n';
  }
}

template <typename S>
NRG::Matrix_traits<S> read_operator_matrix(DataTemplateReader &data_in, const std::string &first_line,
                                                const size_t rows, const size_t cols,
                                                NRG::Spawn::BasicMatrixEvaluator<S> &evaluator,
                                                const std::filesystem::path &template_dir,
                                                const std::string &context) {
  if (!first_line.empty() && first_line.front() == 'o') {
    auto matrix = evaluator.evaluate_matrix(read_text_file(resolve_template_file(template_dir, first_line)), first_line);
    if (matrix.rows() != static_cast<Eigen::Index>(rows) || matrix.cols() != static_cast<Eigen::Index>(cols))
      throw std::runtime_error("Matrix dimension mismatch for " + context + ".");
    return matrix;
  }

  std::vector<std::string> matrix_rows;
  matrix_rows.push_back(first_line);
  for (size_t row = 1; row < rows; ++row) {
    const auto line = data_in.next_data_line();
    if (!line) throw std::runtime_error("Unexpected end of data.in while reading matrix for " + context + ".");
    matrix_rows.push_back(*line);
  }
  return parse_inline_matrix<S>(matrix_rows, cols, context);
}

template <typename S>
MatrixBlockData<S> read_matrix_block(const std::string &header_line, DataTemplateReader &data_in, const SeedData<S> &seed,
                                     NRG::Spawn::BasicMatrixEvaluator<S> &evaluator, const std::filesystem::path &template_dir) {
  const auto count_line = data_in.next_data_line();
  if (!count_line) throw std::runtime_error("Unexpected end of data.in while reading matrix-element count.");
  const auto count = parse_size_t_value(*count_line, "matrix-element count");

  MatrixBlockData<S> block;
  block.header_line = header_line;
  block.block_type = header_line.front();
  block.elements.reserve(count);

  for (size_t i = 0; i < count; ++i) {
    const auto qn_line = data_in.next_data_line();
    if (!qn_line) throw std::runtime_error("Unexpected end of data.in while reading matrix-element quantum numbers.");
    const auto [qn1, qn2] = parse_invar_pair_line(*qn_line, "matrix-element block");
    const auto qn1_name = legacy_qn_name(qn1);
    const auto qn2_name = legacy_qn_name(qn2);
    const auto dim1_it = seed.dimensions.find(qn1);
    const auto dim2_it = seed.dimensions.find(qn2);
    if (dim1_it == seed.dimensions.end() || dim2_it == seed.dimensions.end())
      throw std::runtime_error("Matrix-element block references unknown subspace " + qn1_name + " -> " + qn2_name + ".");
    const auto vec1_it = seed.eigenvectors.find(qn1);
    const auto vec2_it = seed.eigenvectors.find(qn2);
    if (vec1_it == seed.eigenvectors.end() || vec2_it == seed.eigenvectors.end())
      throw std::runtime_error("Missing eigenvectors for subspace " + qn1_name + " -> " + qn2_name + ".");
    const auto dim1 = dim1_it->second;
    const auto dim2 = dim2_it->second;

    const auto first_matrix_line = data_in.next_data_line();
    if (!first_matrix_line) throw std::runtime_error("Unexpected end of data.in while reading matrix for " + qn1_name + " -> " + qn2_name + ".");
    const auto matrix = read_operator_matrix(data_in, *first_matrix_line, dim1, dim2, evaluator, template_dir, qn1_name + " -> " + qn2_name);
    // Rows of the eigenvector matrices are the seed eigenstates: O' = V1 O V2^+.
    NRG::Matrix_traits<S> transformed;
    if constexpr (std::is_same_v<S, double>) {
      const auto intermediate = NRG::matrix_prod<double>(matrix, NRG::trans(vec2_it->second));
      transformed = NRG::matrix_prod<double>(vec1_it->second, intermediate);
    } else {
      transformed = vec1_it->second * matrix * vec2_it->second.adjoint();
    }
    block.elements.push_back(MatrixElementData<S>{*qn_line, qn1, qn2, std::move(transformed)});
  }

  return block;
}

template <typename S>
void write_matrix_block(std::ostream &out, const MatrixBlockData<S> &block) {
  out << block.header_line << '\n';
  out << block.elements.size() << '\n';
  for (const auto &element : block.elements) {
    out << element.qn_line << '\n';
    write_matrix<S>(out, element.matrix);
  }
}

bool is_operator_block(const char block_type) {
  return block_type == 's' || block_type == 'p' || block_type == 'd' || block_type == 'v' || block_type == 't' ||
         block_type == 'o' || block_type == 'g' || block_type == 'q';
}

template <typename S>
TemplateTailData<S> process_template_tail(DataTemplateReader &data_in, std::ostream &out, const SeedData<S> &seed,
                                          NRG::Spawn::BasicMatrixEvaluator<S> &evaluator, const std::filesystem::path &template_dir,
                                          const size_t expected_wilson_blocks) {
  TemplateTailData<S> tail;
  size_t wilson_blocks = 0;
  while (const auto line = data_in.next_data_line()) {
    const auto block_type = line->front();
    if (block_type == 'f') {
      if (++wilson_blocks > expected_wilson_blocks)
        throw std::runtime_error("More Wilson-chain operator blocks than expected for the selected symmetry in data.in.");
      auto block = read_matrix_block(*line, data_in, seed, evaluator, template_dir);
      write_matrix_block(out, block);
      tail.matrix_blocks.push_back(std::move(block));
      continue;
    }

    if (*line == "e") {
      const auto discarded = data_in.next_data_line();
      if (!discarded) throw std::runtime_error("Missing placeholder GS energy after e block in data.in.");
      out << "e\n" << std::setprecision(18) << seed.ground_energy << '\n';
      tail.has_ground_energy = true;
      tail.ground_energy = seed.ground_energy;
      continue;
    }

    if (block_type == 'z' || block_type == 'Z' || block_type == 'T') break;

    if (is_operator_block(block_type)) {
      auto block = read_matrix_block(*line, data_in, seed, evaluator, template_dir);
      write_matrix_block(out, block);
      tail.matrix_blocks.push_back(std::move(block));
      continue;
    }

    throw std::runtime_error("Unsupported data.in block: " + *line);
  }

  if (wilson_blocks != expected_wilson_blocks)
    throw std::runtime_error("Wilson-chain operator block count does not match the selected symmetry.");
  if (!tail.has_ground_energy) throw std::runtime_error("Missing e block in template/data.in.");
  return tail;
}

void write_coefficient_table(std::ostream &out, const std::vector<double> &values, const size_t max_index) {
  if (values.size() <= max_index) throw std::runtime_error("Wilson coefficient table is shorter than Nmax.");
  out << max_index << '\n';
  out << std::setprecision(16);
  for (size_t i = 0; i <= max_index; ++i) out << values[i] << '\n';
}

void write_z_coefficients(std::ostream &out, const NRG::Tools::NrgChain::WilsonData &wilson, const size_t coefchannels,
                          const size_t max_index) {
  if (wilson.channels.size() != coefchannels)
    throw std::runtime_error("Only one coefficient table per physical channel is supported in this instantiate slice.");
  out << "z\n";
  for (const auto &channel : wilson.channels) write_coefficient_table(out, channel.xi, max_index);
  for (const auto &channel : wilson.channels) write_coefficient_table(out, channel.zeta, max_index);
}

void write_x_coefficients(std::ostream &out, const NRG::Workflow::detail::QSMixing &mixing, const size_t nmax) {
  out << "X\n";
  write_coefficient_table(out, mixing.hopping, nmax);
  write_coefficient_table(out, mixing.hopping, nmax);
  write_coefficient_table(out, mixing.onsite, nmax);
  write_coefficient_table(out, std::vector<double>(nmax + 1, 0.0), nmax);
}

// Parameters that an nrginit++ template fixes at zero (terms that break the symmetry): refuse other values.
void check_fixed_parameters(const std::filesystem::path &template_file, const ParamSections &sections) {
  std::ifstream input(template_file);
  std::string line;
  for (int i = 0; i < 8 && std::getline(input, line); i++) {
    if (!line.starts_with(SIAM::template_fixed_marker)) continue;
    const NRG::ParameterSection empty;
    const auto extra = sections.values.find("extra");
    const auto &extra_values = extra == sections.values.end() ? empty : extra->second;
    auto values = numeric_variables(extra_values);
    const auto model = SIAM::model_parameters(extra_values, NRG::Tools::parse_parameter_double);
    if (model.U) values.try_emplace("U", *model.U);
    if (model.delta) values.try_emplace("delta", *model.delta);
    if (model.Gamma) values.try_emplace("Gamma", *model.Gamma);
    std::istringstream names(line.substr(SIAM::template_fixed_marker.size()));
    for (std::string name; names >> name;)
      if (const auto value = values.find(name); value != values.end() && value->second != 0.0)
        throw std::invalid_argument(fmt::format("This template fixes {}=0: its term breaks the symmetry. Generate data directly "
                                                "with nrginit++ for {}={}.", name, name, value->second));
  }
}

template <typename S = double>
NRG::Spawn::BasicMatrixEvaluator<S> make_matrix_evaluator(const ParamSections &sections, const NRG::Tools::NrgChain::WilsonData &wilson,
                                                 const NRG::Workflow::detail::QSMixing *mixing = nullptr,
                                                 const NRG::Params *flat_siam_params = nullptr,
                                                 const std::optional<std::vector<double>> &pairing_gaps = std::nullopt) {
  const auto pairing_gap = pairing_gaps ? std::optional<double>(pairing_gaps->front()) : std::nullopt;
  NRG::Spawn::MatrixEvalContext context;
  const auto extra = sections.values.find("extra");
  if (extra != sections.values.end()) context.variables = numeric_variables(extra->second);
  if (flat_siam_params) {
    const NRG::ParameterSection empty;
    const auto model = SIAM::model_parameters(extra == sections.values.end() ? empty : extra->second, NRG::Tools::parse_parameter_double);
    if (model.U) context.variables["U"] = *model.U;
    if (model.delta) context.variables["delta"] = *model.delta;
    const auto correction = SIAM::hybridization_correction(*flat_siam_params);
    const auto &channel = wilson.channels.front();
    const bool asymode = SIAM::setting(sections.values.at("param"), "band") == "asymode";
    // theta.dat holds the integral over the band in energy units; the flat-band weight refers to the band [-1,1].
    const bool manual = flat_siam_params->tri.value() == "manual";
    const double band = flat_siam_params->bandrescale;
    std::optional<double> hybridization; // empty if Gamma is missing and the template does not contain it
    if (asymode) hybridization = SIAM::asymode_hybridization(channel.theta);
    else if (model.Gamma) hybridization = SIAM::hybridization(*model.Gamma, manual ? 1.0 : band, correction, manual ? channel.theta : 2.0);
    if (hybridization) context.variables[std::string(SIAM::hybridization_symbol)] = *hybridization;
    if (pairing_gap) context.flat_hybridization = hybridization;
    context.variables[std::string(SIAM::bath_onsite_symbol)] = channel.zeta.front();
    // The legacy per-channel hybridizations, as in direct generation: from Gamma1, Gamma2, Gamma3 with a flat band.
    for (size_t i = 1; i <= 3; ++i) {
      const auto width = context.variables.find("Gamma" + std::to_string(i));
      const bool flat = SIAM::setting(sections.values.at("param"), "band", "flat") == "flat";
      const auto symbol = std::string(SIAM::channel_hybridization_symbol) + std::to_string(i);
      if (flat && width != context.variables.end()) context.variables[symbol] = std::sqrt(2.0 / M_PI * correction * band * width->second);
      else if (hybridization) context.variables[symbol] = *hybridization;
    }
  }
  context.wilson = wilson;
  context.mixing = mixing;
  context.pairing_gap = pairing_gap;
  // Recipes of symmetries that admit pairing (SPU1, NONE, P, SPZ4, ...) contain the bath pairing symbol even without a
  // gap; it is then zero, as in direct generation.
  // A template of several channels uses one pairing symbol per channel, or (mirror symmetry) a common symbol that is
  // defined only if all gaps are equal.
  const bool equal_gaps = !pairing_gaps || std::ranges::all_of(*pairing_gaps, [&](const double gap) { return gap == pairing_gaps->front(); });
  if (equal_gaps) context.variables[std::string(SIAM::bath_pairing_symbol)] = pairing_gap ? *pairing_gap : 0.0;
  for (size_t channel = 0; channel < (pairing_gaps ? pairing_gaps->size() : 0); ++channel)
    context.variables[SIAM::channel_pairing_symbol(channel)] = (*pairing_gaps)[channel];
  return NRG::Spawn::BasicMatrixEvaluator<S>(std::move(context));
}

void write_derivative_input(const std::filesystem::path &path, const std::filesystem::path &data, const NRG::Params &params,
                            const SeedData<> &seed, size_t nmax, const NRG::ZStencil &stencil,
                            const NRG::Tools::NrgChain::WilsonData &base, const NRG::Tools::NrgChain::WilsonData &first,
                            const NRG::Tools::NrgChain::WilsonData &second) {
  std::ostringstream out;
  NRG::Tools::write_scalar_seed_derivatives(out, data, params, params.channels, nmax, seed.derivatives);
  NRG::Tools::write_scalar_chain_derivatives(out, nmax, stencil, base.channels, first.channels, second.channels);
  write_text_file_checked(path, out.str());
}

class ScopedCoutRedirect {
 private:
  std::ostringstream sink;
  std::streambuf *old_buffer = nullptr;

 public:
  ScopedCoutRedirect() : old_buffer(std::cout.rdbuf(sink.rdbuf())) {}
  ScopedCoutRedirect(const ScopedCoutRedirect &) = delete;
  ScopedCoutRedirect &operator=(const ScopedCoutRedirect &) = delete;
  ~ScopedCoutRedirect() { std::cout.rdbuf(old_buffer); }
};

std::unique_ptr<NRG::Params> make_instantiate_params(const std::string &param_filename,
                                                     const std::filesystem::path &workdir_parent = ".") {
  ScopedCoutRedirect quiet;
  auto workdir = std::make_unique<NRG::Workdir>(workdir_parent.string(), true);
  auto params = std::make_unique<NRG::Params>(param_filename, "param", std::move(workdir), true, true);
  params->silent = true;
  return params;
}

void initialize_template_symmetry(NRG::Params &params, const TemplateHeader &header) {
  if (params.symtype.value().empty()) throw std::runtime_error("Parameter symtype must be set before parsing template/data.in.");
  ScopedCoutRedirect quiet;
  const auto symmetry = NRG::set_symmetry<double>(params, params.symtype.value(), header.channels);
  (void)symmetry;
}

void validate_generated_data(const std::string &param_filename, const std::string &data_text,
                             const std::filesystem::path &workdir_parent = ".", const bool complex = false) {
  std::istringstream data_in(data_text);
  ScopedCoutRedirect quiet;
  auto params = make_instantiate_params(param_filename, workdir_parent);
  if (complex) {
    const NRG::InputData<std::complex<double>> input(*params, data_in);
  } else {
    const NRG::InputData<double> input(*params, data_in);
  }
}

// Parse the spin exactly: a rounded floating-point value must not select a different multiplet.
int parse_twice_spin(std::string_view text) {
  if (text.starts_with('-')) throw std::invalid_argument("spin must be nonnegative");
  const bool fraction = text.ends_with("/2");
  if (fraction) text.remove_suffix(2);
  bool half = false;
  if (!fraction) {
    if (const auto dot = text.find('.'); dot != std::string_view::npos) {
      auto digits = text.substr(dot+1);
      while (digits.ends_with('0')) digits.remove_suffix(1);
      if (!digits.empty() && digits != "5") throw std::invalid_argument("spin must be an integer or half-integer");
      half = digits == "5";
      if (dot == 0 && half) return 1;
      text = text.substr(0,dot);
    }
  }
  const auto n = NRG::Tools::parse_parameter_int(text,"spin");
  if (n < 0 || n > std::numeric_limits<int>::max()/2) throw std::invalid_argument("spin outside the supported range");
  return fraction ? n : 2*n + int(half);
}

void run_sp2k(const Options &options) {
  if (int(options.sp2k_kondo)+int(options.sp2k_impurity.has_value())+int(options.sp2k_anderson_hund)+int(options.sp2k_fundamental_kondo) != 1)
    throw std::invalid_argument("Select only one SP2K initializer");
  if (options.wilson_only || options.diag_seed_only || options.generate_temporaries || options.template_dir != "template")
    throw std::invalid_argument("The SP2K initializer uses its own seed and writes a complete data file");
  auto parameters = read_nrgchain_parameters(options.param_filename);
  parameters.try_emplace("band", "flat");
  const auto config = resolve_nrgchain_configuration(parameters, NrgChainTableMode::Calculate);
  validate_instantiation_configuration(config, false);
  validate_workflow_nmax(config.Nmax);
  if (config.band != "flat" && config.band != "powerlaw" && config.band != "asymode")
    throw std::invalid_argument("SP2K requires band=flat, powerlaw, or asymode");
  if (config.adapt || config.tables_load || config.tables_save)
    throw std::invalid_argument("SP2K requires direct fixed-mesh generation");
  if (config.hardgap && config.band != "asymode")
    throw std::invalid_argument("SP2K hardgap requires band=asymode");
  if (parameters.contains("exponent") != (config.band == "powerlaw"))
    throw std::invalid_argument("Specify exponent exactly for band=powerlaw");

  const auto destination = std::filesystem::absolute("data");
  NRG::Workdir staging(destination.parent_path().string(), true);
  const std::filesystem::path directory(staging.get());
  auto params = make_instantiate_params(options.param_filename, directory);
  if (config.band == "powerlaw") {
    if (params->discretization != "Y" && params->discretization != "Z")
      throw std::invalid_argument("SP2K powerlaw requires discretization=Y or Z");
    params->bath_exponent = NRG::Tools::parse_parameter_double(parameters.at("exponent"), "exponent");
    if (!(params->bath_exponent > -1.)) throw std::invalid_argument("powerlaw requires a finite exponent > -1");
  }
  const auto &extra = params->extra_params;
  const auto get_coupling = [&extra](const std::string &key, double fallback) {
    const auto it = extra.find(key);
    return it != extra.end() ? NRG::Tools::parse_parameter_double(it->second,key) : fallback;
  };
  const bool complex = parameters.contains("options") && parameters.at("options").find("COMPLEX") != std::string::npos;
  std::ostringstream data;
  size_t channels;
  const bool grouped = NRG::is_grouped_symplectic(params->symtype.value());
  if (!grouped && (extra.contains("groups") || extra.contains("exchange")))
    throw std::invalid_argument("[extra] groups and exchange require SP2KGSU2 or SP2KGSZ");
  if (options.sp2k_fundamental_kondo) {
    if (params->symtype != "SP2KSU2") throw std::invalid_argument("--sp2k-fundamental-kondo requires symtype=SP2KSU2");
    for (const auto &[key,value] : extra)
      if (key != "channels" && key != "jsp") throw std::invalid_argument("Unknown fundamental Kondo parameter: " + key);
    if (!extra.contains("channels") || (!options.bath_only && !extra.contains("jsp")))
      throw std::invalid_argument("--sp2k-fundamental-kondo requires channels and jsp in [extra] (jsp optional for --bath-only)");
    const auto model = NRG::SP2K::fundamental_kondo(NRG::Tools::parse_parameter_int(extra.at("channels"),"channels"),get_coupling("jsp",0.));
    channels = model.channels;
    if (options.bath_only)
      NRG::write_sp2k_kondo_seed(data,*params,config.Nmax,{channels,0.,0.,0.,true,complex});
    else
      NRG::SP2K::SP2KSeedBuilder(model).write(data,*params,config.Nmax,complex);
  } else if (options.sp2k_anderson_hund) {
    if (params->symtype != "SP2KSU2") throw std::invalid_argument("--sp2k-anderson-hund requires symtype=SP2KSU2");
    for (const auto &[key,value] : extra)
      if (key != "channels" && key != "JH" && key != "V") throw std::invalid_argument("Unknown Anderson-Hund model parameter: " + key);
    if (!extra.contains("channels") || !extra.contains("JH") || !extra.contains("V"))
      throw std::invalid_argument("--sp2k-anderson-hund requires channels, JH and V in [extra]");
    const auto model = NRG::SP2K::anderson_hund(NRG::Tools::parse_parameter_int(extra.at("channels"),"channels"),
                                                NRG::Tools::parse_parameter_double(extra.at("JH"),"JH"),
                                                NRG::Tools::parse_parameter_double(extra.at("V"),"V"));
    channels = model.channels;
    NRG::SP2K::SP2KSeedBuilder(model).write(data,*params,config.Nmax,complex);
  } else if (options.sp2k_impurity) {
    if (grouped) throw std::invalid_argument("Use --sp2k-kondo for grouped symplectic symmetry");
    const auto model = NRG::Tools::read_sp2k_model(*options.sp2k_impurity);
    channels = model.channels;
    if (extra.contains("channels") && NRG::Tools::parse_parameter_int(extra.at("channels"),"channels") != int(channels))
      throw std::invalid_argument("SP2K impurity channel count disagrees with [extra] channels");
    for (const auto key : {"spin","jz","jperp","anisotropy","B","D4","E","Bx","By","spinmatrix"})
      if (extra.contains(key)) throw std::invalid_argument(std::string("Specify the impurity in the model file; remove [extra] ") + key);
    NRG::SP2K::SP2KSeedBuilder(model).write(data,*params,config.Nmax,complex);
  } else {
    for (const auto &[key,value] : extra) {
      static const std::set<std::string> known{"channels", "jz", "jperp", "anisotropy", "B", "spin", "D4", "E", "Bx", "By", "spinmatrix", "groups", "exchange"};
      if (!known.contains(key)) throw std::invalid_argument("Unknown Kondo parameter: " + key);
    }
    if (!extra.contains("channels")) throw std::invalid_argument("--sp2k-kondo requires channels in [extra]");
    const auto parsed_channels = NRG::Tools::parse_parameter_int(extra.at("channels"), "channels");
    if (parsed_channels < 1) throw std::invalid_argument("channels must be a positive integer.");
    channels = static_cast<size_t>(parsed_channels);
    const auto jz = get_coupling("jz", options.bath_only || grouped ? 0. : std::numeric_limits<double>::quiet_NaN());
    if (!std::isfinite(jz)) throw std::invalid_argument("--sp2k-kondo requires finite jz in [extra]");
    const int twice_spin = extra.contains("spin") ? parse_twice_spin(extra.at("spin")) : 2;
    NRG::SP2KKondo model{channels,jz,get_coupling("jperp",jz),get_coupling("anisotropy",0.),options.bath_only,complex,
                         get_coupling("B",0.),twice_spin,get_coupling("D4",0.)};
    model.rhombic = get_coupling("E",0.);
    model.bx = get_coupling("Bx",0.);
    model.by = get_coupling("By",0.);
    if (extra.contains("spinmatrix")) {
      for (const auto &entry : fields(extra.at("spinmatrix")))
        model.spin_matrix.push_back(parse_complex_value(entry,"spinmatrix"));
      if (model.spin_matrix.empty()) throw std::invalid_argument("Empty spinmatrix");
    }
    if (grouped) {
      if (!extra.contains("groups") || extra.contains("jz") || extra.contains("jperp"))
        throw std::invalid_argument("Grouped symplectic symmetry requires groups and uses exchange instead of jz and jperp");
      params->sp_groups = NRG::Symplectic::parse_groups(extra.at("groups"),channels);
      if (options.bath_only && !extra.contains("exchange")) model.exchange.resize(params->sp_groups.size());
      if (extra.contains("exchange")) {
        std::istringstream input(extra.at("exchange"));
        for (std::string value; input >> value;) model.exchange.push_back(NRG::Tools::parse_parameter_double(value,"exchange"));
      }
    }
    NRG::write_sp2k_kondo_seed(data,*params,config.Nmax,model);
  }

  NRG::Tools::NrgChain::WilsonChannel chain;
  if (config.band == "powerlaw") {
    const auto star = NRG::Tools::powerlaw_star(params->bath_exponent, config.Lambda, config.z, config.mMAX, params->discretization == "Y");
    chain = NRG::Tools::NrgChain::tridiagonalize_star(parameters, directory, star, 1.);
  } else if (config.band == "asymode") {
    if (params->discretization != "Z") throw std::invalid_argument("SP2K asymode requires discretization=Z");
    NRG::Tools::validate_sp2k_asymode(config.dos, parameters.contains("solpath") ? parameters.at("solpath") : "..");
    auto wilson = NRG::Tools::NrgChain::calculate_asymode_from_params(parameters, directory);
    chain = std::move(wilson.channels.at(0));
    SIAM::scale_chain(chain, config.bandrescale, false);
  } else if (params->discretization == "Y") {
    if (config.z != 1.) throw std::invalid_argument("The analytic Yoshida chain requires z=1. Use discretization=Z for other twists.");
    const double inverse = 1. / config.Lambda;
    const double prefactor = config.bandrescale * (1.+inverse)/2.;
    for (const auto n : NRG::range0(config.Nmax+1)) {
      const double f = std::pow(inverse,n);
      chain.xi.push_back(prefactor * std::sqrt(f) * (1.-f*inverse) /
                         std::sqrt((1.-f*f*inverse)*(1.-f*f*inverse*inverse*inverse)));
    }
    chain.zeta.resize(chain.xi.size(),0.);
  } else {
    if (params->discretization != "Z") throw std::invalid_argument("SP2K supports discretization=Y or Z");
    auto wilson = NRG::Tools::NrgChain::calculate_from_params(parameters, NrgChainTableMode::Calculate, directory);
    chain = std::move(wilson.channels.at(0));
  }
  for (const auto n : NRG::range0(chain.zeta.size())) {
    const auto scale = std::max(std::abs(chain.xi.at(n)),std::abs(chain.xi.at(n ? n-1 : n)));
    if (!std::isfinite(chain.zeta[n]) || std::abs(chain.zeta[n]) > 1e-12*scale)
      throw std::invalid_argument("Symplectic Wilson chain has a nonzero onsite energy at index " + std::to_string(n));
    chain.zeta[n] = 0.;
  }
  write_z_coefficients(data,{std::vector(channels,chain)},channels,config.Nmax);
  const auto text = data.str();
  validate_generated_data(options.param_filename,text,directory,complex);
  const auto temporary = directory / "data";
  write_text_file_checked(temporary,text);
  publish_file(temporary,destination);
}

void register_full_legacy_artifacts(ArtifactManifest &artifacts, const std::filesystem::path &staging_dir,
                                    const SeedData<> &seed) {
  const std::vector<std::string> filenames = {
      "xi.dat",     "zeta.dat",  "theta.dat", "de_pos.dat", "de_neg.dat", "du_pos.dat", "du_neg.dat",
      "xi1.dat",    "zeta1.dat", "theta1.dat", "ham",        "val",        "vec",
  };
  for (const auto &filename : filenames) register_existing_artifact(artifacts, staging_dir, filename);
  for (const auto &subspace : seed.subspaces) {
    const auto qn_name = legacy_qn_name(subspace.qn);
    register_existing_artifact(artifacts, staging_dir, "ham." + qn_name);
    register_existing_artifact(artifacts, staging_dir, "vec." + qn_name);
  }
}

// Symmetries that admit pairing (SPSU2, SPU1, NONE, P, SPZ4, ...) with a flat band: the constant gap bcsgap enters
// the bath pairing (zero if omitted in an nrginit++ template). Archived templates: SPSU2 with bcsgap or bcsgap1.
bool is_flat_pairing_template(const NRG::ParameterSection &settings, const bool native) {
  const auto symtype = SIAM::setting(settings, "symtype");
  const auto *traits = NRG::find_symmetry_traits(symtype);
  if (SIAM::setting(settings, "band", "flat") != "flat") return false;
  return native ? traits && traits->pairing : symtype == "SPSU2" && (settings.contains("bcsgap") || settings.contains("bcsgap1"));
}

// The scaled gap of each channel: bcsgap for all channels, or bcsgap1, bcsgap2, ... (one per channel), as in direct
// generation; zero if omitted.
std::vector<double> flat_pairing_gaps(const NRG::ParameterSection &settings, const NRG::Params &params, const size_t channels) {
  SIAM::validate_scope(settings, params);
  SIAM::require_setting(params.Ninit.value() == 0 && !params.substeps, "pairing template", "Ninit=0 and substeps=false");
  SIAM::require_setting(params.tri == "old" || params.tri == "rkpw", "pairing template", "tri=old or tri=rkpw");
  const auto scaled_gap = [&](const std::string &name) {
    const auto gap = NRG::Tools::parse_parameter_double(SIAM::setting(settings, name, "0"), name);
    const auto scaled = gap * params.bandrescale.value();
    if (!std::isfinite(scaled) || (gap != 0.0 && scaled == 0.0)) throw std::invalid_argument("Scaled " + name + " is out of machine range");
    return scaled;
  };
  std::vector<double> gaps(channels, 0.0);
  size_t supplied = 0;
  for (size_t channel = 0; channel < channels; ++channel)
    if (const auto name = "bcsgap" + std::to_string(channel + 1); settings.contains(name)) {
      gaps[channel] = scaled_gap(name);
      ++supplied;
    }
  if (settings.contains("bcsgap")) {
    if (supplied != 0) throw std::invalid_argument("param: specify either bcsgap or bcsgap1, bcsgap2, ..., not both");
    gaps.assign(channels, scaled_gap("bcsgap"));
  }
  if (supplied != 0 && supplied != channels) throw std::invalid_argument("param: specify bcsgap or one bcsgap value per channel");
  if (SIAM::without_mirror(params.symtype.value()) != params.symtype.value() && std::ranges::adjacent_find(gaps, std::not_equal_to{}) != gaps.end())
    throw std::invalid_argument("Mirror symmetry requires equal pairing in both channels");
  return gaps;
}

// The channel count of a template (from its data.in header).
size_t template_channels(const std::filesystem::path &template_file) {
  std::ifstream input(template_file);
  return NRG::read_data_header(input).channels;
}

// A native template of several channels with a flat band: the same Wilson chain in each channel, as in direct generation.
void replicate_flat_channels(NRG::Tools::NrgChain::WilsonData &wilson, const NrgChainInvocation &invocation, const size_t channels) {
  if (channels == wilson.channels.size()) return;
  if (wilson.channels.size() != 1 || !invocation.flat_band_discretization)
    throw std::invalid_argument("A template of several channels requires band=flat.");
  wilson.channels.resize(channels, wilson.channels.front());
}

void run_diag_seed_only(const Options &options) {
  auto sections = parse_param_sections(options.param_filename);
  const auto template_dir = std::filesystem::path(options.template_dir);
  const auto template_file = resolve_template_file(template_dir, "data.in");
  const auto template_kind = native_siam_template(template_file);
  const bool flat_siam = template_kind != NativeSiamTemplate::none;
  const auto &settings = sections.values.at("param");
  SIAM::refuse_misplaced_parameters(settings);
  const bool flat_pairing = is_flat_pairing_template(settings, flat_siam);
  const bool flat_template = flat_siam || flat_pairing;
  auto params = make_instantiate_params(options.param_filename);
  const auto channels = flat_siam ? template_channels(template_file) : 1;
  SIAM::validate_gap_indices(settings, channels);
  std::optional<double> scale_override;
  std::optional<std::vector<double>> pairing_gaps;
  if (flat_siam) {
    SIAM::validate_template_scope(settings, *params);
  }
  if (flat_template) require_hybridization(sections, template_dir);
  SIAM::refuse_unused_bath_settings(settings, *params);
  SIAM::require_gap(settings, params->symtype.value());
  if (flat_pairing) pairing_gaps = flat_pairing_gaps(settings, *params, channels);
  if (!params->substeps) scale_override = SIAM::seed_scale(*params); // nrg multiplies the seed energies by this scale
  auto nrgchain = flat_template ? make_native_siam_invocation(settings, *params, options.param_filename, std::nullopt)
                                : make_nrgchain_invocation(options, NrgChainTableMode::Calculate);
  if (!flat_template) set_archived_hybridization(nrgchain, options, sections, *params);
  report_configuration(options, nrgchain, scale_override);
  write_param_section_files(sections, options.param_filename);

  auto wilson = calculate_template_wilson(nrgchain, ".");
  if (wilson.channels.size() != 1)
    throw std::runtime_error("Only single-channel Wilson generation is supported in this instantiate slice.");
  validate_native_siam_onsite(template_kind, wilson.channels.front());
  write_wilson_channel(wilson.channels.front(), 1);
  replicate_flat_channels(wilson, nrgchain, channels);

  if (NRG::complex_data(template_file.string())) throw std::invalid_argument("--diag-seed-only does not support complex templates.");
  auto evaluator = make_matrix_evaluator(sections, wilson, nullptr, flat_template ? params.get() : nullptr, pairing_gaps);

  if (flat_siam) check_fixed_parameters(template_file, sections);
  DataTemplateReader data_in(template_file, nullptr, scale_override);
  const auto header = read_template_header(data_in);
  if (header.channels != channels) throw std::runtime_error("The data.in channel count does not match the Wilson coefficients.");
  initialize_template_symmetry(*params, header);
  const auto seed = read_seed_data(data_in, header.subspaces, evaluator, template_dir, true);
  std::cout << "E_gs=" << std::setprecision(18) << seed.ground_energy << '\n';
}

// Wilson coefficients from elsewhere, with the z, Lambda and bandrescale they were computed for.
struct SuppliedWilson {
  const NRG::Tools::NrgChain::WilsonData &data;
  double z, Lambda, bandrescale;
  const NRG::Workflow::detail::QSMixing *mixing;
};

// The supplied coefficients must be for this parameter file and cover the sites 0..nmax.
void check_supplied_wilson(const SuppliedWilson &supplied, const ParamSections &sections, const unsigned nmax) {
  const auto it     = sections.values.find("param");
  const auto number = [&](const std::string &key, const double default_value) {
    if (it == sections.values.end()) return default_value;
    const auto value = it->second.find(key);
    return value == it->second.end() ? default_value : NRG::Tools::parse_parameter_double(value->second, key);
  };
  for (const auto &[key, given, default_value] : {std::tuple{"z", supplied.z, 1.0}, std::tuple{"Lambda", supplied.Lambda, 2.0},
                                                  std::tuple{"bandrescale", supplied.bandrescale, 1.0}}) {
    const auto expected = number(key, default_value);
    if (!std::isfinite(given) || std::abs(given - expected) > 1e-12 * std::max(1.0, std::abs(expected)))
      throw std::invalid_argument(fmt::format("The Wilson coefficients were computed for {}={:.17g}, but the parameter file "
                                              "gives {}={:.17g}.", key, given, key, expected));
  }
  if (supplied.data.channels.empty() || supplied.data.channels.size() > 2)
    throw std::invalid_argument("Workflow instantiate requires one or two supplied coefficient channels.");
  const auto finite_prefix = [nmax](const auto &table) {
    return std::all_of(table.begin(), table.begin() + nmax + 1, [](double value) { return std::isfinite(value); });
  };
  for (const auto &channel : supplied.data.channels) {
    if (channel.xi.size() <= nmax || channel.zeta.size() <= nmax)
      throw std::invalid_argument(fmt::format("The Wilson coefficients do not cover the sites 0..{} required.", nmax));
    if (!(channel.theta >= 0.0) || !std::isfinite(channel.theta) || !finite_prefix(channel.xi) || !finite_prefix(channel.zeta))
      throw std::invalid_argument("Invalid supplied Wilson coefficient.");
  }
}

double run_full_instantiation(const Options &options, const std::optional<unsigned> resolved_nmax = std::nullopt,
                              const SuppliedWilson *supplied = nullptr) {
  auto sections = parse_param_sections(options.param_filename);
  const auto template_dir = std::filesystem::path(options.template_dir);
  const auto template_file = resolve_template_file(template_dir, "data.in");
  const auto template_kind = native_siam_template(template_file);
  const bool flat_siam = template_kind != NativeSiamTemplate::none;
  const auto &settings = sections.values.at("param");
  SIAM::refuse_misplaced_parameters(settings);
  const auto coefficient_channels = supplied ? supplied->data.channels.size() : flat_siam ? template_channels(template_file) : 1;
  SIAM::validate_gap_indices(settings, coefficient_channels);
  const bool flat_pairing = is_flat_pairing_template(settings, flat_siam);
  const bool flat_template = flat_siam || flat_pairing;
  std::optional<NrgChainInvocation> nrgchain;
  if (supplied) {
    check_supplied_wilson(*supplied, sections, *resolved_nmax);
    std::cout << fmt::format("# Wilson coefficients supplied: channels={} z={:.17g} sites={}\n", supplied->data.channels.size(),
                             supplied->z, supplied->data.channels.front().xi.size());
  } else if (!flat_template) {
    nrgchain = make_nrgchain_invocation(options, NrgChainTableMode::Calculate, resolved_nmax);
  }
  const auto data_destination = std::filesystem::absolute("data");
  NRG::Workdir staging_workdir(data_destination.parent_path().string(), true);
  const auto staging_dir = std::filesystem::path(staging_workdir.get());
  ArtifactManifest legacy_artifacts;
  if (options.generate_temporaries)
    write_staged_param_section_files(sections, options.param_filename, staging_dir, legacy_artifacts);
  auto params = make_instantiate_params(options.param_filename, staging_dir);
  SIAM::refuse_unused_bath_settings(settings, *params);
  if (!supplied) SIAM::require_gap(settings, params->symtype.value());
  const auto *mixing = supplied ? supplied->mixing : nullptr;
  std::optional<double> scale_override;
  std::optional<std::vector<double>> pairing_gaps;
  if (!params->substeps) scale_override = SIAM::seed_scale(*params); // nrg multiplies the seed energies by this scale
  if (!flat_template && nrgchain) {
    set_archived_hybridization(*nrgchain, options, sections, *params);
    report_configuration(options, *nrgchain, scale_override);
  }
  if (flat_template) {
    if (flat_siam) SIAM::validate_template_scope(settings, *params);
    require_hybridization(sections, template_dir);
    if (flat_pairing) pairing_gaps = flat_pairing_gaps(settings, *params, coefficient_channels);
    if (supplied) {
      if (coefficient_channels != 1 || mixing)
        throw std::invalid_argument("The nrginit++ SIAM template requires a single scalar Wilson chain.");
    } else {
      nrgchain = make_native_siam_invocation(settings, *params, options.param_filename, resolved_nmax);
      report_configuration(options, *nrgchain, scale_override);
    }
  }
  if (params->adaptive_broadening && (supplied || !nrgchain || nrgchain->configuration.tables_load || params->tri == "cpp"))
    throw std::invalid_argument("Adaptive instantiate requires directly generated scalar chains. Use nrginit for tri=cpp or supply dhdz.in.");
  if (resolved_nmax) {
    if (params->polarized || params->pol2x2 ||
        params->substeps || params->floquet)
      throw std::invalid_argument("Workflow instantiate supports only real, unpolarized templates without pol2x2, "
                                  "substeps or Floquet mode.");
    if (params->rungs && !mixing)
      throw std::invalid_argument("QS rungs require a two-channel matrix Wilson chain.");
    if (mixing && !params->rungs) {
      const auto nonzero = [resolved_nmax](const auto &table) {
        return std::any_of(table.begin(), table.begin() + *resolved_nmax + 1, [](double value) { return value != 0.0; });
      };
      if (nonzero(mixing->hopping) || nonzero(mixing->onsite))
        throw std::invalid_argument("A Wilson chain with off-diagonal E or T requires rungs=true.");
    }
    validate_workflow_tri(params->tri.value());
    if (NRG::complex_data(template_file.string()))
      throw std::invalid_argument("Workflow instantiate does not support complex templates.");
    std::ifstream input(template_file);
    const auto header = NRG::read_data_header(input);
    if (header.symtype != params->symtype.value())
      throw std::invalid_argument(fmt::format("data.in has symtype={}, param has symtype={}.", header.symtype, params->symtype.value()));
    if (header.channels != coefficient_channels)
      throw std::invalid_argument("data.in channel count does not match the supplied Wilson coefficients.");
  }

  auto wilson = supplied ? supplied->data : calculate_template_wilson(*nrgchain, staging_dir);
  if (!supplied && flat_siam) replicate_flat_channels(wilson, *nrgchain, coefficient_channels);
  if (wilson.channels.size() != coefficient_channels)
    throw std::runtime_error("The generated Wilson coefficients do not match the requested channels.");
  validate_native_siam_onsite(template_kind, wilson.channels.front());
  if (options.generate_temporaries) write_wilson_channel(wilson.channels.front(), 1, staging_dir);

  const auto nmax = resolved_nmax ? *resolved_nmax
                                 : (flat_template ? nrgchain->configuration.Nmax : parse_size_t_value(param_value(sections, "param", "Nmax"), "Nmax"));
  const auto polarized = params->polarized.value();
  if (polarized) throw std::runtime_error("Spin-polarized coefficient tables are not supported in this instantiate slice.");

  // A complex template (# COMPLEX in data.in) is evaluated, diagonalized and written in complex arithmetic.
  const bool complex = NRG::complex_data(template_file.string());
  if (complex && (params->adaptive_broadening || options.generate_temporaries))
    throw std::invalid_argument("A complex template supports neither --generate-temporaries nor adaptive broadening.");
  NRG::Tools::NrgChain::WilsonData first_chain, second_chain;
  std::optional<SeedDerivativeEvaluators> seed_derivatives;
  if (params->adaptive_broadening) {
    const auto stencil = NRG::ZStencil::choose(params->z, params->adaptive_dz);
    const auto at_twist = [&](double z, const char *subdir) {
      auto invocation = *nrgchain;
      invocation.parameters["z"] = fmt::format("{:.17g}", z);
      invocation.configuration.z = z;
      const auto target = staging_dir / subdir;
      std::filesystem::create_directory(target);
      return calculate_template_wilson(invocation, target);
    };
    first_chain = at_twist(stencil.first, "first_twist");
    second_chain = at_twist(stencil.second, "second_twist");
    seed_derivatives.emplace(SeedDerivativeEvaluators{
        stencil, make_matrix_evaluator(sections, first_chain, mixing, flat_template ? params.get() : nullptr, pairing_gaps),
        make_matrix_evaluator(sections, second_chain, mixing, flat_template ? params.get() : nullptr, pairing_gaps)});
  }

  const auto finish = [&]<typename S>() -> double {
    auto evaluator = make_matrix_evaluator<S>(sections, wilson, mixing, flat_template ? params.get() : nullptr, pairing_gaps);
    std::ostringstream data_buffer;

    if (flat_siam) check_fixed_parameters(template_file, sections);
    DataTemplateReader data_in(template_file, &data_buffer, scale_override);
    const auto header = read_template_header(data_in);
    if (header.channels != coefficient_channels)
      throw std::runtime_error("The data.in channel count does not match the Wilson coefficients.");
    initialize_template_symmetry(*params, header);
    data_buffer << header.channels << ' ' << nmax << ' ' << header.subspaces << '\n';

    const auto seed = read_seed_data(data_in, header.subspaces, evaluator, template_dir, options.generate_temporaries, staging_dir,
                                     seed_derivatives ? &*seed_derivatives : nullptr);
    write_seed_energy_block(data_buffer, seed);
    const auto tail = process_template_tail(data_in, data_buffer, seed, evaluator, template_dir, params->channels * params->perchannel);
    if (tail.ground_energy != seed.ground_energy) throw std::runtime_error("Internal ground-energy mismatch while instantiating data.");
    write_z_coefficients(data_buffer, wilson, params->coefchannels, nmax);
    if (pairing_gaps) {
      data_buffer << "Z\n";
      for (const auto gap : *pairing_gaps) write_coefficient_table(data_buffer, std::vector<double>(nmax + 1, gap), nmax);
      for (size_t channel = 0; channel < pairing_gaps->size(); ++channel)
        write_coefficient_table(data_buffer, std::vector<double>(nmax + 1, 0.0), nmax);
    }
    if (mixing && params->rungs) write_x_coefficients(data_buffer, *mixing, nmax);

    const auto data_text = data_buffer.str();
    validate_generated_data(options.param_filename, data_text, staging_dir, !std::is_same_v<S, double>);

    const auto staged_data = staging_dir / "data";
    write_text_file_checked(staged_data, data_text);
    if constexpr (std::is_same_v<S, double>) {
      if (seed_derivatives) {
        const auto staged_derivative = staging_dir / "dhdz.in";
        write_derivative_input(staged_derivative, staged_data, *params, seed, nmax, seed_derivatives->stencil, wilson, first_chain, second_chain);
        publish_file(staged_derivative, data_destination.parent_path() / "dhdz.in");
      }
      if (options.generate_temporaries) {
        register_full_legacy_artifacts(legacy_artifacts, staging_dir, seed);
        for (const auto &[destination, staged] : legacy_artifacts) publish_file(staged, destination);
      }
    }
    if (options.seed_vectors) {
      const auto staged_vectors = staging_dir / "seed.vec";
      write_seed_vectors(staged_vectors, seed, NRG::checkpoint_file_fingerprint(staged_data.string()));
      publish_file(staged_vectors, data_destination.parent_path() / "seed.vec");
    }
    publish_file(staged_data, data_destination);

    std::cout << "E_gs=" << std::setprecision(18) << seed.ground_energy << '\n';
    return seed.ground_energy;
  };
  return complex ? finish.template operator()<std::complex<double>>() : finish.template operator()<double>();
}

void run_wilson_only(const Options &options) {
  const auto nrgchain = make_nrgchain_invocation(options, NrgChainTableMode::Calculate);
  report_configuration(options, nrgchain);
  const auto wilson = NRG::Tools::NrgChain::calculate_from_params(nrgchain.parameters, nrgchain.configuration.mode);
  if (wilson.channels.size() != 1)
    throw std::runtime_error("Only single-channel Wilson generation is supported in this instantiate slice.");
  write_wilson_channel(wilson.channels.front(), 1);
}

} // namespace

namespace NRG::Workflow::detail {

// Parameter-only entrypoint: reuse the initializer resolver, not Params (which
// reads files and allocates a work directory) or the stateful nrgchain engine.
void validate_initializer_parameters(const std::map<std::string, std::string> &parameters) {
  const auto configuration = resolve_nrgchain_configuration(parameters, NrgChainTableMode::Calculate);
  validate_workflow_nmax(configuration.Nmax);
  validate_instantiation_configuration(configuration, false);
  if (configuration.tables_load)
    throw std::invalid_argument("Workflow preparation does not support nrgchain_tables_load=true.");
  const auto tri = parameters.find("tri");
  validate_workflow_tri(tri == parameters.end() ? "rkpw" : tri->second);
}

} // namespace NRG::Workflow::detail

double NRG::Workflow::detail::instantiate(const std::string &parameter_file, const std::string &template_directory,
                                         const unsigned nmax) {
  validate_workflow_nmax(nmax);
  Options options;
  options.param_filename = parameter_file;
  options.template_dir = template_directory;
  return run_full_instantiation(options, nmax);
}

NRG::Workflow::detail::ComputedWilson NRG::Workflow::detail::nrgchain_coefficients(const std::string &parameter_file,
                                                                                 const std::string &template_directory,
                                                                                 const unsigned nmax) {
  validate_workflow_nmax(nmax);
  Options options;
  options.param_filename = parameter_file;
  options.template_dir = template_directory;
  const bool flat_siam = native_siam_template(resolve_template_file(template_directory, "data.in")) != NativeSiamTemplate::none;
  const auto sections = parse_param_sections(parameter_file);
  NRG::Workdir staging_workdir(std::filesystem::current_path().string(), true);
  const auto directory = std::filesystem::path(staging_workdir.get());
  const auto nrgchain = [&] {
    const auto params = make_instantiate_params(parameter_file, directory);
    if (!flat_siam) {
      auto archived = make_nrgchain_invocation(options, NrgChainTableMode::Calculate, nmax);
      set_archived_hybridization(archived, options, sections, *params);
      return archived;
    }
    const auto &settings = sections.values.at("param");
    SIAM::validate_template_scope(settings, *params);
    return make_native_siam_invocation(settings, *params, parameter_file, nmax);
  }();
  auto wilson = calculate_template_wilson(nrgchain, directory);
  return {std::move(wilson), nrgchain.configuration.z, nrgchain.configuration.Lambda, nrgchain.configuration.bandrescale};
}

double NRG::Workflow::detail::instantiate(const std::string &parameter_file, const std::string &template_directory,
                                         const unsigned nmax, const NRG::Tools::NrgChain::WilsonData &wilson, const double z,
                                         const double Lambda, const double bandrescale, const QSMixing *mixing) {
  validate_workflow_nmax(nmax);
  Options options;
  options.param_filename = parameter_file;
  options.template_dir   = template_directory;
  const SuppliedWilson supplied{wilson, z, Lambda, bandrescale, mixing};
  return run_full_instantiation(options, nmax, &supplied);
}

#ifndef NRG_INSTANTIATE_NO_MAIN
int main(int argc, char *argv[]) {
  if (NRG::Tools::report_version_if_requested(argc, argv, "instantiate")) return EXIT_SUCCESS;
  try {
    const auto options = parse_options(argc, argv);
    if (options.bath_only && !options.sp2k_kondo && !options.sp2k_fundamental_kondo)
      throw std::invalid_argument("--bath-only requires --sp2k-kondo or --sp2k-fundamental-kondo");
    if (options.wilson_only && options.diag_seed_only)
      throw std::runtime_error("Use only one of --wilson-only and --diag-seed-only.");
    const bool sp2k = options.sp2k_kondo || options.sp2k_fundamental_kondo || options.sp2k_impurity || options.sp2k_anderson_hund;
    if (options.seed_vectors && (sp2k || options.wilson_only || options.diag_seed_only))
      throw std::invalid_argument("--seed-vectors requires full template instantiation.");
    if (!options.wilson_only && !options.diag_seed_only && std::filesystem::exists(options.param_filename)) NRG::Tools::remove_previous_seed();
    if (sp2k) {
      run_sp2k(options);
    } else if (options.wilson_only) {
      run_wilson_only(options);
    } else if (options.diag_seed_only) {
      run_diag_seed_only(options);
    } else {
      run_full_instantiation(options);
    }
    return EXIT_SUCCESS;
  } catch (const std::exception &e) {
    std::cerr << "instantiate: error: " << e.what() << '\n';
    return EXIT_FAILURE;
  }
}
#endif
