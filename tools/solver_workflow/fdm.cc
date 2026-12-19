#include <nrgljubljana/solver_fdm.hpp>
#include <nrgljubljana/solver_output.hpp>

#include "../common/parallel.hpp"
#include "parameter_sections.hpp"
#include "parse_bool.hpp"
#include "spectrum_file.hpp"
#include "spectrum_names.hpp"
#include "self_energy_internal.hpp"

#include <Eigen/LU>
#include <gsl/gsl_integration.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <memory>
#include <numbers>
#include <stdexcept>

namespace NRG::Workflow {
namespace {

using Complex = std::complex<double>;
using Matrix = Eigen::Matrix<Complex, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
namespace fs = std::filesystem;

std::size_t square_size(unsigned n) {
  if (n == 0 || n > std::numeric_limits<std::size_t>::max() / n)
    throw std::invalid_argument("Invalid FDM orbital count.");
  return static_cast<std::size_t>(n) * n;
}

std::map<std::string, double> read_expectations(const std::string &directory) {
  const auto path = fs::path(directory) / "customfdm";
  std::ifstream file(path);
  if (!file) throw std::runtime_error("Could not open " + path.string());
  const std::string contents{std::istreambuf_iterator<char>(file), std::istreambuf_iterator<char>()};
  if (file.bad()) throw std::runtime_error("Could not read " + path.string());
  return read_final_values(contents);
}

NRG::Numerics::SpectrumBins real_bins(const std::string &directory, const std::string &name,
                                      std::optional<SpectrumFile::Run> *twist = nullptr) {
  auto path = fs::path(directory) / (name + spectrum_file_extension());
  const auto alternate = fs::path(directory) / (name + (write_ordinary_spectra_as_hdf5 ? ".bin" : ".h5"));
  if (!fs::exists(path)) {
    if (fs::exists(alternate)) path = alternate;
  } else if (twist && fs::exists(alternate))
    throw std::invalid_argument("Ambiguous twist input: both .bin and .h5 exist for " + path.string());
  if (!SpectrumFile::is_hdf5_path(path.string())) return NRG::Numerics::load_spectrum_bins(path.string());
  // The generic broadening reader can select just the real column of a
  // complex HDF5 spectrum. Doing that here would change the correlator.
  const auto spectrum = SpectrumFile::read(path.string());
  if (spectrum.imaginary) throw std::invalid_argument("FDM directory input requires reim=false: " + path.string());
  // A nonlinear per-twist estimate cannot be recovered from binavg output.
  if (twist) {
    if (spectrum.averaged_runs != 1) throw std::invalid_argument("Expected a single twist, found averaged bins: " + path.string());
    if (spectrum.run) {
      const auto &run = *spectrum.run;
      if (*twist && ((*twist)->z != run.z || (*twist)->lambda != run.lambda || (*twist)->temperature != run.temperature ||
                     (*twist)->bandrescale != run.bandrescale))
        throw std::invalid_argument("Inconsistent twist metadata: " + path.string());
      *twist = run;
    }
  }
  NRG::Numerics::SpectrumBins bins;
  bins.reserve(spectrum.bins.size()/2);
  for (std::size_t k = 0; k < spectrum.bins.size(); k += 2) bins.push_back({spectrum.bins[k], spectrum.bins[k+1]});
  return bins;
}

// A native file with an even number of complex records also has the size of
// a valid real-pair file. Use the producing run's layout when it is available.
void check_layout(const fs::path &directory) {
  const auto path = directory / "param";
  if (!fs::exists(path)) return;
  std::ifstream input(path);
  bool param = false;
  for (std::string line; std::getline(input, line);) {
    const auto item = parameter_line(line);
    if (item.kind == ParameterLine::Kind::header) param = item.name == "param";
    if (param && item.kind == ParameterLine::Kind::entry && item.name == "reim" && parse_bool(item.value))
      throw std::invalid_argument("FDM directory input requires reim=false: " + path.string());
  }
  if (!input.eof()) throw std::runtime_error("Could not read " + path.string());
}

} // namespace

CorrelatorSpectrum read_fdm_spectrum(const std::string &directory, const FdmOperators &ops) {
  const auto n = ops.electron.size();
  if (!n || n > std::numeric_limits<unsigned>::max() / 2 || n != ops.interaction.size() || ops.hartree.size() != n * n)
    throw std::invalid_argument("Incompatible FDM operator counts.");
  check_layout(directory);
  CorrelatorSpectrum result{static_cast<unsigned>(n), {}, {}};
  const auto values = read_expectations(directory);
  for (const auto &name : ops.hartree) {
    if (!values.contains(name)) throw std::runtime_error("Missing Hartree operator: " + name);
    result.hartree.emplace_back(values.at(name));
  }
  auto names = ops.electron;
  names.insert(names.end(), ops.interaction.begin(), ops.interaction.end());
  std::map<double, FdmMatrix> weights;
  std::optional<SpectrumFile::Run> twist;
  for (std::size_t i = 0; i < 2*n; ++i)
    for (std::size_t j = 0; j < 2*n; ++j) {
      const auto name = spectrum_file_name("specd", names[i] + "-" + names[j], "FDM");
      for (const auto &[e, w] : real_bins(directory, name, &twist))
        if (w != 0.) weights.try_emplace(e, 4*n*n).first->second[i*2*n+j] += w;
    }
  for (auto &[e, w] : weights) result.poles.push_back({e, std::move(w)});
  return result;
}

// Integrate the piecewise linear spectrum against the thermal kernel. On a
// logarithmic mesh, mass-lumped cells can be much wider than the kernel.
void detail::thermal_convolution(NRG::Numerics::Table &density, double width, std::size_t jobs) {
  if (!(std::isfinite(width) && width > 0.0)) throw std::invalid_argument("Invalid FDM thermal width.");
  const auto &mesh = density.x;
  const auto source = density.y;
  const auto thermal_tail = [](double u) {
    const double exp_negative = std::exp(-std::abs(u));
    return (u < 0.0 ? 1.0 : exp_negative) / (1.0 + exp_negative);
  };
  constexpr double cutoff = 36.0;
  constexpr std::size_t order = 8;
  std::array<double, order> nodes{}, weights{};
  const std::unique_ptr<gsl_integration_glfixed_table, decltype(&gsl_integration_glfixed_table_free)>
      quadrature(gsl_integration_glfixed_table_alloc(order), gsl_integration_glfixed_table_free);
  if (!quadrature) throw std::bad_alloc{};
  for (std::size_t i = 0; i < order; ++i)
    gsl_integration_glfixed_point(0., 1., i, &nodes[i], &weights[i], quadrature.get());
  NRG::Tools::for_each_index(mesh.size(), jobs, [&](const std::size_t i) {
    const double x = mesh[i];
    const auto scaled = [&](double y) { return (y - x) / width; };
    // Continue the endpoint values across the two ends of the sampled window.
    double value = source.front() * thermal_tail(-scaled(mesh.front())) +
                   source.back() * thermal_tail(scaled(mesh.back()));
    const auto first = std::lower_bound(mesh.begin(), mesh.end(), x - cutoff * width) - mesh.begin();
    for (auto j = std::max<decltype(first)>(1, first); j < std::ssize(mesh) && mesh[j - 1] < x + cutoff * width; ++j) {
      const auto a = std::max(-cutoff, scaled(mesh[j - 1])), b = std::min(cutoff, scaled(mesh[j]));
      const auto pieces = std::max(1, static_cast<int>(std::ceil((b - a) / 2.0)));
      const auto step = (b - a) / pieces;
      for (int p = 0; p < pieces; ++p)
        for (std::size_t k = 0; k < order; ++k) {
          const auto u = a + (p + nodes[k]) * step;
          const auto t = std::clamp((x + width * u - mesh[j - 1]) / (mesh[j] - mesh[j - 1]), 0., 1.);
          const auto q = thermal_tail(std::abs(u));
          value += step * weights[k] * q * (1.0 - q) * std::lerp(source[j - 1], source[j], t);
        }
    }
    density.y[i] = value;
  });
}

namespace {

void broaden_pair(FdmMatrix &dst, std::size_t stride, std::size_t offset, const FdmResult &result,
                  const std::vector<std::string> &directories, const NRG::Numerics::BroadeningOptions &options,
                  const std::string &kind, const std::string &first, const std::string &second) {
  const auto name = spectrum_file_name(kind, first + "-" + second, "FDM");
  std::vector<NRG::Numerics::SpectrumBins> spectra;
  for (const auto &directory : directories) spectra.push_back(real_bins(directory, name));
  auto primary = options;
  primary.final_derfd_gamma.reset();
  auto density = NRG::Numerics::broaden(spectra, result.omega, primary);
  if (options.final_derfd_gamma)
    detail::thermal_convolution(density, *options.final_derfd_gamma * options.temperature, options.jobs);
  const auto kk = NRG::Numerics::kramers_kronig(density, options.jobs);
  for (std::size_t k = 0; k < result.omega.size(); ++k)
    dst[k * stride + offset] = -std::numbers::pi * Complex{kk.y[k], density.y[k]};
}

} // namespace

FdmMatrix symmetric_self_energy(unsigned orbitals, std::span<const Complex> hartree,
                               std::span<const Complex> green, std::span<const Complex> left,
                               std::span<const Complex> right, std::span<const Complex> composite) {
  const auto size = square_size(orbitals);
  const auto map = [size, orbitals](auto values) {
    if (values.size() != size || std::any_of(values.begin(), values.end(), [](auto v) {
          return !std::isfinite(v.real()) || !std::isfinite(v.imag());
        }))
      throw std::invalid_argument("Wrong dimensions or nonfinite entries in the FDM estimator.");
    return Eigen::Map<const Matrix>(values.data(), orbitals, orbitals);
  };

  const Eigen::FullPivLU<Matrix> factor(map(green));
  if (!factor.isInvertible()) throw std::runtime_error("Singular impurity Green function in the FDM estimator.");
  const Matrix sigma = map(hartree) + map(composite) - map(left) * factor.solve(map(right));
  if (!sigma.allFinite()) throw std::runtime_error("Nonfinite self-energy in the FDM estimator.");
  return {sigma.data(), sigma.data() + size};
}

FdmResult collect_fdm_correlators(const std::vector<std::string> &directories, const FdmOperators &operators,
                                 const std::vector<double> &omega, const NRG::Numerics::BroadeningOptions &broadening) {
  if (directories.empty() || omega.empty() || operators.electron.size() > std::numeric_limits<unsigned>::max())
    throw std::invalid_argument("FDM collection needs a mesh, orbital operators and twist directories.");
  FdmResult result;
  result.omega = omega;
  result.orbitals = static_cast<unsigned>(operators.electron.size());
  const auto size = square_size(result.orbitals);
  if (operators.interaction.size() != result.orbitals || operators.hartree.size() != size ||
      (!operators.spin.empty() && operators.spin.size() != result.orbitals) ||
      omega.size() > std::numeric_limits<std::size_t>::max() / size)
    throw std::invalid_argument("Incompatible FDM operator or mesh dimensions.");

  for (const auto &directory : directories) check_layout(directory);
  result.expectations = read_expectations(directories.front());
  for (std::size_t twist = 1; twist < directories.size(); ++twist) {
    const auto values = read_expectations(directories[twist]);
    if (values.size() != result.expectations.size()) throw std::runtime_error("Inconsistent FDM expectation columns.");
    for (const auto &[key, value] : values) {
      const auto it = result.expectations.find(key);
      if (it == result.expectations.end()) throw std::runtime_error("Unexpected FDM expectation: " + key);
      it->second += value;
    }
  }
  for (auto &[name, value] : result.expectations) value /= static_cast<double>(directories.size());
  for (const auto &name : operators.hartree) {
    const auto it = result.expectations.find(name);
    if (it == result.expectations.end()) throw std::runtime_error("Missing Hartree operator: " + name);
    result.hartree.emplace_back(it->second);
  }

  for (auto *matrix : {&result.green, &result.left, &result.right, &result.composite})
    matrix->resize(omega.size() * size);
  if (!operators.spin.empty()) result.spin.resize(omega.size() * size);

  for (unsigned i = 0; i < result.orbitals; ++i)
    for (unsigned j = 0; j < result.orbitals; ++j) {
      const auto index = static_cast<std::size_t>(i) * result.orbitals + j;
      const auto store = [&](FdmMatrix &matrix, const std::string &kind, const auto &a, const auto &b) {
        broaden_pair(matrix, size, index, result, directories, broadening, kind, a[i], b[j]);
      };
      store(result.green, "specd", operators.electron, operators.electron);
      store(result.left, "specd", operators.interaction, operators.electron);
      store(result.right, "specd", operators.electron, operators.interaction);
      store(result.composite, "specd", operators.interaction, operators.interaction);
      if (!operators.spin.empty()) store(result.spin, "spect", operators.spin, operators.spin);
    }

  return result;
}

FdmResult collect_fdm(const std::vector<std::string> &directories, const FdmOperators &operators,
                      const std::vector<double> &omega, const NRG::Numerics::BroadeningOptions &broadening) {
  auto result = collect_fdm_correlators(directories, operators, omega, broadening);
  const auto size = result.hartree.size();
  result.self_energy.resize(result.green.size());
  const auto matrix = [size](const FdmMatrix &values, std::size_t k) {
    return std::span(values).subspan(k * size, size);
  };
  for (std::size_t k = 0; k < omega.size(); ++k) {
    try {
      const auto sigma = symmetric_self_energy(result.orbitals, result.hartree, matrix(result.green, k),
                                               matrix(result.left, k), matrix(result.right, k), matrix(result.composite, k));
      std::copy(sigma.begin(), sigma.end(), result.self_energy.begin() + k * size);
    } catch (const std::exception &e) {
      throw std::runtime_error("FDM self-energy at mesh index " + std::to_string(k) + ": " + e.what());
    }
  }
  return result;
}

} // namespace NRG::Workflow
