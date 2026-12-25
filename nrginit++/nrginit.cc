#include "initialize.hpp"

#include "dmft.hpp"
#include "model.hpp"

#include "chain-length.hpp"
#include "common/flat_siam.hpp"
#include "common/previous_seed.hpp"
#include "matrix-chain.hpp"
#include "common/scalar-derivative.hpp"
#include "nrgchain/nrgchain.hpp"
#include "parameter_sections.hpp"
#include "read-input.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
#include <numbers>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

namespace NRG::Initializer {
namespace {

namespace fs = std::filesystem;
namespace Chain = Tools::NrgChain;
namespace SIAM = Tools::FlatSIAM;
namespace WL = Wolfram;

double band_center(const ParameterSection &settings) {
  if (SIAM::setting(settings, "band", "flat") != "flat_with_bulk_field") return 0.0;
  const auto field = Tools::parse_parameter_double(SIAM::setting(settings, "bulkh", "0"), "bulkh");
  if (std::abs(field) >= 2.0) throw std::invalid_argument("param: bulkh must satisfy |bulkh| < 2");
  return field / 2.0;
}

// The fields are in units of the half bandwidth; unit is that energy in the units of onsite.
void apply_onsite_parameters(auto &onsite, const ParameterSection &settings, const Params &params, const double spin_sign, const double unit = 1.0) {
  if (!params.polarized) return;
  const auto &symtype = params.symtype.value();
  if (find_symmetry_traits(symtype)->pairing) {
    const auto field = Tools::parse_parameter_double(SIAM::setting(settings, "globalh", "0"), "globalh");
    for (auto &value : onsite) value += spin_sign * field * unit / 2.0;
  } else {
    const auto field = Tools::parse_parameter_double(SIAM::setting(settings, "globalB", "0"), "globalB");
    // The site-zero term is part of the seed through either chain path.
    onsite.front() += spin_sign * (symtype == "U1" ? -field : field) * unit / 2.0;
  }
}

SeedWilsonChannel seed_channel(const Chain::WilsonChannel &channel) {
  return {channel.theta, {channel.xi.begin(), channel.xi.end()}, {channel.zeta.begin(), channel.zeta.end()}};
}

// Site zero of the chain in chain_file: the coupling V 0 and the onsite energies E 0, diagonal in the physical modes.
// The solver reads the rest of the chain from the same file.
SeedChain supplied_chain(const Params &params, const unsigned nmax, const std::size_t channels, const bool complex_data) {
  const auto &filename = params.chain_file.value();
  const auto &symtype = params.symtype.value();
  const auto spins = find_symmetry_traits(symtype)->spins;
  const auto chain = MatrixChain::read(filename, symtype, channels, spins, params.Ninit.value(), params.substeps);
  const auto &header = chain.header;
  const auto equal = [](const double a, const double b) { return std::abs(a - b) <= 1e-13 * std::max(std::abs(a), std::abs(b)); };
  if (!equal(header.z, params.z) || !equal(header.lambda, params.Lambda) || !equal(header.band, params.bandrescale))
    throw std::invalid_argument(filename + ": z, Lambda and bandrescale must match param");
  if (!chain.coupling.size()) throw std::invalid_argument(filename + ": the seed requires the coupling block V 0");
  if (!chain.onsite.at(0).size()) throw std::invalid_argument(filename + ": the seed requires the onsite block E 0");
  const bool paired = find_symmetry_traits(symtype)->pairing;
  const auto pairing = chain.pairing.at(0).size() ? chain.pairing[0] : MatrixChain::Matrix::Zero(chain.onsite[0].rows(), chain.onsite[0].cols()).eval();
  if (!paired && pairing.cwiseAbs().maxCoeff() != 0.0)
    throw std::invalid_argument(filename + ": the pairing block D 0 requires a symtype with pairing");

  const auto coupling = MatrixChain::check_coupling(chain.coupling, filename, symtype, channels, spins, params.substeps);
  const auto &onsite = chain.onsite[0];
  if (!complex_data)
    for (const auto &[kind, block] : {std::pair{'V', &coupling}, std::pair{'E', &onsite}, std::pair{'D', &pairing}})
      if (block->imag().cwiseAbs().maxCoeff() != 0.0)
        throw std::invalid_argument(fmt::format("{}: a complex {} 0 requires options=COMPLEX", filename, kind));

  // The per-channel symbols describe the chain when V 0 and E 0 are diagonal, D 0 pairs only the two spins of a channel,
  // and, without polarized=true, the spins agree. Small entries count at 1e-12 of the local scale, as in the solver's
  // validation: all of V 0, or E 0 with D 0 and the first bond.
  const auto magnitude = [](const MatrixChain::Matrix &block) { return block.size() ? block.cwiseAbs().maxCoeff() : 0.0; };
  const auto coupling_scale = magnitude(coupling);
  const auto onsite_scale = std::max({magnitude(onsite), magnitude(pairing), magnitude(chain.hopping.at(0))});
  const auto modes = static_cast<::Eigen::Index>(channels * spins);
  bool diagonal = true;
  for (::Eigen::Index i = 0; i < modes; ++i)
    for (::Eigen::Index j = 0; j < modes; ++j) {
      if (i == j) continue;
      diagonal = diagonal && std::abs(coupling(i, j)) <= 1e-12 * coupling_scale && std::abs(onsite(i, j)) <= 1e-12 * onsite_scale;
      if (!(spins == 2 && i / 2 == j / 2)) diagonal = diagonal && std::abs(pairing(i, j)) <= 1e-12 * onsite_scale;
    }
  if (!params.polarized && spins == 2)
    for (::Eigen::Index i = 0; i < modes; i += 2)
      diagonal = diagonal && std::abs(coupling(i, i) - coupling(i + 1, i + 1)) <= 1e-12 * coupling_scale &&
                 std::abs(onsite(i, i) - onsite(i + 1, i + 1)) <= 1e-12 * onsite_scale;

  const auto root_pi = std::sqrt(std::numbers::pi_v<double>);
  SeedMatrices matrices{static_cast<std::size_t>(modes), spins, {}, {}, {}, diagonal};
  for (::Eigen::Index i = 0; i < modes; ++i)
    for (::Eigen::Index j = 0; j < modes; ++j) {
      matrices.coupling.push_back(coupling(i, j) / root_pi);
      matrices.onsite.push_back(onsite(i, j));
      matrices.pairing.push_back(pairing(i, j));
    }

  const std::size_t blocks = params.polarized ? 2 : 1;
  SeedChain result{nmax, {}, {}};
  result.omit_coefficients = true;
  for (const auto index : range0(channels * blocks)) {
    const auto mode = static_cast<::Eigen::Index>((index % channels) * spins + index / channels);
    if (paired) {
      const auto channel = static_cast<::Eigen::Index>(index % channels);
      result.pairing.push_back(pairing(2 * channel, 2 * channel + 1));
    }
    result.coefficients.push_back(SeedWilsonChannel{std::norm(coupling(mode, mode)), {}, std::vector<AbelianShell::cmpl>{onsite(mode, mode)}});
    result.coupling.push_back(coupling(mode, mode) / root_pi);
  }
  result.matrices = std::move(matrices);
  return result;
}

SeedChain prepare_chain(const ParameterSection &settings, const ParameterSection &dmft, ParameterSection chain_parameters,
                        const Params &params, const unsigned nmax, const std::size_t channels, const bool complex_data,
                        const fs::path &staging) {
  if (params.matrix_chain_requested()) return supplied_chain(params, nmax, channels, complex_data);
  const bool deferred = params.tri.value() == "cpp";
  const auto band = SIAM::setting(settings, "band", "flat");
  const bool cosine = band == "cosine";
  SeedChain result{nmax, {}, {}};
  result.omit_coefficients = params.tri.value() == "none";
  if (band == "manual" || params.tri.value() == "manual") {
    SIAM::require_setting(!params.rungs || channels == 2, "rungs=true", "two conduction channels");
    const auto count = channels * (params.polarized ? 2 : 1);
    for (const auto index : range0(count)) {
      const auto suffix = count == 1 ? std::string(".dat") : std::to_string(index + 1) + ".dat";
      double theta = 2.0;
      if (band == "manual") {
        const auto theta_file = "theta" + suffix;
        theta = Chain::load_manual_table(theta_file, 1).front();
        if (theta < 0.0) throw std::invalid_argument(theta_file + " requires a nonnegative hybridization weight");
      }
      // The tables are in the energy units of the calculation, as written by nrgchain: bandrescale is already included.
      const auto load = [&](const std::string &name) {
        if (complex_data) return Chain::load_manual_complex_table(name + suffix, nmax + 1);
        const auto values = Chain::load_manual_table(name + suffix, nmax + 1);
        return std::vector<WL::Complex>(values.begin(), values.end());
      };
      auto xi = load("xi");
      auto zeta = load("zeta");
      if (std::ranges::any_of(zeta, [](const auto value) { return value.imag() != 0.0; }))
        throw std::invalid_argument("Manual Wilson onsite energies must be real");
      apply_onsite_parameters(zeta, settings, params, index < channels ? 1.0 : -1.0, params.bandrescale);
      result.coefficients.push_back({theta, std::move(xi), std::move(zeta)});

      if (params.rungs) result.rungs.push_back({load("xiR"), load("zetaR")});
    }
    return result;
  }
  if (cosine || band == "dmft") {
    const auto gamma = cosine ? "Sqrt[1-eps^2]" : SIAM::setting(dmft, "gamma");
    if (!cosine && (gamma.empty() || dmft.contains("run")))
      throw std::invalid_argument("param: band=dmft requires a [dmft] gamma expression without run");
    const auto expression = WL::parse(cosine ? "band=cosine" : "param [dmft] gamma", gamma);
    const auto checksum_tolerance = cosine ? 1e-10 : Tools::parse_parameter_double(SIAM::setting(dmft, "discchecksum", "1e-10"), "discchecksum");
    if (checksum_tolerance < 0.0) throw std::invalid_argument("param: [dmft] discchecksum must be nonnegative");
    const auto mmax = static_cast<unsigned>(Tools::parse_parameter_int(chain_parameters.at("mMAX"), "mMAX"));
    chain_parameters["band"] = "dmft";
    const auto count = channels * (params.polarized ? 2 : 1);
    for (const auto index : range0(count)) {
      auto [star, theta] = discretize_dmft_star(expression, index + 1, params.Lambda, params.z, mmax, checksum_tolerance,
                                               SIAM::discretization(params));
      if (cosine && params.discretization.value() == "Z") set_cosine_z_poles(star, params.Lambda, params.z, expression.location);
      auto channel = Chain::tridiagonalize_star(chain_parameters, staging, star, theta);
      if (star.ep == star.em && star.u0p == star.u0m) std::ranges::fill(channel.zeta, 0.0);
      apply_onsite_parameters(channel.zeta, settings, params, index < channels ? 1.0 : -1.0);
      SIAM::scale_chain(channel, params.bandrescale, false);
      result.coefficients.push_back(seed_channel(channel));
      if (deferred) result.stars.push_back(std::move(star));
    }
    return result;
  }

  const auto last_coefficient = deferred || result.omit_coefficients ? params.Ninit.value() : result.nmax;
  const auto finalize_channel = [&](Chain::WilsonChannel spin_channel, const double sign) {
    if (spin_channel.xi.size() != last_coefficient + 1 || spin_channel.zeta.size() != last_coefficient + 1)
      throw std::runtime_error("Unexpected Wilson-chain length");
    apply_onsite_parameters(spin_channel.zeta, settings, params, sign);
    SIAM::scale_chain(spin_channel, params.bandrescale, false);
    return seed_channel(spin_channel);
  };
  Chain::StarData star;
  auto *star_out = deferred ? &star : nullptr;

  if (band == "asymode") {
    SIAM::copy_asymode_settings(settings, chain_parameters);
    for (const auto index : range1(channels)) {
      auto wilson = Chain::calculate_asymode_from_params(chain_parameters, staging, star_out, index);
      result.coefficients.push_back(finalize_channel(std::move(wilson.channels.at(0)), 1.0));
      if (deferred) result.stars.push_back(std::move(star));
    }
    return result;
  }
  const auto center = band_center(settings);
  auto wilson = Chain::calculate_from_params(chain_parameters, Chain::TableMode::Calculate, staging, star_out,
                                            SIAM::discretization(params), center);
  auto &channel = wilson.channels.at(0);
  if (center == 0.0) std::ranges::fill(channel.zeta, 0.0);
  result.coefficients.assign(channels, finalize_channel(channel, 1.0));
  if (deferred) result.stars.assign(channels, star);

  if (params.polarized) {
    // The spin-down star is the reflection of the spin-up star in energy.
    // Under reflection the hoppings are preserved and the onsite energies change sign.
    for (auto &value : channel.zeta)
      if (value != 0.0) value = -value;
    result.coefficients.insert(result.coefficients.end(), channels, finalize_channel(std::move(channel), -1.0));
    if (deferred) {
      std::swap(star.ep, star.em);
      std::swap(star.u0p, star.u0m);
      result.stars.insert(result.stars.end(), channels, star);
    }
  }
  return result;
}

void publish_outputs(const fs::path &staged, const std::vector<std::string> &files) {
  const auto backup = staged / "previous";
  fs::create_directory(backup);
  std::vector<bool> previously_present;
  for (const auto &name : files) {
    const auto status = fs::symlink_status(name);
    previously_present.push_back(fs::exists(status));
    if (fs::is_regular_file(status)) {
      std::error_code link_error;
      fs::create_hard_link(name, backup / name, link_error);
      if (link_error) fs::copy_file(name, backup / name);
    } else if (fs::is_symlink(status)) {
      fs::copy_symlink(name, backup / name);
    } else if (fs::exists(status)) {
      throw std::invalid_argument("Expected a file destination: " + name);
    }
  }

  std::size_t published = 0;
  try {
    // The primary file is published after all of its companions.
    for (const auto &name : files) {
      fs::rename(staged / name, name);
      ++published;
    }
  } catch (...) {
    while (published != 0) {
      const auto &name = files[--published];
      std::error_code rollback_error;
      if (previously_present[published]) fs::rename(backup / name, name, rollback_error);
      else fs::remove(name, rollback_error);
      if (rollback_error) std::cerr << "nrginit++: Failed to restore " << name << ": " << rollback_error.message() << '\n';
    }
    throw;
  }
}

std::vector<std::string> option_tokens(const ParameterSection &settings) {
  std::istringstream input(SIAM::setting(settings, "options"));
  return {std::istream_iterator<std::string>{input}, std::istream_iterator<std::string>{}};
}

bool generates_template(const std::vector<std::string> &options) { return std::ranges::find(options, "GENERATE_TEMPLATE") != options.end(); }

} // namespace

void remove_previous_output() {
  const auto text = read_text("param");
  bool template_mode = false;
  try {
    const auto sections = read_parameter_sections(text);
    template_mode = sections.contains("param") && generates_template(option_tokens(sections.at("param")));
  } catch (const std::exception &) {} // initialize() reports the error in param
  if (!template_mode) Tools::remove_previous_seed();
}

ModelDescription describe() {
  const auto sections = read_parameter_sections(read_text("param"));
  if (!sections.contains("param")) throw std::invalid_argument("param: missing [param] section");
  const ParameterSection empty;
  const auto &extra = sections.contains("extra") ? sections.at("extra") : empty;
  const Workdir staging(".", true);
  Params params("param", "param", std::make_unique<Workdir>(staging.get(), true), true, true);
  params.silent = true;
  SIAM::validate_scope(sections.at("param"), params);
  return describe_model(sections.at("param"), extra, params);
}

std::string initialize() {
  const auto sections = read_parameter_sections(read_text("param"));
  if (!sections.contains("param")) throw std::invalid_argument("param: missing [param] section");
  const auto &settings = sections.at("param");
  if (SIAM::setting(settings, "band") == "adapt")
    throw std::invalid_argument("param: initializer band=adapt has been removed. Use band=asymode with fixed-mesh FSOL tables, "
                                "or generate an adaptive chain with adapt and nrgchain and import it with band=manual and tri=manual.");
  const ParameterSection empty;
  const auto &extra = sections.contains("extra") ? sections.at("extra") : empty;
  const auto &dmft = sections.contains("dmft") ? sections.at("dmft") : empty;

  const Workdir staging(".", true);
  Params params("param", "param", std::make_unique<Workdir>(staging.get(), true), true, true);
  params.silent = true;
  const auto tokens = option_tokens(settings);
  for (const auto &token : tokens) {
    const auto name = std::string_view(token).substr(0, token.find('='));
    if (name == "TEMPLATE")
      throw std::invalid_argument("param: options=TEMPLATE has been removed. Use options=GENERATE_TEMPLATE and process data.in with instantiate.");
    if (name == "MPVCSLOW")
      throw std::invalid_argument("param: options=MPVCSLOW has been removed. Omit MPVCSLOW to use the standard matrix construction.");
  }
  const auto report = [](const Model &model) {
    for (const auto &note : model.notes) std::cerr << "nrginit++: " << note << '\n';
  };
  const bool template_mode = generates_template(tokens);
  bool complex_data = false;
  std::optional<int> floquet_cutoff;
  if (template_mode) {
    SIAM::require_setting(!params.impurity_entanglement, "impurity_entanglement", "direct seed generation");
    SIAM::validate_template_scope(settings, params);
    complex_data = std::ranges::find(tokens, "COMPLEX") != tokens.end();
  } else {
    for (const auto &option : tokens) {
      if (option == "COMPLEX") complex_data = true;
      else if (option.starts_with("Ncut=")) {
        SIAM::require_setting(params.floquet, "options=Ncut", "floquet=true");
        if (floquet_cutoff) throw std::invalid_argument("param: specify exactly one Ncut option");
        const auto text = std::string_view(option).substr(5);
        if (text.empty() || !std::ranges::all_of(text, [](const char c) { return c >= '0' && c <= '9'; }))
          throw std::invalid_argument("param: Ncut must be a nonnegative decimal integer");
        const auto cutoff = Tools::parse_parameter_int(text, "Ncut");
        if (cutoff > (std::numeric_limits<int>::max() - 1) / 2)
          throw std::invalid_argument("param: Ncut is too large for the Floquet basis");
        floquet_cutoff = cutoff;
      }
      else if (option.starts_with("Nph=") || option.starts_with("Nph1=") || option.starts_with("Nph2=")) {
        const auto equals = option.find('=');
        if (Tools::parse_parameter_int(option.substr(equals + 1), option.substr(0, equals)) < 0)
          throw std::invalid_argument("param: phonon cutoffs must be nonnegative");
      } else
        SIAM::require_setting(option == "PARAMPRE" || option == "SCHUR", "options",
                              "PARAMPRE, COMPLEX, SCHUR, phonon cutoffs, or GENERATE_TEMPLATE alone");
    }
    if (params.floquet && !floquet_cutoff) throw std::invalid_argument("param: floquet=true requires options=Ncut=value");
    SIAM::validate_scope(settings, params);
  }
  const auto &symtype = params.symtype.value();
  const auto nmax = template_mode ? resolve_wilson_chain_length(settings) : resolve_seed_chain_length(settings);
  const auto chain_parameters = SIAM::chain_parameters(settings, params, nmax);
  const auto directory = fs::path(staging.get());
  if (template_mode) {
    const auto model = evaluate_model(settings, extra, params, {}, complex_data);
    report(model);
    // instantiate generates one flat-band chain and uses it in every channel, as direct generation does.
    SIAM::require_setting(model.layout.channels == 1 || SIAM::setting(settings, "band", "flat") == "flat",
                          "options=GENERATE_TEMPLATE with several channels", "band=flat");
    // Numerical [extra] values (with the defaults of U, delta and Gamma that instantiate uses).
    std::map<std::string, double> parameters;
    for (const auto &[name, value] : extra) {
      char *end = nullptr;
      const auto number = std::strtod(value.c_str(), &end);
      if (end != value.c_str() && *end == '\0') parameters[name] = number;
    }
    // A name left empty in [extra] stays a free template parameter and gets no default.
    const auto defaults = SIAM::model_parameters(settings, extra, [&](const std::string &value, const std::string &name) {
      return extra.contains(name) ? 0.0 : Tools::parse_parameter_double(value, name);
    });
    for (const auto &[name, value] : {std::pair{"U", defaults.U}, std::pair{"delta", defaults.delta}, std::pair{"Gamma", defaults.Gamma}})
      if (!extra.contains(name)) parameters.try_emplace(name, value);
    const auto files = write_template(directory, model.hamiltonian, SIAM::seed_scale(params), nmax, symtype, model.layout,
                                      model.observables, parameters, complex_data);
    publish_outputs(directory, files);
    return files.back();
  }
  if (params.adaptive_broadening) {
    const auto band = SIAM::setting(settings, "band", "flat");
    const auto &tri = params.tri.value();
    SIAM::require_setting((symtype == "QS" || symtype == "QSZ") && (band == "flat" || band == "asymode") &&
                              (tri == "old" || tri == "rkpw" || tri == "cpp") && nmax > 0,
                          "adaptive_broadening=true", "QS or QSZ with a flat or tabulated scalar chain and tri=old, rkpw, or cpp");
  }
  const auto prepare_model = [&](const ParameterSection &values, const ParameterSection &wilson_parameters,
                                 const fs::path &chain_directory) {
    // The Wolfram model declares its channel count before evaluating band terms.
    std::optional<SeedChain> prepared;
    std::size_t prepared_channels = 0;
    const auto chain_for = [&](const std::size_t channels) -> const SeedChain & {
      if (channels != prepared_channels) {
        prepared = prepare_chain(values, dmft, wilson_parameters, params, nmax, channels, complex_data, chain_directory);
        prepared_channels = channels;
      }
      return *prepared;
    };
    auto model = evaluate_model(values, extra, params, chain_for, complex_data, floquet_cutoff);
    chain_for(model.layout.channels);
    return std::pair(std::move(model), std::move(*prepared));
  };
  const auto [model, chain] = prepare_model(settings, chain_parameters, directory);
  report(model);
  if (symtype == "PP") {
    SIAM::require_setting(model.layout.channels == 2, "symtype=PP", "two conduction channels");
    SIAM::require_setting(model.layout.orbital_count() == 2, "symtype=PP", "two Wilson-site orbitals with Ninit=0 and no impurities");
  }
  // The interleaved energy scale uses the channel count before reading data.
  if (params.substeps) params.set_channels_and_combs(static_cast<int>(model.layout.channels));
  const auto scale = SIAM::seed_scale(params);
  const auto staged = directory / "data";
  // Only a two-Hamiltonian quench needs seed eigenvectors for the TDNRG overlaps (docs/docs/tdnrg.md).
  std::optional<SeedVectorsOutput> seed_vectors;
  // The variant is not part of the basis fingerprint: a quench may change it (e.g. switch on a field).
  if (params.tdnrg_initial_run() || params.tdnrg_final_run()) seed_vectors.emplace().model = SIAM::setting(settings, "model", "SIAM");
  const auto write_seed_vectors = [&] {
    if (!seed_vectors) return;
    std::ostringstream out;
    out << "# NRG Ljubljana seed eigenvectors (nrginit++)\n"
        << "# Per subspace: quantum numbers, basis dimension, eigenvalues as in data, then one eigenvector per row.\n"
        << "basis " << seed_vectors->basis << '\n'
        << "data " << checkpoint_file_fingerprint("data") << '\n'
        << "subspaces " << seed_vectors->subspaces << '\n';
    if (seed_vectors->complex) out << "values complex\n";
    out << seed_vectors->body;
    std::ofstream file;
    file.exceptions(std::ios::failbit | std::ios::badbit);
    file.open("seed.vec");
    file << out.str();
  };
  const auto stage_seed = [&, &seed_model = model, &seed_chain = chain](SeedDerivatives *derivatives) {
    auto out = std::ofstream{};
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.open(staged);
    if (seed_model.impurity) out << '#' << ImpuritySubsystem::header << seed_model.impurity->description() << '\n';
    write_seed(out, seed_model.hamiltonian, scale, symtype, seed_model.layout, seed_chain, seed_model.pairing, seed_model.observables, complex_data,
               derivatives, seed_vectors ? &*seed_vectors : nullptr);
    out.close();

    // Solver validation applies when the initializer writes a chain to iterate.
    if (nmax != 0 && !seed_chain.omit_coefficients) {
      std::ifstream input(staged);
      if (!input) throw std::runtime_error("Can't validate " + staged.string());
      if (complex_data) {
        const InputData<WL::Complex> validation(params, input);
      } else {
        const InputData<double> validation(params, input);
      }
    }
  };
  if (!params.adaptive_broadening) {
    stage_seed(nullptr);
    fs::rename(staged, "data");
    write_seed_vectors();
    return "data";
  }

  const auto z = params.z.value();
  const auto stencil = ZStencil::choose(z, params.adaptive_dz);
  const auto prepare_shifted = [&](const double twist, const char *name) {
    auto shifted = settings;
    shifted["z"] = fmt::format("{:.17g}", twist);
    auto shifted_chain = chain_parameters;
    shifted_chain["z"] = shifted.at("z");
    const auto twist_directory = directory / name;
    fs::create_directory(twist_directory);
    params.z = twist;
    return prepare_model(shifted, shifted_chain, twist_directory);
  };
  const auto [first, first_chain] = prepare_shifted(stencil.first, "first_twist");
  const auto [second, second_chain] = prepare_shifted(stencil.second, "second_twist");
  params.z = z;
  if (first.layout != model.layout || second.layout != model.layout)
    throw std::invalid_argument("Neighboring twists changed the seed basis");
  SeedDerivatives derivatives{stencil, first.hamiltonian, second.hamiltonian};
  stage_seed(&derivatives);
  std::ofstream derivative_file;
  derivative_file.exceptions(std::ios::failbit | std::ios::badbit);
  derivative_file.open(directory / "dhdz.in");
  Tools::write_scalar_seed_derivatives(derivative_file, staged, params, model.layout.channels, nmax, derivatives.blocks);
  if (params.tri.value() == "cpp")
    write_derivative_stars(derivative_file, stencil, first_chain.stars, second_chain.stars);
  else
    Tools::write_scalar_chain_derivatives(derivative_file, nmax, stencil, chain.coefficients, first_chain.coefficients, second_chain.coefficients);
  derivative_file.close();
  publish_outputs(directory, {"dhdz.in", "data"});
  write_seed_vectors();
  return "data";
}

} // namespace NRG::Initializer
