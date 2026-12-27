#ifndef NRGLJUBLJANA_TOOLS_FLAT_SIAM_HPP
#define NRGLJUBLJANA_TOOLS_FLAT_SIAM_HPP

#include "bath_settings.hpp"
#include "parser.hpp"
#include "star_length.hpp"
#include "../nrgchain/nrgchain.hpp"

#include "parameter_sections.hpp"
#include "params.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <iterator>
#include <numbers>
#include <optional>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace NRG::Tools::FlatSIAM {

inline constexpr std::string_view template_marker = "# nrginit++ QS SIAM";
inline constexpr std::string_view spin_template_marker = "# nrginit++ QS local spin model";
inline constexpr std::string_view pairing_template_marker = "# nrginit++ SPSU2 phonon model";
// Followed by the model parameters that a template fixes at zero (their terms break the symmetry).
inline constexpr std::string_view template_fixed_marker = "# fixed";
inline constexpr std::string_view template_onsite_marker = "# nrginit++ symbolic bath onsite";
inline constexpr std::string_view hybridization_symbol = "hybridization";
inline constexpr std::string_view bath_onsite_symbol = "zeta0";
inline constexpr std::string_view bath_pairing_symbol = "pairing0";
// Template symbols of several channels: gammaPolch1, gammaPolch2, gammaPolch3 from Gamma1, Gamma2, Gamma3 in [extra], and
// pairing0ch1, pairing0ch2, ... from bcsgap1, bcsgap2, ... in [param] (channel index from 1).
inline constexpr std::string_view channel_hybridization_symbol = "gammaPolch";
inline std::string channel_pairing_symbol(const std::size_t channel) { return std::string(bath_pairing_symbol) + "ch" + std::to_string(channel + 1); }

inline std::string setting(const ParameterSection &values, const std::string &key, std::string fallback = {}) {
  const auto found = values.find(key);
  return found == values.end() ? std::move(fallback) : found->second;
}

inline bool boolean_setting(const ParameterSection &values, const std::string &key, const bool fallback) {
  const auto found = values.find(key);
  return found == values.end() ? fallback : parse_parameter_bool(found->second, key);
}

inline void require_setting(const bool enabled, const std::string_view name, const std::string_view supported) {
  if (!enabled) throw std::invalid_argument("param: " + std::string(name) + " requires " + std::string(supported) + " in nrginit++");
}

inline void validate_gap_indices(const ParameterSection &settings, const std::size_t channels) {
  constexpr std::string_view prefix = "bcsgap";
  const auto physical = range1(channels);
  for (const auto &[key, value] : settings) {
    if (!key.starts_with(prefix)) continue;
    const auto suffix = std::string_view(key).substr(prefix.size());
    if (suffix.empty() || suffix.find_first_not_of("0123456789") != std::string_view::npos) continue;
    if (std::any_of(physical.begin(), physical.end(), [suffix](const auto ch) { return suffix == std::to_string(ch); })) continue;
    // An unused channel may be padded with a literal zero, not an expression or an underflowed nonzero value.
    if (!value.starts_with('!') && parse_parameter_double(value, key) == 0.0) continue;
    throw std::invalid_argument("param: " + key + " is outside the physical channel range 1.." + std::to_string(channels) +
                                "; remove it or set it to zero");
  }
}

inline std::string_view without_mirror(std::string_view symtype) {
  if (symtype.ends_with("LR")) symtype.remove_suffix(2);
  return symtype;
}

// Fields and gaps that the calculation would ignore. A literal zero is harmless, but not an expression or a value that underflows.
inline void refuse_unused_bath_settings(const ParameterSection &settings, const Params &params) {
  const auto *traits = find_symmetry_traits(params.symtype.value());
  if (!traits) return;
  static const std::regex zero(R"([+-]?(0+(\.0*)?|\.0+)([eE][+-]?[0-9]+)?)");
  const auto require = [&](const bool used, const std::string &key, const std::string_view condition) {
    if (const auto found = settings.find(key); !used && found != settings.end() && !std::regex_match(found->second, zero))
      throw std::invalid_argument("param: " + key + " has no effect. It requires " + std::string(condition) + ".");
  };
  for (const auto &[key, value] : settings)
    if (key.starts_with("bcsgap")) require(traits->pairing, key, "a symmetry type with pairing, such as SPSU2 or SPU1");
  const bool polarized = params.polarized && traits->polarized;
  require(polarized && !traits->pairing, "globalB", "polarized=true and symtype=QSZ, QSZ4 or U1");
  require(polarized && traits->pairing, "globalh", "polarized=true and symtype=SPU1, SPZ4, P, PP or NONE");
  require(setting(settings, "band", "flat") == "flat_with_bulk_field", "bulkh", "band=flat_with_bulk_field");
}

// SPSU2 and SPU1 describe superconducting baths. Without the gap the bath would silently be a normal metal.
inline void require_gap(const ParameterSection &settings, const std::string_view symtype) {
  const auto base = without_mirror(symtype);
  if (base != "SPSU2" && base != "SPU1") return;
  if (std::ranges::none_of(settings, [](const auto &entry) { return entry.first.starts_with("bcsgap"); }))
    throw std::invalid_argument("param: symtype=" + std::string(symtype) + " requires bcsgap, or bcsgap1, bcsgap2, ... for each channel. "
                                "Set bcsgap=0 for a bath without pairing.");
}

inline bool has_isospin(const std::string_view symtype) {
  const auto base = without_mirror(symtype);
  return base == "ISO" || base == "ISO2" || base == "ISOSZ" || base == "SU2" || base == "DBLSU2" || base == "DBLISOSZ";
}

inline bool has_channel_symmetries(const std::string_view symtype) {
  return symtype == "DBLQSZ" || symtype == "DBLSU2" || symtype == "DBLISOSZ";
}

inline bool has_spin_modulo_four(const std::string_view symtype) {
  return symtype == "QSZ4" || symtype == "SPZ4";
}

inline bool has_orbital_projection(const std::string_view symtype) {
  return symtype == "QSTZ" || symtype == "QSZTZ";
}

inline bool has_orbital_angular_momentum(const std::string_view symtype) {
  return symtype == "QST" || symtype == "QJ";
}

inline bool is_spinless_symmetry(const std::string_view symtype) {
  return symtype == "SL" || symtype == "SL3";
}

inline void validate_scope(const ParameterSection &settings, const Params &params) {
  if (settings.contains("shift0"))
    throw std::invalid_argument("param: shift0 has been removed. Set the site-zero onsite energy in manual zeta tables or in a local model.");
  if (settings.contains("nrxi"))
    throw std::invalid_argument("param: nrxi has been removed. Set the Wilson-chain length with Nmax or Tmin.");
  const auto &symtype = params.symtype.value();
  const auto base = without_mirror(symtype);
  const auto *traits = find_symmetry_traits(symtype);
  const bool mirror = base != symtype;
  const bool parity = symtype == "P" || symtype == "PP";
  const bool spinless = is_spinless_symmetry(symtype);
  const bool abelian = parity || symtype == "NONE" || symtype == "U1" || has_spin_modulo_four(symtype) || spinless;
  const bool separate_channels = has_channel_symmetries(symtype);
  const bool orbital = has_orbital_projection(symtype) || has_orbital_angular_momentum(symtype);
  const bool full_build = mirror || abelian || separate_channels || orbital || symtype == "SU2";
  const bool isospin = has_isospin(symtype);
  require_setting(traits && (base == "QS" || base == "QSZ" || base == "SPU1" || base == "SPSU2" || isospin || abelian || separate_channels
                             || orbital),
                  "symtype", "QS, QSZ, SPU1, SPSU2, ISO, ISO2, ISOSZ, their LR variants, U1, NONE, P, PP, QSZ4, SPZ4, "
                             "SL, SL3, SU2, DBLQSZ, DBLSU2, DBLISOSZ, QST, QSTZ, QSZTZ, or QJ");
  require_setting(traits->compiled, "symtype=" + symtype, full_build ? "a build with SYM_ALL=ON" : "a build with SYM_MORE=ON");
  require_setting(params.Ninit.value() <= 2, "Ninit", "0, 1, or 2");
  require_setting(!params.substeps || params.Ninit.value() == 0, "substeps=true", "Ninit=0");
  const auto &tri = params.tri.value();
  const auto band = setting(settings, "band", "flat");
  const bool manual = band == "manual";
  const bool manual_nambu = tri == "manual_nambu_new";
  const bool flat_manual = band == "flat" && tri == "manual";
  require_setting(manual ? tri == "manual" || manual_nambu : tri == "old" || tri == "rkpw" || tri == "cpp" || tri == "none" || flat_manual,
                  "tri", manual ? "manual or manual_nambu_new for band=manual" : "old, rkpw, cpp, none, or manual for band=flat");
  const bool density_expression = band == "dmft" || band == "cosine";
  require_setting(band == "flat" || band == "flat_with_bulk_field" || band == "asymode" || density_expression || manual,
                  "band", "flat, flat_with_bulk_field, asymode, dmft, cosine, or manual");
  refuse_dos_with_flat_band(settings);
  if (manual_nambu)
    require_setting(symtype == "SPU1" || symtype == "SPSU2", "tri=manual_nambu_new", "symtype=SPU1 or SPSU2");
  else if (manual || flat_manual)
    require_setting(symtype == "QS" || symtype == "QSZ", "tri=manual", "symtype=QS or QSZ");
  require_setting(!params.polarized || traits->polarized, "polarized=true", "symtype=QSZ, SPU1, U1, NONE, P, PP, QSZ4, or SPZ4");
  if (orbital) require_setting(params.Ninit.value() == 0, "symtype=" + symtype, "Ninit=0");
  if (isospin || mirror || separate_channels || spinless || orbital)
    require_setting(band == "flat", "symtype=" + symtype, "band=flat");
  else if (traits->pairing || full_build)
    require_setting(band == "flat" || density_expression || manual_nambu, "symtype=" + symtype,
                    "band=flat, dmft, cosine, or manual with tri=manual_nambu_new");
  if (!traits->substeps) require_setting(!params.substeps, "symtype=" + symtype, "substeps=false");
  require_setting(band != "flat_with_bulk_field" || (params.polarized && params.discretization.value() == "Z"),
                  "band=flat_with_bulk_field", "polarized=true and discretization=Z");
  if (band == "flat_with_bulk_field" && !settings.contains("bulkh"))
    throw std::invalid_argument("param: band=flat_with_bulk_field requires bulkh, the field in units of the half-bandwidth.");
  require_setting(band != "asymode" || (!params.polarized && params.discretization.value() == "Z"),
                  "band=asymode", "polarized=false and discretization=Z");
  require_setting(band != "dmft" || params.discretization.value() == "Y" || params.discretization.value() == "C",
                  "band=dmft", "discretization=Y or C");
  require_setting(band != "cosine" || params.discretization.value() == "Y" || params.discretization.value() == "Z",
                  "band=cosine", "discretization=Yoshida or Z");
  require_setting(!boolean_setting(settings, "hardgap", false) || band == "asymode", "hardgap=true", "band=asymode");
  require_gap_edge(boolean_setting(settings, "hardgap", false), settings.contains("boundary"));
  refuse_unused_bath_settings(settings, params);
  require_setting(setting(settings, "wilsonchain", "legacy") == "legacy", "wilsonchain", "legacy");
  if (params.matrix_chain_requested()) {
    require_setting(tri == "none", "chain_file", "tri=none");
    require_setting(!settings.contains("band"), "chain_file", "no band setting (the coupling and the bath come from the chain)");
    require_setting(params.Ninit.value() == 0, "chain_file", "Ninit=0");
    require_setting(std::ranges::none_of(settings, [](const auto &entry) { return entry.first.starts_with("bcsgap"); }),
                    "chain_file", "no bcsgap (the pairing comes from the chain)");
    require_setting(!settings.contains("globalB") && !settings.contains("globalh"), "chain_file", "no globalB or globalh");
  }

  require_setting(!boolean_setting(settings, "spinless", false) || spinless || symtype == "QS",
                  "spinless=true", "symtype=QS, SL, or SL3");
  require_setting(!params.rungs || (tri == "manual" && !params.substeps), "rungs=true", "tri=manual and substeps=false");
  require_setting(!params.floquet || symtype == "SPU1", "floquet=true", "symtype=SPU1");
  for (const auto *key : {"pol2x2", "adapt",
                          "rescalexi", "nrgchain_tables_load", "nrgchain_tables_save"})
    require_setting(!boolean_setting(settings, key, false), key, "false");
  for (const auto *key : {"nrgchain_tridiag", "nrgchains_tridiag"})
    require_setting(boolean_setting(settings, key, true), key, "true");
  const auto model = setting(settings, "model"); // empty for a template: instantiate reads the Hamiltonian from data.in
  const auto variant = setting(settings, "variant");
  const bool local_field = traits->field || symtype == "U1" || symtype == "NONE" || symtype == "P" || symtype == "SU2" || symtype == "DBLSU2";
  if (model == "ONE") {
    require_setting(variant == "SIAM" || (variant == "SIAMFIELD" && local_field) || variant == "KONDO" || variant == "JKONDONEW" || variant == "SDS",
                    "model=ONE", "variant=SIAM, KONDO, JKONDONEW, SDS, or SIAMFIELD with a symmetry that accepts the local field");
    if (variant == "SDS")
      require_setting(traits->pairing && band == "flat" && !params.polarized, "model=ONE variant=SDS",
                      "a pairing symmetry with band=flat and polarized=false");
  } else if (model == "SIDE") {
    require_setting(variant.empty() || (variant == "MAGFIELD" && local_field),
                    "model=SIDE", "an omitted variant or variant=MAGFIELD with a symmetry that accepts the local field");
  } else if (model == "SL3") {
    require_setting(symtype == "SL3" && variant.empty(), "model=SL3", "symtype=SL3 and an omitted variant");
  } else if (model == "3CH1") {
    require_setting(variant == "KONDO", "model=3CH1", "variant=KONDO");
  } else if (model == "KONDO") {
    require_setting(variant.empty() || variant == "ANISONEW" || variant == "FIELDXYZ",
                    "model=KONDO", "variant=ANISONEW, FIELDXYZ, or omission");
  } else if (model == "KONDO2CH") {
    require_setting(variant.empty() || variant == "ANISONEW", "model=KONDO2CH", "variant=ANISONEW or omission");
  } else if (model == "ONEKONDO2CH") {
    require_setting(variant == "FULL" || variant == "FULLBY", "model=ONEKONDO2CH", "variant=FULL or FULLBY");
  } else if (model == "TWOKONDO") {
    require_setting(variant.empty(), "model=TWOKONDO", "an omitted variant");
  } else if (model == "TWOKONDO2CH") {
    require_setting(variant == "FULL" && !mirror, "model=TWOKONDO2CH", "variant=FULL and a symmetry without channel reflection");
  } else if (!model.empty() && !model.ends_with(".m")) {
    require_setting(variant.empty() || ((variant == "MAGFIELD" || variant == "MAGFIELDEPS") && model == "SIAM" && symtype != "PP" && !spinless)
                    || (variant == "EPS" && model == "SIAM" && symtype != "PP" && !spinless)
                    || ((variant == "MAGFIELDXYZ" || variant == "MAJORANAUPDO") && model == "SIAM" && !spinless)
                    || (variant == "KONDO" && model == "SIAM")
                    || (variant == "COUPLED" && model == "ZERO"),
                    "variant", "omission, KONDO, EPS, MAGFIELD, MAGFIELDEPS, MAGFIELDXYZ, or MAJORANAUPDO with a compatible SIAM, or COUPLED with ZERO");
  }
  for (const auto *key : {"perturb", "Hcsimpl"})
    require_setting(setting(settings, key).empty(), key, "omission");
  const auto prec = setting(settings, "prec");
  if (!prec.empty())
    require_setting(parse_parameter_int(prec, "prec") > 0, "prec", "omission or a positive legacy precision");
  for (const auto &[key, value] : settings)
    if (key.starts_with("hook_") && key != "hook_basis") require_setting(value.empty(), key, "omission");
  require_setting(parse_parameter_double(setting(settings, "gap", "0"), "gap") == 0.0, "gap", "0");
  if (!std::isfinite(params.bandrescale.value()) || params.bandrescale <= 0.0)
    throw std::invalid_argument("param: bandrescale must be finite and positive");
}

inline void validate_template_scope(const ParameterSection &settings, const Params &params) {
  require_setting(setting(settings, "hook_basis").empty(), "hook_basis", "direct seed generation");
  const auto &symtype = params.symtype.value();
  const auto model = setting(settings, "model");
  std::istringstream input(setting(settings, "options"));
  std::vector<std::string> tokens(std::istream_iterator<std::string>{input}, {});
  require_setting(std::ranges::count(tokens, std::string("GENERATE_TEMPLATE")) <= 1, "options", "GENERATE_TEMPLATE once");
  // The bath template of a local QS model with a localized spin: the local parameters are fixed when the bundle is
  // generated, only the bath coefficients are resolved by instantiate.
  const bool local_qs = std::ranges::count(tokens, std::string("GENERATE_TEMPLATE_ALL")) > 0;
  if (local_qs) {
    std::ranges::sort(tokens);
    require_setting(tokens == std::vector<std::string>{"GENERATE_TEMPLATE", "GENERATE_TEMPLATE_ALL"} && symtype == "QS" && model.ends_with(".m"),
                    "options=GENERATE_TEMPLATE GENERATE_TEMPLATE_ALL", "a local QS model");
  } else {
    // Any model (built-in or local, one or several channels) at Ninit=0: the model parameters stay symbolic and
    // instantiate reads them from [extra]. Other options (e.g. Nph=, read by a local model) pass through to the model.
    for (const auto &token : tokens)
      require_setting(token == "GENERATE_TEMPLATE" || token == "COMPLEX" || token.find('=') != std::string::npos, "options",
                      "GENERATE_TEMPLATE, COMPLEX, and model options of the form name=value");
    // Symmetry types whose templates agree with direct generation (test/templates/check_templates.py). The symplectic
    // types have their own seed (instantiate --sp2k-kondo).
    constexpr std::array<std::string_view, 30> supported{"QS", "QSZ", "U1", "NONE", "P", "QSZ4", "SPZ4", "SPU1", "SPSU2", "SL",
                                                         "ISO", "ISOSZ", "ISO2", "SU2", "SL3", "QSLR", "QSZLR", "ISOLR", "ISO2LR",
                                                         "ISOSZLR", "SPSU2LR", "SPU1LR", "QST", "QSTZ", "QSZTZ", "QJ", "PP",
                                                         "DBLQSZ", "DBLSU2", "DBLISOSZ"};
    if (std::ranges::find(supported, std::string_view(symtype)) == supported.end()) {
      std::string names;
      for (const auto name : supported) names += (names.empty() ? "" : ", ") + std::string(name);
      require_setting(false, "options=GENERATE_TEMPLATE", "symtype=" + names);
    }
  }
  // ONE/SDS requires opposite gaps in its even and odd channels (bcsgap2 = -bcsgap1), which nrginit++ checks when it
  // generates data and instantiate does not.
  require_setting(!(model == "ONE" && setting(settings, "variant") == "SDS"), "options=GENERATE_TEMPLATE",
                  "a model other than model=ONE with variant=SDS (generate its data directly)");
  const auto *traits = find_symmetry_traits(symtype);
  const bool paired = traits && traits->pairing;
  // Symmetries that admit pairing take the constant gap bcsgap (zero if omitted), a template parameter, with a flat band.
  const auto band = setting(settings, "band", "flat");
  require_setting(band == "flat" || (!paired && band == "manual") || (local_qs && band == "asymode"), "options=GENERATE_TEMPLATE",
                  paired ? "band=flat" : "band=flat, band=manual, or band=asymode with a local QS model");
  const auto &tri = params.tri.value();
  require_setting(band == "manual" ? tri == "manual" : tri == "old" || tri == "rkpw",
                  "options=GENERATE_TEMPLATE", "tri=old or tri=rkpw, or band=manual with tri=manual");
  require_setting(params.Ninit.value() == 0, "options=GENERATE_TEMPLATE", "Ninit=0");
  require_setting(!params.substeps && !params.rungs, "options=GENERATE_TEMPLATE", "substeps=false and rungs=false");
  require_setting(!params.adaptive_broadening || (!paired && band == "flat"), "adaptive_broadening=true", "a flat band without pairing");
  require_setting(!boolean_setting(settings, "spinless", false), "options=GENERATE_TEMPLATE", "spinless=false");
  validate_scope(settings, params);
}

// Parameters of the Anderson model in [extra]. They have no default values: one that is missing is an error if the model uses it.
struct ModelParameters {
  std::optional<double> U, delta, Gamma;
};

inline void require_model(const ParameterSection &settings) {
  if (setting(settings, "model").empty())
    throw std::invalid_argument("param: model is not set. Set model in the [param] section, for example model=SIAM. There is no default value.");
}

inline void refuse_misplaced_parameters(const ParameterSection &settings) {
  std::string misplaced;
  for (const std::string name : {"U", "delta", "Gamma", "t"})
    if (settings.contains(name)) misplaced += (misplaced.empty() ? "" : ", ") + name;
  if (!misplaced.empty()) throw std::invalid_argument("param: model parameters must be in [extra], not in [param]: " + misplaced);
}

// All bands except asymode, whose table contains the strength of the hybridization.
inline bool missing_hybridization(const ParameterSection &settings, const ParameterSection &extra) {
  return setting(settings, "band", "flat") != "asymode" && !extra.contains("Gamma");
}

inline std::string missing_hybridization_message(const ParameterSection &settings) {
  const auto band = setting(settings, "band", "flat");
  const auto required = "band=" + band + " requires Gamma in [extra]. It ";
  if (band == "dmft" || band == "manual")
    return required + "multiplies the integrated weight of the band; set Gamma=1 if this is the physical hybridization.";
  return required + "is the strength of the hybridization.";
}

inline ModelParameters model_parameters(const ParameterSection &extra, const auto &parse_number) {
  const auto number = [&](const std::string &key) -> std::optional<double> {
    if (const auto found = extra.find(key); found != extra.end()) return parse_number(found->second, key);
    return std::nullopt;
  };
  return {number("U"), number("delta"), number("Gamma")};
}

inline NrgChain::FlatBandDiscretization discretization(const Params &params) {
  using Scheme = NrgChain::FlatBandDiscretization;
  if (params.discretization.value() == "Y") return Scheme::Y;
  if (params.discretization.value() == "C") return Scheme::C;
  return Scheme::Z;
}

inline double hybridization_correction(const Params &params) { return params.discretization_correction(); }

inline double hybridization(const double gamma, const double bandrescale, const double correction, const double weight = 2.0) {
  // The full flat-band weight is two. Negative Gamma selects the band weight without a multiplier.
  const auto value = std::sqrt(weight / std::numbers::pi_v<double> * correction) * std::sqrt(bandrescale) * std::sqrt(gamma < 0.0 ? 1.0 : gamma);
  if (!std::isfinite(value) || (gamma != 0.0 && weight != 0.0 && value == 0.0))
    throw std::invalid_argument("Hybridization is out of machine range");
  return value;
}

inline double asymode_hybridization(const double weight) {
  return std::sqrt(1.0 / std::numbers::pi_v<double>) * std::sqrt(weight);
}

inline double seed_scale(const Params &params) {
  const auto scale = params.data_has_rescaled_energies ? params.SCALE(static_cast<int>(params.Ninit.value())) : 1.0;
  if (!std::isfinite(scale) || scale <= 0.0) throw std::runtime_error("Invalid seed energy scale");
  return scale;
}

inline ParameterSection chain_parameters(const ParameterSection &settings, const Params &params, const unsigned nmax) {
  if (params.Ninit.value() != 0 && nmax <= params.Ninit.value())
    throw std::invalid_argument("param: resolved Nmax must be greater than Ninit");
  const auto mmax = parse_parameter_int(setting(settings, "mMAX", std::to_string(std::max(80U, 2 * nmax))), "mMAX");
  if (mmax < 1 || mmax > 998) throw std::invalid_argument("param: mMAX must be in [1, 998]");

  const bool prefix = params.tri.value() == "cpp" || params.tri.value() == "none";
  // For tri=cpp the solver tridiagonalizes the star, so that the initializer calculates only the first Ninit coefficients.
  if (params.tri.value() == "cpp" && !boolean_setting(settings, "hardgap", false))
    check_star_length(params.Lambda, nmax, static_cast<unsigned>(mmax));
  const auto method = prefix ? params.tridiag_method.value() : (params.tri.value() == "rkpw" ? "rkpw" : "lanczos");
  ParameterSection result{{"band", "flat"}, {"Nmax", std::to_string(prefix ? params.Ninit.value() : nmax)}, {"mMAX", std::to_string(mmax)},
                          {"Lambda", setting(settings, "Lambda", "2.0")}, {"z", setting(settings, "z", "1.0")}, {"tridiag_method", method}};
  if (settings.contains("preccpp")) result["preccpp"] = settings.at("preccpp");
  return result;
}

inline void copy_asymode_settings(const ParameterSection &settings, ParameterSection &parameters) {
  for (const auto *key : {"dos", "solpath", "xmax", "bandrescale", "density_interpolation", "hardgap", "boundary"})
    if (const auto found = settings.find(key); found != settings.end()) parameters.insert_or_assign(key, found->second);
}

template <typename S>
void scale_wilson_table(std::vector<S> &values, const double bandrescale, const std::string_view name) {
  const auto representable = [](const double original, const double scaled) {
    return std::isfinite(scaled) && (original == 0.0 || scaled != 0.0);
  };
  for (auto &value : values) {
    const auto scaled = value * bandrescale;
    if (!representable(std::real(value), std::real(scaled)) || !representable(std::imag(value), std::imag(scaled)))
      throw std::runtime_error("Scaled Wilson " + std::string(name) + " is out of machine range");
    value = scaled;
  }
}

inline void scale_chain(NrgChain::WilsonChannel &channel, const double bandrescale, const bool particle_hole_symmetric = true) {
  scale_wilson_table(channel.xi, bandrescale, "hopping");
  if (particle_hole_symmetric) std::ranges::fill(channel.zeta, 0.0);
  else scale_wilson_table(channel.zeta, bandrescale, "onsite energy");
}

} // namespace NRG::Tools::FlatSIAM

#endif
