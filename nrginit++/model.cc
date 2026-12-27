#include "model.hpp"

#include <fmt/format.h>
#include "models.hpp"
#include "spin-ket.hpp"

#include "common/flat_siam.hpp"

#include <unsupported/Eigen/MatrixFunctions>

#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <limits>
#include <numbers>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <type_traits>
#include <utility>
#include <variant>

namespace NRG::Initializer {
std::string read_text(const std::filesystem::path &path) {
  if (!std::filesystem::is_regular_file(path)) throw std::invalid_argument("Expected a regular file: " + path.string());
  std::ifstream input(path);
  if (!input) throw std::runtime_error("Can't read " + path.string());
  input.exceptions(std::ios::badbit);
  return {std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>()};
}

namespace {

namespace SIAM = Tools::FlatSIAM;
namespace WL = Wolfram;

std::size_t orbital(const WL::Value &value, const WL::Location &location) {
  if (const auto *site = std::get_if<WL::Orbital>(&value)) return site->index;
  location.fail("Expected an impurity or Wilson orbital");
}

WL::Orbital orbital_reference(const std::size_t site, const std::string_view head, const WL::Arguments labels) {
  WL::Orbital reference{site, std::string(head)};
  for (const auto &label : labels) reference.labels.push_back(std::get<WL::Exact>(label));
  return reference;
}

std::size_t checked_index(const WL::Value &value, const std::size_t first, const std::size_t last,
                          const WL::Location &location, const std::string_view message) {
  const auto *index = std::get_if<WL::Exact>(&value);
  if (!index || denominator(*index) != 1 || *index < first || *index > last) location.fail(std::string(message));
  return index->convert_to<std::size_t>();
}

int checked_integer(const WL::Value &value, const int first, const int last, const WL::Location &location, const std::string_view message) {
  const auto *number = std::get_if<WL::Exact>(&value);
  if (!number || denominator(*number) != 1 || *number < first || *number > last) location.fail(message);
  return number->convert_to<int>();
}

AbelianShell::Spin spin_argument(const WL::Value &value, const WL::Location &location) {
  const auto spin = checked_index(value, 0, 1, location, "Expected spin UP or DO");
  return spin == 1 ? AbelianShell::Spin::up : AbelianShell::Spin::down;
}

AbelianShell::Operator fermion_operator(const std::size_t site, const WL::Value &action, const WL::Value &spin, const WL::Location &location) {
  const auto flag = checked_index(action, 0, 1, location, "Expected CR or AN");
  const auto component = spin_argument(spin, location);
  return flag == 0 ? AbelianShell::cdag(site, component) : AbelianShell::c(site, component);
}

AbelianShell::Operator adjoint(AbelianShell::Operator op) {
  for (auto &term : op) {
    term.coef = std::conj(term.coef);
    std::ranges::reverse(term.ops);
    for (auto &factor : term.ops) factor.dagger = !factor.dagger;
  }
  return op;
}

int qj_twice_rank(const WL::Value &value, const WL::Location &location) {
  const auto *j = std::get_if<WL::Exact>(&value);
  if (!j || (*j != WL::Exact(1) / 2 && *j != WL::Exact(3) / 2))
    location.fail("Expected QJ tensor rank 1/2 or 3/2");
  return *j < 1 ? 1 : 3;
}

std::pair<std::size_t, std::size_t> coefficient_index(const WL::Arguments args, const SeedLayout &layout, const std::size_t spin_blocks,
                                                      const WL::Location &location) {
  if (args.size() != 2) location.fail("Expected Wilson coefficient arguments [ch, i]");
  const auto channel = checked_index(args[0], 1, layout.channels * spin_blocks, location, "Coefficient channel index is out of range");
  const auto site = checked_index(args[1], 0, layout.ninit, location, "Expected a Wilson site index in [0, Ninit]");
  return {channel - 1, site};
}

std::size_t channel_argument(const WL::Arguments args, const std::size_t channels, const WL::Location &location) {
  if (args.size() != 1) location.fail("Expected one channel argument");
  return checked_index(args[0], 1, channels, location, "Coefficient channel index is out of range") - 1;
}

WL::Value evaluate_parameter_expression(const std::string &name, const std::string &value) {
  WL::Evaluator evaluator;
  const auto expression = WL::parse("param " + name, value.substr(1));
  auto number = evaluator.evaluate(expression);
  static_cast<void>(WL::complex(number, expression.location));
  return number;
}

double real_model_parameter(const std::string &value, const std::string &name) {
  if (value.starts_with('!')) return WL::real(evaluate_parameter_expression(name, value), {});
  return Tools::parse_parameter_double(value, name);
}

std::vector<WL::Complex> pairing_coefficients(const ParameterSection &settings, const std::size_t count, const bool complex_data) {
  const auto read_gap = [complex_data](const auto &setting) {
    WL::Complex gap;
    if (setting.second.starts_with('!')) {
      gap = WL::complex(evaluate_parameter_expression(setting.first, setting.second), {});
    } else {
      gap = Tools::parse_parameter_double(setting.second, setting.first);
    }
    if (!complex_data && gap.imag() != 0.0)
      throw std::invalid_argument("param: " + setting.first + " requires options=COMPLEX for a complex gap");
    return gap;
  };
  std::vector<WL::Complex> result(count);
  std::size_t supplied = 0;
  for (const auto channel : range0(count))
    if (const auto gap = settings.find("bcsgap" + std::to_string(channel + 1)); gap != settings.end()) {
      result[channel] = read_gap(*gap);
      ++supplied;
    }
  if (const auto gap = settings.find("bcsgap"); gap != settings.end()) {
    if (supplied != 0) throw std::invalid_argument("param: specify either bcsgap or bcsgap1, bcsgap2, ..., not both");
    return std::vector<WL::Complex>(count, read_gap(*gap));
  }
  if (supplied != 0 && supplied != count)
    throw std::invalid_argument("param: specify bcsgap or one numbered gap for every physical channel (bcsgap1 through bcsgap" +
                                std::to_string(count) + ")");
  return result;
}

struct ModelOrbitals {
  SeedLayout layout;
  bool used = false;
  bool spin_kets_resolved = false;
  std::vector<int> indexed_impurities{};

  std::size_t indexed_impurity(const int label) {
    const auto position = std::ranges::find(indexed_impurities, label);
    if (position != indexed_impurities.end()) return layout.orbital_count() + std::distance(indexed_impurities.begin(), position);
    indexed_impurities.push_back(label);
    return layout.orbital_count() + indexed_impurities.size() - 1;
  }

  std::size_t seed_orbital(const std::size_t site, const WL::Location &location) const {
    const auto wilson_count = layout.wilson_orbital_count();
    if (site < wilson_count || (layout.impurity_basis.empty() && site < layout.orbital_count())) return site;
    if (const auto entry = std::ranges::find(layout.impurity_basis, site); entry != layout.impurity_basis.end())
      return wilson_count + static_cast<std::size_t>(std::distance(layout.impurity_basis.begin(), entry));
    location.fail("The expression uses an orbital outside impuritybasis");
  }

  AbelianShell::Operator to_seed_operator(const WL::Value &value, const WL::Location &location) const {
    auto op = WL::as_operator(value, location);
    if (!layout.impurity_basis.empty() || !indexed_impurities.empty()) {
      std::erase_if(op, [](const auto &term) { return term.coef == WL::Complex{}; });
      for (auto &term : op)
        for (auto &fermion : term.ops) fermion.mode = 2 * seed_orbital(fermion.mode / 2, location) + fermion.mode % 2;
    }
    return op;
  }

  void declare(const WL::Arguments args, const WL::Location &location, const bool spinless) {
    if (args.size() != 2) location.fail("Expected channel and impurity counts");
    const auto channels = checked_index(args[0], 1, 4, location, "Expected one to four channels");
    const auto impurities = checked_index(args[1], 0, 3, location, "Expected zero to three impurity orbitals");
    if (used && (channels != layout.channels || impurities != layout.impurities))
      location.fail("Declare the channel and impurity counts before using orbitals");
    const SeedLayout declared{layout.ninit, channels, impurities};
    if (declared.orbital_count() > (spinless ? 8 : 6))
      location.fail(spinless ? "Spinless seeds support up to eight orbitals including retained Wilson sites"
                             : "Seeds support up to six orbitals including retained Wilson sites");
    layout = declared;
  }
};

WL::Arguments list_arguments(const WL::Value &value, const WL::Location &location) {
  const auto *list = std::get_if<WL::CallPtr>(&value);
  if (!list || (*list)->head != "List") location.fail("Expected a list");
  return (*list)->arguments;
}

int twice_spin(const WL::Value &value, const WL::Location &location) {
  const auto *spin = std::get_if<WL::Exact>(&value);
  constexpr auto range = "Expected an exact integer or half-integer spin in [0, 6]";
  if (!spin) location.fail(range);
  return checked_integer(WL::Exact(2 * *spin), 0, 12, location, range);
}

std::size_t spin_ket_position(const WL::Arguments args, const WL::Location &location) {
  if (args.size() == 1) return 0;
  const auto position = list_arguments(args[1], location);
  if (position.size() == 1) {
    static_cast<void>(checked_index(position[0], 1, 1, location, "Expected position {1}, {1,0} or {0,1}"));
    return 0;
  }
  if (position.size() != 2) location.fail("Expected position {1}, {1,0} or {0,1}");
  const auto spin = checked_index(position[0], 0, 1, location, "Expected a spin position of zero or one");
  const auto orbital = checked_index(position[1], 0, 1, location, "Expected an orbital position of zero or one");
  if (spin + orbital != 1) location.fail("Expected exactly one spin or orbital factor");
  return orbital;
}

void use_spin_ket(ModelOrbitals &orbitals, const std::size_t position, const int two_j, const WL::Location &location) {
  auto &stored = orbitals.layout.local_spin[position];
  if (stored && *stored != two_j) location.fail("Inconsistent spin for the same ket position");
  if (!stored && orbitals.spin_kets_resolved)
    location.fail(position == 0 ? "Declare MAKESPINKET in the model for spin ket operators"
                                : "Declare MAKEORBKET or two spins in MAKESPINKET in the model");
  stored = two_j;
  orbitals.used = true;
}

WL::Value matrix_list(const ::Eigen::MatrixXcd &matrix, const WL::Location &location) {
  std::vector<WL::Value> rows;
  for (const auto i : range0(matrix.rows())) {
    std::vector<WL::Value> entries;
    for (const auto j : range0(matrix.cols())) entries.push_back(WL::machine_number(matrix(i, j), location));
    rows.push_back(WL::make_call("List", location, std::move(entries)));
  }
  return WL::make_call("List", location, std::move(rows));
}

WL::Value matrix_exponential(const WL::Location &location, const WL::Arguments args) {
  if (args.size() != 1) location.fail("MatrixExp expects one square matrix");
  const auto rows = list_arguments(args.front(), location);
  if (rows.empty()) location.fail("MatrixExp expects a nonempty square matrix");
  ::Eigen::MatrixXcd matrix(rows.size(), rows.size());
  for (const auto i : range0(rows.size())) {
    const auto row = list_arguments(rows[i], location);
    if (row.size() != rows.size()) location.fail("MatrixExp expects a square matrix");
    for (const auto j : range0(row.size())) matrix(i, j) = WL::complex(row[j], location);
  }
  return matrix_list(matrix.exp().eval(), location);
}

void add_spin_ket_builtins(WL::Evaluator &evaluator, ModelOrbitals &orbitals) {
  using Kind = WL::SpinState::Kind;
  evaluator.add_builtin("spinprojections", [](const WL::Location &location, const WL::Arguments args) {
    if (args.size() != 1) location.fail("spinprojections expects one spin");
    const auto two_j = twice_spin(args[0], location);
    std::vector<WL::Value> projections;
    for (const auto i : range0(two_j + 1)) projections.emplace_back(WL::Exact(WL::Exact(two_j - 2 * i) / 2));
    return WL::make_call("List", location, std::move(projections));
  });
  for (const auto &[builtin, state_kind] : std::array{std::pair{"spinket", Kind::ket}, std::pair{"spinbra", Kind::bra}}) {
    evaluator.add_builtin(builtin, [name = builtin, kind = state_kind](const WL::Location &location, const WL::Arguments args) {
      if (args.empty() || args.size() > 2) location.fail(std::string(name) + " expects a spin and optional position");
      const auto position = spin_ket_position(args, location);
      const auto two_j = twice_spin(args[0], location);
      std::vector<WL::Value> states;
      for (const auto i : range0(two_j + 1)) states.emplace_back(WL::SpinState{kind, position, two_j, i});
      return WL::make_call("List", location, std::move(states));
    });
  }
  constexpr std::array components{std::pair{"I", SpinComponent::identity}, std::pair{"X", SpinComponent::x}, std::pair{"Y", SpinComponent::y},
                                  std::pair{"Z", SpinComponent::z}, std::pair{"P", SpinComponent::raising}, std::pair{"M", SpinComponent::lowering}};
  for (const auto &[suffix, spin_kind] : components) {
    evaluator.add_builtin(std::string("spinmatrix") + suffix, [component = spin_kind](const WL::Location &location, const WL::Arguments args) {
      if (args.size() != 1) location.fail("spinmatrix expects one spin");
      return matrix_list(spin_matrix(twice_spin(args[0], location), component), location);
    });
    evaluator.add_builtin(std::string("spinketbra") + suffix, [&orbitals, component = spin_kind](const WL::Location &location,
                                                                                                  const WL::Arguments args) -> WL::Value {
      if (args.size() != 1 && args.size() != 2) location.fail("spinketbra expects a spin and optional position");
      const auto position = spin_ket_position(args, location);
      const auto two_j = twice_spin(args[0], location);
      use_spin_ket(orbitals, position, two_j, location);
      WL::TensorTerm term{AbelianShell::unity(), {}};
      term.local[position] = spin_matrix(two_j, component);
      term.spaces[position] = WL::LocalSpace::spin;
      return WL::TensorOperator{std::move(term)};
    });
  }
  evaluator.add_builtin("spinketbraspinspin", [&orbitals](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    if (args.size() != 1) location.fail("spinketbraspinspin expects a list of two spins");
    const auto spins = list_arguments(args[0], location);
    if (spins.size() != 2) location.fail("spinketbraspinspin expects a list of two spins");
    const auto first = twice_spin(spins[0], location);
    const auto second = twice_spin(spins[1], location);
    use_spin_ket(orbitals, 0, first, location);
    use_spin_ket(orbitals, 1, second, location);
    using AbelianShell::operator*;
    const auto identity = AbelianShell::unity();
    constexpr std::array spaces{WL::LocalSpace::spin, WL::LocalSpace::spin};
    return WL::TensorOperator{
        {identity, {spin_matrix(first, SpinComponent::z), spin_matrix(second, SpinComponent::z)}, spaces},
        {0.5 * identity, {spin_matrix(first, SpinComponent::raising), spin_matrix(second, SpinComponent::lowering)}, spaces},
        {0.5 * identity, {spin_matrix(first, SpinComponent::lowering), spin_matrix(second, SpinComponent::raising)}, spaces}};
  });
}

void resolve_spin_kets(WL::Evaluator &evaluator, SeedLayout &layout, const std::string_view symtype, const WL::Location &location) {
  constexpr std::array names{"MAKESPINKET", "MAKEORBKET"};
  std::array declarations{evaluator.lookup(names[0]), evaluator.lookup(names[1])};
  const auto *list = declarations[0] ? std::get_if<WL::CallPtr>(&*declarations[0]) : nullptr;
  if (list && (*list)->head == "List") {
    const auto &spins = (*list)->arguments;
    if (spins.size() != 2 || declarations[1]) location.fail("MAKESPINKET accepts two spins or a single spin with optional MAKEORBKET");
    declarations = {spins[0], spins[1]};
    layout.second_spin_ket = true;
  }
  for (const auto i : range0(names.size())) {
    auto &spin = layout.local_spin[i];
    if (const auto &value = declarations[i]) {
      const auto declared = twice_spin(*value, location);
      if (spin && *spin != declared)
        location.fail(std::string(names[layout.second_spin_ket ? 0 : i]) + " must match the spin ket operators");
      spin = declared;
    } else if (spin) {
      location.fail(std::string("Declare ") + names[i] + " for the corresponding spin ket operators");
    }
  }
  if (!layout.has_spin_kets()) return;
  if (layout.second_spin_ket && spin_ket_total_spin(symtype))
    location.fail("Two spin kets require a spin-projection or spin-independent symmetry");
  const auto base = SIAM::without_mirror(symtype);
  if (!spin_ket_total_spin(symtype) && base != "QSZ" && base != "SPU1" && base != "ISOSZ"
      && !SIAM::has_channel_symmetries(symtype) && symtype != "SU2" && symtype != "U1"
      && !SIAM::has_spin_modulo_four(symtype) && symtype != "P" && symtype != "PP" && symtype != "NONE")
    location.fail("Spin kets are unavailable for symtype=" + std::string(symtype));
  const bool mixed_qs = symtype == "QS" && layout.channels == 1 && layout.impurities == 1 && !layout.local_spin[1];
  if (!layout.spectator_spin && (layout.ninit != 0 || (layout.impurities != 0 && !mixed_qs)))
    location.fail("Spin kets require Ninit=0 and a bath-only model or a single-channel QS model with one fermionic impurity");
  if (symtype == "QST" && layout.local_spin[1].value_or(0) % 2 != 0) location.fail("QST requires integer orbital momentum");
}

void add_phonon_builtins(WL::Evaluator &evaluator, ModelOrbitals &orbitals) {
  enum class Component { identity, number, raising, lowering };
  constexpr std::array functions{std::pair{"phononnumber", Component::number}, std::pair{"phononplus", Component::raising},
                                 std::pair{"phononminus", Component::lowering}, std::pair{"phononid", Component::identity}};
  for (const auto &[name, phonon_op] : functions) {
    evaluator.add_builtin(name, [&orbitals, component = phonon_op](const WL::Location &location, const WL::Arguments args) -> WL::Value {
      if (args.empty() || args.size() > 2) location.fail("Expected a phonon cutoff or a mode index and cutoff list");
      const auto set_cutoff = [&](const std::size_t factor, const WL::Value &value) {
        const auto cutoff = checked_integer(value, 0, std::numeric_limits<int>::max() - 1, location, "Expected a nonnegative phonon cutoff");
        auto &stored = orbitals.layout.phonon_cutoffs[factor];
        if (stored && *stored != cutoff) location.fail("Inconsistent phonon cutoff");
        stored = cutoff;
      };
      std::size_t mode = 0;
      if (args.size() == 1) {
        set_cutoff(0, args[0]);
      } else {
        const auto cutoffs = list_arguments(args[1], location);
        if (cutoffs.empty() || cutoffs.size() > 2) location.fail("Expected cutoffs for one or two phonon modes");
        mode = checked_index(args[0], 1, cutoffs.size(), location, "Phonon mode index is out of range") - 1;
        for (const auto i : range0(cutoffs.size())) set_cutoff(i, cutoffs[i]);
      }
      const auto cutoff = *orbitals.layout.phonon_cutoffs[mode];
      orbitals.used = true;
      WL::TensorTerm term{AbelianShell::unity(), {}};
      auto &matrix = term.local[mode];
      term.spaces[mode] = WL::LocalSpace::oscillator;
      matrix = ::Eigen::MatrixXcd::Zero(cutoff + 1, cutoff + 1);
      if (component == Component::identity) {
        matrix.setIdentity();
      } else if (component == Component::number) {
        for (const auto i : range0(cutoff + 1)) matrix(i, i) = i;
      } else {
        for (const auto i : range0(cutoff)) {
          const auto element = std::sqrt(static_cast<double>(i + 1));
          if (component == Component::raising) matrix(i + 1, i) = element;
          else matrix(i, i + 1) = element;
        }
      }
      return WL::TensorOperator{std::move(term)};
    });
  }
  for (const auto *name : {"ket", "bra"}) {
    const bool ket = std::string_view(name) == "ket";
    evaluator.add_builtin(name, [&orbitals, ket](const WL::Location &location, const WL::Arguments args) -> WL::Value {
      if (args.empty() || args.size() > orbitals.layout.phonon_cutoffs.size()) location.fail("Expected one occupation per phonon coordinate");
      WL::TensorTerm term{AbelianShell::unity(), {}};
      for (const auto i : range0(args.size())) {
        const auto cutoff = orbitals.layout.phonon_cutoffs[i];
        if (!cutoff) location.fail("Expected an occupation in a declared phonon space");
        const auto occupation = checked_integer(args[i], 0, *cutoff, location, "Phonon occupation exceeds the cutoff");
        term.local[i] = ::Eigen::MatrixXcd::Zero(*cutoff + 1, *cutoff + 1);
        term.spaces[i] = WL::LocalSpace::oscillator;
        // nc[ket[i], bra[j]] produces the matrix unit |i><j|.
        term.local[i](ket ? occupation : 0, ket ? 0 : occupation) = 1.0;
      }
      return WL::TensorOperator{std::move(term)};
    });
  }
  evaluator.add_builtin("ketbratensorproduct", [](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    if (args.empty() || args.size() > 2) location.fail("ketbratensorproduct expects one or two local operators");
    const auto factor = [&](const WL::Value &value) {
      auto op = WL::as_tensor_operator(value, location);
      for (const auto &term : op)
        if (term.local[1].size() || std::ranges::any_of(term.fermions, [](const auto &part) { return !part.ops.empty(); }))
          location.fail("ketbratensorproduct expects single-factor local operators");
      return op;
    };
    auto left = factor(args[0]);
    if (args.size() == 1) return left;
    auto right = factor(args[1]);
    for (auto &term : right) {
      term.local[1] = std::move(term.local[0]);
      term.local[0].resize(0, 0);
      std::swap(term.spaces[0], term.spaces[1]);
    }
    return WL::tensor_product(left, right, location);
  });
}

int set_charge_cutoff(SeedLayout &layout, const WL::Location &location, const WL::Arguments args) {
  if (args.size() != 1) location.fail("Expected one nonnegative charge cutoff");
  const auto cutoff = checked_integer(args[0], 0, (std::numeric_limits<int>::max() - 1) / 2, location, "Invalid charge cutoff");
  if (layout.charge_cutoff && *layout.charge_cutoff != cutoff) location.fail("Inconsistent charge cutoff");
  layout.charge_cutoff = cutoff;
  return cutoff;
}

void add_charge_builtins(WL::Evaluator &evaluator, ModelOrbitals &orbitals) {
  for (const auto &[name, shift] : std::array{std::pair{"chargenumber", 0}, std::pair{"chargeplus", 1}, std::pair{"chargeminus", -1}}) {
    evaluator.add_builtin(name, [&orbitals, step = shift](const WL::Location &location, const WL::Arguments args) -> WL::Value {
      const auto cutoff = set_charge_cutoff(orbitals.layout, location, args);
      const auto dimension = 2 * cutoff + 1;
      WL::TensorTerm term{AbelianShell::unity(), {}};
      auto &matrix = term.local[0];
      term.spaces[0] = WL::LocalSpace::oscillator;
      matrix = ::Eigen::MatrixXcd::Zero(dimension, dimension);
      for (const auto col : range0(dimension)) {
        const auto row = col + step;
        if (row >= 0 && row < dimension) matrix(row, col) = step == 0 ? col - cutoff : 1;
      }
      return WL::TensorOperator{std::move(term)};
    });
  }
}

void add_floquet_builtins(WL::Evaluator &evaluator, const int cutoff) {
  evaluator.bind("ncut", WL::Exact(cutoff));
  for (const bool shift : {false, true}) {
    const auto *name = shift ? "floquetshift" : "floquetnumber";
    evaluator.add_builtin(name, [cutoff, shift](const WL::Location &location, const WL::Arguments args) -> WL::Value {
      if (args.size() != (shift ? 2 : 1)) location.fail("Expected a Floquet cutoff and, for a shift, its mode offset");
      static_cast<void>(checked_integer(args.back(), cutoff, cutoff, location, "Floquet operator cutoff must match Ncut"));
      const auto size = 2 * cutoff + 1;
      WL::TensorTerm term{AbelianShell::unity(), {}};
      auto &matrix = term.local[1];
      term.spaces[1] = WL::LocalSpace::oscillator;
      matrix = ::Eigen::MatrixXcd::Zero(size, size);
      if (shift) {
        const auto offset = checked_integer(args.front(), std::numeric_limits<int>::min(), std::numeric_limits<int>::max(),
                                            location, "Floquet shift requires an integer offset");
        for (const auto mode : range0(size)) {
          const auto target = static_cast<::Eigen::Index>(mode) + offset;
          if (target >= 0 && target < size) matrix(target, mode) = 1.0;
        }
      } else {
        for (const auto mode : range0(size)) matrix(mode, mode) = mode - cutoff;
      }
      return WL::TensorOperator{std::move(term)};
    });
  }
}

// Zero-cutoff factors each have one state. Converting the basis or appending
// such a factor preserves the physical basis and its ordering.
void evaluate_unit_basis_hook(const std::filesystem::path &path) {
  WL::Evaluator evaluator;
  const auto occupation_basis = WL::make_call("OccupationBasis", {}, {});
  const auto operator_basis = WL::make_call("OperatorBasis", {}, {});
  const auto vacuum = WL::make_call("Vacuum", {}, {});
  const auto matches = [](const WL::Value &value, const WL::Value &basis) {
    const auto *reference = std::get_if<WL::CallPtr>(&value);
    return reference && *reference == std::get<WL::CallPtr>(basis);
  };
  evaluator.bind("bvc", occupation_basis);
  evaluator.bind("vak", vacuum);
  evaluator.add_builtin("bzvc2bzop", [&](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    if (args.size() != 1 || !matches(args[0], occupation_basis)) location.fail("Expected the occupation-vector basis");
    return operator_basis;
  });
  evaluator.add_builtin("transformtoPHtensor", [&](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    if (args.size() != 2 || !matches(args[0], operator_basis)) location.fail("Expected the operator basis and phonon cutoffs");
    const auto cutoffs = list_arguments(args[1], location);
    if (cutoffs.empty()) location.fail("Expected at least one phonon cutoff");
    for (const auto &cutoff : cutoffs)
      static_cast<void>(checked_integer(cutoff, 0, 0, location, "The native basis hook supports zero-cutoff phonon factors"));
    return operator_basis;
  });
  evaluator.add_builtin("bzop2bzvc", [&](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    if (args.size() != 2 || !matches(args[0], operator_basis) || !matches(args[1], vacuum))
      location.fail("Expected the operator basis and vacuum");
    return occupation_basis;
  });
  const auto script = WL::parse(path.string(), read_text(path));
  evaluator.evaluate(script);
  if (!matches(*evaluator.lookup("bvc"), occupation_basis)) script.location.fail("The hook must return bvc in the occupation-vector representation");
}

void evaluate_basis_hook(WL::Evaluator &evaluator, ModelOrbitals &orbitals, const std::filesystem::path &path) {
  bool declared = false;
  evaluator.add_builtin("basisChargeLadder", [&](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    static_cast<void>(set_charge_cutoff(orbitals.layout, location, args));
    declared = true;
    return {};
  });
  evaluator.add_builtin("basisSpectatorSpin", [&](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    if (args.size() != 1) location.fail("basisSpectatorSpin expects one spin");
    if (evaluator.has_value("MAKESPINKET") || evaluator.has_value("MAKEORBKET"))
      location.fail("Declare a spectator spin directly in hook_basis");
    evaluator.bind("MAKESPINKET", args[0]);
    orbitals.layout.spectator_spin = true;
    declared = true;
    return {};
  });
  evaluator.add_builtin("basisParityMatch", [&](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    if (args.size() != 1) location.fail("basisParityMatch expects one spinful orbital");
    if (orbitals.layout.parity_matched_orbital) location.fail("Declare one parity-matched orbital");
    orbitals.layout.parity_matched_orbital = orbital(args[0], location);
    declared = true;
    return {};
  });
  const auto script = WL::parse(path.string(), read_text(path));
  evaluator.evaluate(script);
  for (const auto *name : {"basisChargeLadder", "basisSpectatorSpin", "basisParityMatch"}) evaluator.remove_builtin(name);
  if (!declared) script.location.fail("Native basis hooks require basisChargeLadder, basisSpectatorSpin or basisParityMatch");
}

WL::Value spin_vector_matrix_vector(ModelOrbitals &orbitals, const WL::Location &location, const WL::Arguments left,
                                   const WL::Arguments matrix, const WL::Arguments right) {
  using Kind = WL::SpinState::Kind;
  if (left.empty() || right.empty()) location.fail("Spin VMV expects a vector of spin kets and a vector of spin bras");
  const auto *first = std::get_if<WL::SpinState>(&left.front());
  if (!first || first->kind != Kind::ket) location.fail("Spin VMV expects spin kets on the left");
  const auto indices = [&](const WL::Arguments states, const Kind kind) {
    std::vector<int> result;
    for (const auto &state : states) {
      const auto *entry = std::get_if<WL::SpinState>(&state);
      if (!entry || entry->kind != kind) location.fail("Spin VMV expects spin kets on the left and spin bras on the right");
      if (entry->position != first->position || entry->two_j != first->two_j)
        location.fail("Spin VMV requires the same spin and position for its kets and bras");
      result.push_back(entry->index);
    }
    return result;
  };
  const auto rows = indices(left, Kind::ket);
  const auto columns = indices(right, Kind::bra);
  const auto size = first->two_j + 1;
  WL::TensorTerm term{AbelianShell::unity(), {}};
  auto &local = term.local[first->position];
  term.spaces[first->position] = WL::LocalSpace::spin;
  local = ::Eigen::MatrixXcd::Zero(size, size);
  for (const auto i : range0(rows.size())) {
    const auto row = list_arguments(matrix[i], location);
    for (const auto j : range0(columns.size())) local(rows[i], columns[j]) += WL::complex(row[j], location);
  }
  use_spin_ket(orbitals, first->position, first->two_j, location);
  return WL::TensorOperator{std::move(term)};
}

WL::Value vector_matrix_vector(ModelOrbitals &orbitals, const WL::Location &location, const WL::Arguments args) {
  using namespace AbelianShell;
  if (args.size() != 3) location.fail("VMV expects a vector, matrix and vector");
  const auto left = list_arguments(args[0], location);
  const auto matrix = list_arguments(args[1], location);
  const auto right = list_arguments(args[2], location);
  if (matrix.size() != left.size()) location.fail("VMV matrix row count must match the left vector");
  for (const auto &row : matrix)
    if (list_arguments(row, location).size() != right.size()) location.fail("VMV matrix column count must match the right vector");
  const auto is_spin_state = [](const auto &entry) { return std::holds_alternative<WL::SpinState>(entry); };
  if (std::ranges::any_of(left, is_spin_state) || std::ranges::any_of(right, is_spin_state))
    return spin_vector_matrix_vector(orbitals, location, left, matrix, right);
  const auto is_tensor = [](const auto &entry) { return std::holds_alternative<WL::TensorOperator>(entry); };
  const bool tensor = std::ranges::any_of(left, is_tensor) || std::ranges::any_of(right, is_tensor);
  WL::TensorOperator tensor_result;
  Operator result;
  for (const auto i : range0(left.size())) {
    const auto row = list_arguments(matrix[i], location);
    for (const auto j : range0(right.size())) {
      const auto coefficient = WL::complex(row[j], location);
      if (coefficient == cmpl{}) continue;
      if (tensor) {
        auto terms = WL::tensor_product(WL::as_tensor_operator(left[i], location), WL::as_tensor_operator(right[j], location), location);
        for (auto &term : terms) term.fermions = coefficient * std::move(term.fermions);
        std::ranges::move(terms, std::back_inserter(tensor_result));
      } else {
        result = std::move(result) + coefficient * product(WL::as_operator(left[i], location), WL::as_operator(right[j], location));
      }
    }
  }
  if (tensor) return tensor_result;
  return result;
}

WL::Value sparse_spin_matrix(const WL::Location &location, const WL::Arguments args) {
  if (args.size() < 2 || args.size() > 3) location.fail("SparseArray expects rules, dimensions {2,2} and an optional default value");
  const auto dimensions = list_arguments(args[1], location);
  if (dimensions.size() != 2) location.fail("Expected SparseArray dimensions {2,2}");
  for (const auto &dimension : dimensions)
    static_cast<void>(checked_index(dimension, 2, 2, location, "Expected SparseArray dimensions {2,2}"));
  const auto background = args.size() == 3 ? args[2] : WL::Value(WL::Exact(0));
  static_cast<void>(WL::complex(background, location));
  std::array<std::vector<WL::Value>, 2> rows{std::vector<WL::Value>(2, background), std::vector<WL::Value>(2, background)};
  std::array<std::array<bool, 2>, 2> assigned{};
  const auto *list = std::get_if<WL::CallPtr>(&args[0]);
  const auto rules = list && (*list)->head == "List" ? WL::Arguments((*list)->arguments) : args.first(1);
  for (const auto &value : rules) {
    const auto *rule = std::get_if<WL::CallPtr>(&value);
    if (!rule || (*rule)->head != "Rule" || (*rule)->arguments.size() != 2) location.fail("Expected a SparseArray entry {row, column} -> value");
    const auto indices = list_arguments((*rule)->arguments[0], location);
    if (indices.size() != 2) location.fail("Expected a SparseArray entry {row, column} -> value");
    const auto row = checked_index(indices[0], 1, 2, location, "SparseArray row must be 1 or 2") - 1;
    const auto col = checked_index(indices[1], 1, 2, location, "SparseArray column must be 1 or 2") - 1;
    const auto &entry = (*rule)->arguments[1];
    static_cast<void>(WL::complex(entry, location));
    if (!assigned[row][col]) rows[row][col] = entry;
    assigned[row][col] = true;
  }
  return WL::make_call("List", location, {WL::make_call("List", location, std::move(rows[0])),
                                          WL::make_call("List", location, std::move(rows[1]))});
}

WL::Value cluster_twist(const WL::Location &location, const WL::Arguments args) {
  const auto *value = args.size() == 1 ? std::get_if<WL::CallPtr>(&args[0]) : nullptr;
  if (!value || (*value)->head != "Rule" || (*value)->arguments.size() != 2) location.fail("Expected the clusterhop option \"Twist\" -> angles");
  const auto &entries = (*value)->arguments;
  const auto *name = std::get_if<std::string>(&entries[0]);
  if (!name || *name != "Twist") location.fail("Expected the clusterhop option \"Twist\" -> angles");
  if (const auto *symbol = std::get_if<WL::Symbol>(&entries[1]); symbol && symbol->name == "Automatic") return WL::Exact(0);
  return entries[1];
}

WL::Value cluster_hopping(WL::Evaluator &evaluator, const WL::Location &location, const WL::Arguments args) {
  if (args.size() != 6) location.fail("Expected a hopping amplitude, two site functions, a displacement, dimensions and a twist");
  const auto dims = list_arguments(args[4], location);
  if (dims.empty()) location.fail("clusterhop requires positive cluster dimensions");
  const auto coordinates = [&](const WL::Value &value) {
    const auto *list = std::get_if<WL::CallPtr>(&value);
    return list && (*list)->head == "List" ? WL::Arguments((*list)->arguments) : WL::Arguments(&value, 1);
  };
  const auto displacement = coordinates(args[3]);
  if (displacement.size() != dims.size()) location.fail("clusterhop displacement must match the dimensions");
  const auto angles = coordinates(args[5]);
  if (angles.size() != 1 && angles.size() != dims.size()) location.fail("clusterhop twist must be scalar or match the dimensions");
  const auto *left = std::get_if<WL::PureFunctionPtr>(&args[1]);
  const auto *right = std::get_if<WL::PureFunctionPtr>(&args[2]);
  if (!left || !right) location.fail("clusterhop expects functions mapping sites to orbitals");
  const auto *amplitude = std::get_if<WL::CallPtr>(&args[0]);
  const bool matrix = amplitude && (*amplitude)->head == "List";
  std::vector<std::int64_t> extents, shifts;
  std::vector<double> twist;
  for (const auto i : range0(dims.size())) {
    extents.push_back(checked_integer(dims[i], 1, std::numeric_limits<int>::max(), location, "Expected a positive cluster dimension"));
    shifts.push_back(checked_integer(displacement[i], std::numeric_limits<int>::min(), std::numeric_limits<int>::max(), location,
                                     "Expected an integer cluster displacement"));
    twist.push_back(WL::real(angles[angles.size() == 1 ? 0 : i], location));
  }
  const auto site_label = [&](const std::vector<std::int64_t> &site) -> WL::Value {
    if (site.size() == 1) return WL::Exact(site.front());
    std::vector<WL::Value> components;
    for (const auto coordinate : site) components.emplace_back(WL::Exact(coordinate));
    return WL::make_call("List", location, std::move(components));
  };
  std::vector<WL::Value> terms;
  std::vector<std::int64_t> source(dims.size(), 0), target(dims.size());
  while (true) {
    double phase = 0.0;
    for (const auto i : range0(dims.size())) {
      const auto translated = source[i] + shifts[i];
      target[i] = (translated % extents[i] + extents[i]) % extents[i];
      phase += twist[i] * static_cast<double>((translated - target[i]) / extents[i]);
    }
    const auto scaled = evaluator.evaluate_call("Times", location, {WL::machine_number(std::polar(1.0, phase), location), args[0]});
    const std::array from{site_label(source)}, to{site_label(target)};
    terms.push_back(evaluator.evaluate_call(matrix ? "matrixhop" : "genhop", location,
        {scaled, evaluator.evaluate_function(**left, from), evaluator.evaluate_function(**right, to)}));
    auto axis = source.size();
    while (axis > 0) {
      --axis;
      if (++source[axis] < extents[axis]) break;
      source[axis] = 0;
    }
    if (axis == 0 && source[0] == 0) break;
  }
  return evaluator.evaluate_call("Plus", location, std::move(terms));
}

int default_isospin_index(const SeedLayout &layout, const std::size_t site, const std::string_view symtype) {
  const auto wilson_count = layout.wilson_orbital_count();
  if (site < wilson_count)
    return static_cast<int>(site / layout.channels + (SIAM::without_mirror(symtype) == "ISO2" ? site % layout.channels : 0));
  if (SIAM::has_channel_symmetries(symtype)) return -1;
  // def2ch numbers d[] as -2. The built-in ONE model changes it to -1.
  return site == wilson_count && layout.channels == 2 ? -2 : -1;
}

std::vector<std::size_t> lrchain_order(const WL::Value &value, const SeedLayout &layout, const WL::Location &location) {
  const auto count = layout.orbital_count();
  const auto *list = std::get_if<WL::CallPtr>(&value);
  if (!list || (*list)->head != "List" || (*list)->arguments.size() != count)
    location.fail("lrchain must list all retained Wilson and impurity orbitals");
  std::vector<std::size_t> order;
  std::vector<bool> seen(count, false);
  for (const auto &entry : (*list)->arguments) {
    const auto index = orbital(entry, location);
    if (index >= count || seen[index]) location.fail("lrchain must contain each orbital once");
    seen[index] = true;
    order.push_back(index);
  }
  return order;
}

void resolve_mirror_positions(WL::Evaluator &evaluator, SeedLayout &layout, const WL::Location &location) {
  if (const auto rules = evaluator.lookup("lrextrarule")) {
    const auto *list = std::get_if<WL::CallPtr>(&*rules);
    if (!list || (*list)->head != "List" || !(*list)->arguments.empty()) location.fail("lrextrarule must be empty for orbital reflection");
  }
  if (layout.channels == 1) return; // The one-channel SPU1LR convention assigns parity +1 to every state.

  const auto count = layout.orbital_count();
  std::vector<std::size_t> order;
  if (const auto chain = evaluator.lookup("lrchain")) {
    order = lrchain_order(*chain, layout, location);
  } else {
    for (const auto site : range0(layout.ninit + 1)) order.push_back(layout.wilson_orbital(0, layout.ninit - site));
    for (const auto i : range0(layout.impurities)) order.push_back(layout.wilson_orbital_count() + i);
    for (const auto site : range0(layout.ninit + 1)) order.push_back(layout.wilson_orbital(1, site));
  }

  auto &positions = layout.mirror_positions;
  positions.resize(count);
  for (const auto i : range0(count)) positions[order[i]] = i;
  for (const auto site : range0(layout.ninit + 1)) {
    const auto left = positions[layout.wilson_orbital(0, site)];
    const auto right = positions[layout.wilson_orbital(1, site)];
    if (left + right != count - 1) location.fail("lrchain must reflect each Wilson site to the same site of the opposite channel");
  }
}

void resolve_orbital_channels(WL::Evaluator &evaluator, SeedLayout &layout, const WL::Location &location) {
  auto &channels = layout.orbital_channels;
  const auto count = layout.orbital_count();
  channels.resize(count);
  if (const auto chain = evaluator.lookup("lrchain")) {
    const auto order = lrchain_order(*chain, layout, location);
    if (count % layout.channels != 0) location.fail("lrchain must have one equal-sized group per channel");
    for (const auto i : range0(count)) channels[order[i]] = i / (count / layout.channels);
  } else {
    for (const auto i : range0(layout.wilson_orbital_count())) channels[i] = i % layout.channels;
    for (const auto i : range0(layout.impurities)) channels[layout.wilson_orbital_count() + i] = i;
  }
  for (const auto channel : range0(layout.channels))
    for (const auto site : range0(layout.ninit + 1))
      if (channels[layout.wilson_orbital(channel, site)] != channel) location.fail("lrchain must keep each Wilson site in its channel");
}

// impuritybasis lists one orbital per declared impurity orbital, declared (d[], a[]) or indexed (d[i]); entry k
// becomes impurity orbital k of the seed.
void resolve_impurity_basis(WL::Evaluator &evaluator, ModelOrbitals &orbitals, const WL::Location &location) {
  auto &layout = orbitals.layout;
  const auto basis = evaluator.lookup("impuritybasis");
  if (!basis) return;
  const auto *list = std::get_if<WL::CallPtr>(&*basis);
  if (!list || (*list)->head != "List" || (*list)->arguments.size() != layout.impurities)
    location.fail("impuritybasis must contain the declared impurity orbitals");
  std::vector<std::size_t> sites;
  for (const auto &entry : (*list)->arguments) {
    const auto site = orbital(entry, location);
    if (site < layout.wilson_orbital_count()) location.fail("impuritybasis must contain only impurity orbitals");
    if (std::ranges::find(sites, site) != sites.end()) location.fail("impuritybasis must not repeat an orbital");
    sites.push_back(site);
  }
  layout.impurity_basis = std::move(sites);
}

void resolve_orbital_charges(WL::Evaluator &evaluator, ModelOrbitals &orbitals, const std::string_view symtype, const WL::Location &location) {
  auto &layout = orbitals.layout;
  const auto name = symtype == "QSTZ" ? "qstzImpurityCharges" : "qsztzImpurityCharges";
  const auto count = layout.orbital_count();
  const auto wilson_count = layout.wilson_orbital_count();
  const auto value = evaluator.lookup(name);
  const auto *rules = value ? std::get_if<WL::CallPtr>(&*value) : nullptr;
  const auto error = std::string(name) + " must give one integer charge per impurity orbital";
  if (!rules || (*rules)->head != "List" || (*rules)->arguments.size() != layout.impurities) location.fail(error);
  auto &charges = layout.orbital_charges;
  charges = {1, 0, -1};
  charges.resize(count);
  std::vector<bool> assigned(count, false);
  // Keep the sum of occupied charges and differences between sectors in the range of int.
  const auto bound = std::numeric_limits<int>::max() / static_cast<int>(2 * count);
  for (const auto &entry : (*rules)->arguments) {
    const auto *rule = std::get_if<WL::CallPtr>(&entry);
    if (!rule || (*rule)->head != "Rule" || (*rule)->arguments.size() != 2) location.fail(error);
    const auto *site = std::get_if<WL::Orbital>(&(*rule)->arguments[0]);
    if (!site || site->index < wilson_count) location.fail(error);
    const auto index = orbitals.seed_orbital(site->index, location);
    if (assigned[index]) location.fail(error);
    charges[index] = checked_integer((*rule)->arguments[1], -bound, bound, location, error);
    assigned[index] = true;
  }
}

void resolve_isospin_signs(WL::Evaluator &evaluator, SeedLayout &layout, const std::string_view symtype, const WL::Location &location) {
  for (const auto i : range0(layout.orbital_count())) {
    const auto value = evaluator.evaluate_call("nnop", location, {WL::Orbital{i}});
    const auto *index = std::get_if<WL::Exact>(&value);
    if (!index || denominator(*index) != 1) location.fail("nnop must give an integer site index");
    const auto sign = numerator(*index) % 2 == 0 ? 1.0 : -1.0;
    if (i < layout.wilson_orbital_count()) {
      const auto default_sign = default_isospin_index(layout, i, symtype) % 2 == 0 ? 1.0 : -1.0;
      if (sign != default_sign) location.fail("nnop must keep the Wilson-site staggering fixed by the symmetry");
    }
    layout.isospin_signs.push_back(sign);
  }
}

void resolve_basis_rule(WL::Evaluator &evaluator, ModelOrbitals &orbitals, const std::string_view symtype, const WL::Location &location) {
  const auto value = evaluator.lookup("BASISRULE");
  if (!value) return;
  const auto *source = std::get_if<std::string>(&*value);
  auto &layout = orbitals.layout;
  auto projector = *value;
  auto rule_location = location;
  if (source) {
    if (source->empty()) return;
    const auto rule = WL::parse("<BASISRULE>", *source);
    rule_location = rule.location;
    if (rule.is_call("projector1", 1) && !SIAM::is_spinless_symmetry(symtype)) {
      auto target = evaluator.evaluate_call("orbitalReference", rule_location, {evaluator.evaluate(rule.parts[1])});
      if (const auto *selected = std::get_if<WL::Orbital>(&target)) {
        const auto site = orbitals.seed_orbital(selected->index, rule_location);
        if (site < layout.wilson_orbital_count()) rule_location.fail("BASISRULE requires an impurity orbital");
        const auto position = layout.basis_orbital(site);
        if (!layout.mirror_positions.empty() && 2 * position + 1 != layout.orbital_count())
          rule_location.fail("BASISRULE requires an impurity orbital fixed by reflection");
        if (!layout.has_neutral_factors() && !layout.has_spin_kets()) {
          layout.singly_occupied_orbital = position;
          return;
        }
      }
      projector = evaluator.evaluate_call("projector1", rule_location, {std::move(target)});
    } else projector = evaluator.evaluate(rule);
  }
  // Templates bind no parameters: their basis rule must not depend on them.
  if (const auto values = evaluator.lookup("params"))
    projector = evaluator.evaluate_call("ReplaceAll", rule_location, {std::move(projector), *values});
  if (std::holds_alternative<WL::TensorOperator>(projector)) rule_location.fail("BASISRULE expects a fermion projector");
  layout.basis_projection = BasisProjection{orbitals.to_seed_operator(projector, rule_location)};
}

WL::Expression load_model(const std::string &model) {
  constexpr std::array builtins{std::pair{"SIAM", model_siam}, std::pair{"CLEAN", model_clean},
                                std::pair{"ZERO", model_zero}, std::pair{"ONE", model_one}, std::pair{"ZERO3CH", model_zero3ch},
                                std::pair{"SIDE", model_side}, std::pair{"SU4", model_su4},
                                std::pair{"SL3", model_sl3}, std::pair{"3CH1", model_3ch1},
                                std::pair{"KONDO", model_kondo}, std::pair{"KONDO2CH", model_kondo},
                                std::pair{"ONEKONDO2CH", model_onekondo2ch},
                                std::pair{"TWOKONDO", model_twokondo}, std::pair{"TWOKONDO2CH", model_twokondo}};
  for (const auto &[name, source] : builtins)
    if (model == name) return WL::parse("<" + model + ">", source);
  if (!model.ends_with(".m")) throw std::invalid_argument("param: expected a built-in model name or a .m file");
  return WL::parse(model, read_text(model));
}

void bind_extra(WL::Evaluator &evaluator, const ParameterSection &extra) {
  std::vector<WL::Value> rules;
  for (const auto &[name, value] : extra) {
    auto digits = std::string_view(value);
    if (digits.starts_with('+') || digits.starts_with('-')) digits.remove_prefix(1);
    WL::Value number;
    if (value.starts_with('!')) {
      number = evaluate_parameter_expression("[extra] " + name, value);
    } else if (!digits.empty() && digits.find_first_not_of("0123456789") == std::string_view::npos) {
      number = evaluator.evaluate(WL::parse("param [extra] " + name, value));
    } else {
      try {
        number = Tools::parse_parameter_double(value, name);
      } catch (const std::invalid_argument &) {
        continue; // Only numeric entries belong to this model layer.
      }
    }
    evaluator.bind("extra" + name, number);
    rules.push_back(WL::make_call("Rule", {}, {WL::Symbol{name, {}}, std::move(number)}));
  }
  evaluator.bind("params", WL::make_call("List", {}, std::move(rules)));
}

// The entries of [extra] that neither the model nor the requested operators have read, for a warning.
std::vector<std::string> unused_extra(const WL::Evaluator &evaluator, const ParameterSection &extra, const std::set<std::string> &read) {
  std::vector<std::string> unused;
  for (const auto &name : extra | ranges::views::keys) {
    const bool channel_width = name.starts_with("Gamma") && evaluator.was_read("gammaPolch" + name.substr(5));
    if (!channel_width && !read.contains(name) && !evaluator.was_read(name) && !evaluator.was_read("extra" + name)) unused.push_back(name);
  }
  return unused;
}

// The declared impurity orbitals d[], a[], b[], in the order of the seed.
constexpr std::array impurity_names{"d", "a", "b"};

// The impurity orbitals in the order of the seed, as written in the model: "d[]", "a[]", or "d[1]" for an indexed one.
std::vector<std::string> impurity_labels(const ModelOrbitals &orbitals) {
  const auto &layout = orbitals.layout;
  const auto wilson_count = layout.wilson_orbital_count();
  std::vector<std::size_t> sites = layout.impurity_basis;
  if (sites.empty())
    for (const auto index : range0(layout.impurities)) sites.push_back(wilson_count + index);
  std::vector<std::string> labels;
  for (const auto site : sites) {
    if (site < layout.orbital_count()) labels.push_back(std::string(impurity_names.at(site - wilson_count)) + "[]");
    else labels.push_back(fmt::format("d[{}]", orbitals.indexed_impurities.at(site - layout.orbital_count())));
  }
  return labels;
}

WL::Evaluator make_model_evaluator(ModelOrbitals &orbitals, const std::string_view symtype, const ParameterSection &settings) {
  using namespace AbelianShell;
  const auto &traits = *find_symmetry_traits(symtype);
  const bool spinless = SIAM::is_spinless_symmetry(symtype);
  const bool orbital_projection = SIAM::has_orbital_projection(symtype);
  const bool angular_momentum = SIAM::has_orbital_angular_momentum(symtype);
  const bool orbital_labels = orbital_projection || angular_momentum;
  WL::Evaluator evaluator;
  evaluator.bind("Ninit", WL::Exact(orbitals.layout.ninit));
  evaluator.bind("CHANNELS", WL::Exact(orbitals.layout.channels));
  evaluator.bind("NRDOTS", WL::Exact(orbitals.layout.impurities));
  evaluator.bind("SYMTYPE", std::string(symtype));
  evaluator.bind("SUPERCONDUCTING", traits.pairing);
  evaluator.bind("ISOSPIN", SIAM::has_isospin(symtype));
  evaluator.bind("ORBITALLABELS", orbital_labels);
  evaluator.bind("FERMIONBLOCKS", WL::Exact(traits.perchannel));
  evaluator.bind("SPINCOMPONENTS", traits.field || traits.perchannel > 1);
  evaluator.bind("SPINMODULOFOUR", SIAM::has_spin_modulo_four(symtype));
  evaluator.bind("SPINLESS", spinless);
  evaluator.bind("SEEDMATRIX", false);
  evaluator.bind("GLOBALSPINZ",
                 symtype == "U1" || symtype == "QSZ" || symtype == "QSZ4" || symtype == "SU2" || SIAM::has_channel_symmetries(symtype));
  evaluator.bind("UP", WL::Exact(1));
  evaluator.bind("DO", WL::Exact(0));
  evaluator.bind("CR", WL::Exact(0));
  evaluator.bind("AN", WL::Exact(1));
  for (const auto *name : {"conj", "nc", "pow", "fastpow", "number", "hubbard", "isozsq", "hop", "anhop", "genanhop", "anomaloushop", "holehop",
                           "twohop", "spinfliphop", "spinfliphopphi", "vev", "normalorder", "spinxyz", "spinall", "spinss", "spinx",
                           "spiny", "spinz", "spinplus", "spinminus", "isospinxyz", "isospin", "isospinx", "isospiny", "isospinz",
                           "isospinplus", "isospinminus", "nambu", "projector", "projector0", "projector1", "projector2", "projectorUP",
                           "projectorDO", "projector02"})
    evaluator.set_listable(name);
  evaluator.add_builtin("declareModelOrbitals", [&orbitals, spinless, orbital_labels, angular_momentum](
                                                     const WL::Location &location, const WL::Arguments args) -> WL::Value {
    orbitals.declare(args, location, spinless);
    if (orbital_labels && orbitals.layout.channels != 3) location.fail("Orbital symmetry requires three conduction channels");
    if (angular_momentum && orbitals.layout.impurities != 0) location.fail("QST and QJ require zero fermionic impurity orbitals");
    return {};
  });
  evaluator.set_fermion_arguments([&orbitals, orbital_labels](const AbelianShell::Fermion &factor,
                                                              const std::string_view head, const std::size_t arity)
                                    -> std::optional<std::vector<WL::Value>> {
    const auto &layout = orbitals.layout;
    const auto site = factor.mode / 2;
    const auto wilson_count = layout.wilson_orbital_count();
    std::vector<WL::Value> args{WL::Exact(factor.dagger ? 0 : 1)};
    if (site < wilson_count) {
      const auto n = site / layout.channels;
      const auto ch = static_cast<int>(site % layout.channels);
      if (head != "f" || (arity != 4 && (arity != 3 || n != 0))) return std::nullopt;
      args.emplace_back(WL::Exact(orbital_labels ? 1 - ch : ch));
      if (arity == 4) args.emplace_back(WL::Exact(n));
    } else if (site < layout.orbital_count()) {
      if (head != impurity_names.at(site - wilson_count) || arity != 2) return std::nullopt;
    } else {
      if (head != "d" || arity != 3 || site - layout.orbital_count() >= orbitals.indexed_impurities.size()) return std::nullopt;
      args.emplace_back(WL::Exact(orbitals.indexed_impurities.at(site - layout.orbital_count())));
    }
    args.emplace_back(WL::Exact(factor.mode % 2 == 0 ? 1 : 0));
    return args;
  });
  for (const auto index : range0(impurity_names.size())) {
    const auto name = impurity_names[index];
    evaluator.add_builtin(name, [&orbitals, index, name](const WL::Location &location, const WL::Arguments args) -> WL::Value {
      if (index >= orbitals.layout.impurities) location.fail(std::string(name) + "[] is unavailable for this model");
      orbitals.used = true;
      const bool fermion = args.size() == 2 || args.size() == 3;
      const auto labels = fermion ? args.subspan(1, args.size() - 2) : args;
      auto site = orbitals.layout.wilson_orbital_count() + index;
      if (labels.size() == 1 && index == 0 && orbitals.layout.impurities >= 1) {
        const auto label = checked_integer(labels[0], std::numeric_limits<int>::min(), std::numeric_limits<int>::max(), location,
                                           "Expected an integer impurity index");
        site = orbitals.indexed_impurity(label);
      } else if (!labels.empty()) {
        location.fail(std::string("Invalid arguments for ") + name);
      }
      if (fermion) return fermion_operator(site, args.front(), args.back(), location);
      return orbital_reference(site, name, args);
    });
  }
  evaluator.add_builtin("f", [&orbitals, orbital_labels](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    const bool fermion = args.size() == 3 || args.size() == 4;
    if (!fermion && args.size() != 1 && args.size() != 2) location.fail("Expected f[ch, (site)] or f[CR or AN, ch, (site), spin]");
    const auto &layout = orbitals.layout;
    const auto &label = args[fermion ? 1 : 0];
    const auto channel = orbital_labels
        ? static_cast<std::size_t>(1 - checked_integer(label, -1, 1, location, "Expected a Wilson orbital charge in [-1, 1]"))
        : checked_index(label, 0, layout.channels - 1, location, "Expected a Wilson channel index in [0, CHANNELS)");
    if (channel >= layout.channels) location.fail("Wilson orbital charge is unavailable in this model");
    const auto index = args.size() == 2 || args.size() == 4;
    const auto site = index ? checked_index(args[fermion ? 2 : 1], 0, layout.ninit, location, "Expected a Wilson site index in [0, Ninit]") : 0;
    orbitals.used = true;
    const auto orbital = layout.wilson_orbital(channel, site);
    if (fermion) return fermion_operator(orbital, args.front(), args.back(), location);
    return orbital_reference(orbital, "f", args);
  });
  if (symtype == "QST") {
    evaluator.add_builtin("orbitalMoment", [](const WL::Location &location, const WL::Arguments args) -> WL::Value {
      if (args.size() != 1) location.fail("orbitalMoment expects one component index");
      return qst_orbital_moment(checked_index(args[0], 0, 1, location, "Expected orbital moment component 0 or 1") == 1);
    });
  }
  if (symtype == "QJ") {
    evaluator.add_builtin("fj", [&orbitals](const WL::Location &location, const WL::Arguments args) -> WL::Value {
      if (args.size() != 3) location.fail("Expected fj[CR or AN, j, m]");
      if (orbitals.layout.channels != 3) location.fail("Declare the three QJ channels before using fj");
      const auto action = checked_index(args[0], 0, 1, location, "Expected CR or AN");
      const auto two_j = qj_twice_rank(args[1], location);
      const auto *m = std::get_if<WL::Exact>(&args[2]);
      if (!m) location.fail("Expected a QJ tensor projection");
      const auto two_m = checked_integer(WL::Exact(2 * *m), -two_j, two_j, location, "QJ tensor projection is out of range");
      if (two_m % 2 == 0) location.fail("QJ tensor projection must be a half-integer");
      orbitals.used = true;
      auto op = qj_creation(orbitals.layout, two_j, two_m);
      return action == 0 ? std::move(op) : adjoint(std::move(op));
    });
  }
  evaluator.add_builtin("orbitalNumber", [](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    if (args.size() != 1 && args.size() != 2) location.fail("number expects an orbital and optionally UP or DO");
    const auto site = orbital(args[0], location);
    if (args.size() == 1) return number(site);
    return number(site, spin_argument(args[1], location));
  });
  evaluator.add_builtin("orbitalQ", [](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    if (args.size() != 1) location.fail("orbitalQ expects one value");
    if (const auto *name = std::get_if<WL::Symbol>(&args[0])) return name->name == "d" || name->name == "a" || name->name == "b";
    return std::holds_alternative<WL::Orbital>(args[0]) || std::holds_alternative<WL::PureFunctionPtr>(args[0]);
  }, WL::Evaluator::BuiltinArguments::symbolic);
  evaluator.add_builtin("nc", [](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    if (args.size() == 2) {
      const auto *left = std::get_if<WL::FockState>(&args[0]);
      const auto *right = std::get_if<WL::FockState>(&args[1]);
      if (left && right) {
        if (!left->bra || right->bra) location.fail("Expected a Fock bra and ket");
        WL::Complex result{};
        for (const auto &[state, coefficient] : left->amplitudes)
          if (const auto amplitude = right->amplitudes.find(state); amplitude != right->amplitudes.end())
            result += std::conj(coefficient) * amplitude->second;
        return WL::machine_number(result, location);
      }
    }
    if (std::ranges::any_of(args, [](const auto &arg) { return std::holds_alternative<WL::TensorOperator>(arg); })) {
      WL::TensorOperator result{{unity(), {}}};
      for (const auto &arg : args) result = WL::tensor_product(result, WL::as_tensor_operator(arg, location), location);
      return result;
    }
    auto result = unity();
    for (const auto &arg : args) result = product(result, WL::as_operator(arg, location));
    return result;
  });
  evaluator.add_builtin("conj", [](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    if (args.size() != 1) location.fail("conj expects one number, operator or state");
    if (const auto *op = std::get_if<Operator>(&args[0])) return adjoint(*op);
    if (const auto *op = std::get_if<WL::TensorOperator>(&args[0])) {
      auto result = *op;
      for (auto &term : result) {
        term.fermions = adjoint(std::move(term.fermions));
        for (auto &factor : term.local)
          if (factor.size() != 0) factor.adjointInPlace();
      }
      return result;
    }
    if (const auto *state = std::get_if<WL::SpinState>(&args[0])) {
      auto result = *state;
      using Kind = WL::SpinState::Kind;
      result.kind = state->kind == Kind::ket ? Kind::bra : Kind::ket;
      return result;
    }
    if (const auto *state = std::get_if<WL::FockState>(&args[0])) return WL::FockState{state->amplitudes, !state->bra};
    if (const auto *z = std::get_if<WL::Complex>(&args[0])) return WL::machine_number(std::conj(*z), location);
    static_cast<void>(WL::real(args[0], location));
    return args[0];
  });
  evaluator.add_builtin("vacuum", [](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    if (!args.empty()) location.fail("vacuum expects no arguments");
    return WL::FockState{{{0, 1.0}}};
  });
  evaluator.add_builtin("vev", [](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    if (args.size() != 1) location.fail("vev expects one fermion operator or scalar");
    if (const auto *op = std::get_if<Operator>(&args[0])) {
      for (const auto &term : *op)
        if (std::ranges::any_of(term.ops, [](const auto &factor) { return factor.mode >= std::numeric_limits<State>::digits; }))
          location.fail("Fock state mode index is out of range");
      return WL::machine_number(matrix_element(State{}, *op, State{}), location);
    }
    if (std::holds_alternative<WL::Exact>(args[0]) || std::holds_alternative<double>(args[0]) ||
        std::holds_alternative<WL::Complex>(args[0])) return args[0];
    location.fail("vev expects a fermion operator or scalar in the empty Fock vacuum");
  });
  evaluator.add_builtin("ap", [](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    const auto *state = args.size() == 2 ? std::get_if<WL::FockState>(&args[1]) : nullptr;
    if (!state || state->bra) location.fail("ap expects a fermion operator and a Fock ket");
    WL::FockState result;
    for (const auto &[coef, factors] : WL::as_operator(args[0], location)) {
      for (const auto &[occupation, amplitude] : state->amplitudes) {
        auto current = occupation;
        int sign = 1;
        for (auto factor = factors.rbegin(); factor != factors.rend() && sign; ++factor) {
          if (factor->mode >= std::numeric_limits<AbelianShell::State>::digits) location.fail("Fock state mode index is out of range");
          const auto [phase, next] = AbelianShell::apply(*factor, current);
          sign *= phase;
          current = next;
        }
        if (sign != 0) result.amplitudes[current] += static_cast<double>(sign) * coef * amplitude;
      }
    }
    std::erase_if(result.amplitudes, [](const auto &entry) { return entry.second == WL::Complex{}; });
    return result;
  });
  evaluator.add_builtin("isospinPhase", [](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    if (args.size() != 1) location.fail("isospinPhase expects one site index");
    const auto index = checked_integer(args[0], std::numeric_limits<int>::min(), std::numeric_limits<int>::max(), location,
                                       "Expected an integer isospin site index");
    return WL::Exact(index % 2 == 0 ? 1 : -1);
  });
  for (const auto &[builtin, op] : std::array{std::pair{"creation", &cdag}, std::pair{"annihilation", &c}})
    evaluator.add_builtin(builtin, [name = builtin, component = op](const WL::Location &location, const WL::Arguments args) -> WL::Value {
      if (args.size() != 2) location.fail(std::string(name) + " expects an orbital and UP or DO");
      return component(orbital(args[0], location), spin_argument(args[1], location));
    });
  evaluator.add_builtin("defaultIsospinIndex", [&orbitals, symtype](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    if (args.size() != 1) location.fail("defaultIsospinIndex expects an orbital");
    return WL::Exact(default_isospin_index(orbitals.layout, orbital(args[0], location), symtype));
  });
  evaluator.add_builtin("Expand", [](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    if (args.size() != 1) location.fail("Expand expects one scalar or operator expression");
    // Arithmetic and nc already expand the native operator expression.
    if (std::holds_alternative<Operator>(args[0]) || std::holds_alternative<WL::TensorOperator>(args[0])) return args[0];
    // A template keeps the model parameters symbolic: a sum or product with symbolic coefficients stays as it is.
    if (std::holds_alternative<WL::Symbol>(args[0])) return args[0];
    if (const auto *call = std::get_if<WL::CallPtr>(&args[0]); call && ((*call)->head == "Plus" || (*call)->head == "Times")) return args[0];
    static_cast<void>(WL::complex(args[0], location));
    return args[0];
  }, WL::Evaluator::BuiltinArguments::symbolic);
  // Model parameters are resolved as numerical values.
  evaluator.add_builtin("snegrealconstants", [](const WL::Location &, const WL::Arguments) -> WL::Value { return {}; });
  evaluator.add_builtin("VMV", [&orbitals](const WL::Location &location, const WL::Arguments args) {
    return vector_matrix_vector(orbitals, location, args);
  });
  evaluator.add_builtin("SparseArray", sparse_spin_matrix);
  evaluator.add_builtin("MatrixExp", matrix_exponential);
  evaluator.add_builtin("clusterTwist", cluster_twist, WL::Evaluator::BuiltinArguments::symbolic);
  add_spin_ket_builtins(evaluator, orbitals);
  add_phonon_builtins(evaluator, orbitals);
  add_charge_builtins(evaluator, orbitals);
  const auto print = [](const WL::Location &, const WL::Arguments args) -> WL::Value {
    for (const auto &arg : args)
      std::visit([](const auto &value) {
        using T = std::decay_t<decltype(value)>;
        if constexpr (std::is_same_v<T, std::string> || std::is_same_v<T, WL::Exact> || std::is_same_v<T, double>
                      || std::is_same_v<T, WL::Complex>)
          std::cout << value;
        else if constexpr (std::is_same_v<T, Operator> || std::is_same_v<T, WL::TensorOperator>) std::cout << "<operator>";
        else std::cout << "<expression>";
      }, arg);
    std::cout << '\n';
    return {};
  };
  evaluator.add_builtin("Print", print);
  evaluator.add_builtin("Print2", print);
  evaluator.add_builtin("MyPrint", print);
  evaluator.add_builtin("MyVPrint", [print, &settings](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    if (args.empty()) location.fail("MyVPrint expects a verbosity level and optional messages");
    const auto verbosity = Tools::parse_parameter_double(SIAM::setting(settings, "mmadebug", "1"), "mmadebug");
    if (verbosity >= WL::real(args[0], location)) return print(location, args.subspan(1));
    return {};
  });
  evaluator.add_builtin("MyError", [](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    if (args.size() != 1 || !std::holds_alternative<std::string>(args[0])) location.fail("MyError expects one string");
    location.fail(std::get<std::string>(args[0]));
  });
  evaluator.add_builtin("isLR", [mirror = SIAM::without_mirror(symtype) != symtype](
                                 const WL::Location &location, const WL::Arguments args) -> WL::Value {
    if (!args.empty()) location.fail("isLR expects no arguments");
    return mirror;
  });
  evaluator.evaluate(WL::parse("<nrginit++ prelude>", model_prelude));
  return evaluator;
}

ObservableComponents tensor_components(const TensorRank rank, const WL::Value &value, const WL::Location &location,
                                       const ModelOrbitals &orbitals, const std::string_view symtype, WL::Evaluator &evaluator,
                                       const std::optional<int> sublattice_index = {}) {
  using namespace AbelianShell;
  const bool isospin = SIAM::has_isospin(symtype);
  const bool orbital_labels = SIAM::has_orbital_projection(symtype) || symtype == "QST";
  const auto blocks = perchannel(symtype);
  const auto operators = [&](const WL::Arguments components) -> ObservableComponents {
    if (std::ranges::any_of(components, [](const auto &arg) { return std::holds_alternative<WL::TensorOperator>(arg); })) {
      std::vector<WL::TensorOperator> result;
      for (const auto &arg : components) {
        auto tensor = WL::as_tensor_operator(arg, location);
        for (auto &term : tensor) term.fermions = orbitals.to_seed_operator(term.fermions, location);
        result.push_back(std::move(tensor));
      }
      return result;
    }
    std::vector<Operator> result;
    for (const auto &arg : components) result.push_back(orbitals.to_seed_operator(arg, location));
    return result;
  };
  if (rank == TensorRank::singlet || (rank == TensorRank::doublet && blocks > 1 && !isospin && symtype != "QJ")
      || (rank == TensorRank::triplet && SIAM::has_spin_modulo_four(symtype)))
    return operators(std::span(&value, 1));
  if (rank == TensorRank::doublet) {
    if (const auto *callback = std::get_if<WL::PureFunctionPtr>(&value)) {
      std::vector<WL::Value> components;
      if (SIAM::is_spinless_symmetry(symtype)) {
        const std::array<WL::Value, 2> args{WL::Exact(0), WL::Exact(1)};
        components.push_back(evaluator.evaluate_function(**callback, args));
      } else if (orbital_labels) {
        for (const int tz : {1, 0, -1})
          for (const int spin : {1, 0}) {
            const std::array<WL::Value, 3> args{WL::Exact(0), WL::Exact(tz), WL::Exact(spin)};
            components.push_back(evaluator.evaluate_function(**callback, args));
          }
      } else {
        if (blocks != 1 || symtype == "QJ")
          location.fail("Spin doublet callbacks require a spinful symmetry with one fermion block per channel");
        const auto component = [&](const int action, const int spin) {
          const std::array<WL::Value, 2> args{WL::Exact(action), WL::Exact(spin)};
          return evaluator.evaluate_function(**callback, args);
        };
        components = {component(0, 1), component(0, 0)};
        if (isospin) {
          if (!sublattice_index) location.fail("An isospin doublet callback requires a sublattice index");
          const double sign = *sublattice_index % 2 == 0 ? 1.0 : -1.0;
          components.push_back(evaluator.evaluate_call("Times", location, {sign, component(1, 0)}));
          components.push_back(evaluator.evaluate_call("Times", location, {-sign, component(1, 1)}));
        }
      }
      return operators(components);
    }
  }
  if (rank == TensorRank::doublet || rank == TensorRank::orbital_triplet || rank == TensorRank::quadruplet) {
    const auto *components = std::get_if<WL::CallPtr>(&value);
    if (components && (*components)->head == "List") {
      const auto &args = (*components)->arguments;
      const auto count = rank == TensorRank::orbital_triplet ? 3u
          : rank == TensorRank::quadruplet ? 4u
          : SIAM::is_spinless_symmetry(symtype) ? 1u
          : orbital_labels ? 6u
          : (isospin && blocks == 1 ? 4u : 2u);
      if (args.size() != count) location.fail("Expected " + std::to_string(count) + " tensor components");
      return operators(args);
    }
  }
  if (rank == TensorRank::orbital_triplet || rank == TensorRank::quadruplet
      || (rank == TensorRank::doublet && SIAM::has_orbital_angular_momentum(symtype)))
    location.fail("This tensor requires a list of components");
  // Spherical components from m=+1 to m=-1, in the SNEG convention.
  const auto factor = 1.0 / std::sqrt(2.0);
  if (rank == TensorRank::triplet) {
    if (const auto *list = std::get_if<WL::CallPtr>(&value); list && (*list)->head == "List") {
      if ((*list)->arguments.size() != 3) location.fail("Expected three spherical spin components in the order {+1, 0, -1}");
      return operators((*list)->arguments);
    }
  }
  if (rank == TensorRank::triplet && orbitals.layout.local_spin[0] && std::holds_alternative<WL::Exact>(value)) {
    if (!spin_ket_total_spin(symtype)) location.fail("A spin ket triplet requires a total-spin symmetry");
    const auto two_j = twice_spin(value, location);
    if (two_j != *orbitals.layout.local_spin[0]) location.fail("Spin triplet rank must match MAKESPINKET");
    const std::array spherical{std::pair{SpinComponent::raising, -factor}, std::pair{SpinComponent::z, 1.0},
                               std::pair{SpinComponent::lowering, factor}};
    std::vector<WL::TensorOperator> components;
    for (const auto &[component, coefficient] : spherical) {
      WL::TensorTerm term{unity(), {}};
      term.local[0] = coefficient * spin_matrix(two_j, component);
      components.push_back(WL::TensorOperator{std::move(term)});
    }
    return components;
  }
  const auto site = orbitals.seed_orbital(orbital(value, location), location);
  if (rank == TensorRank::doublet) return fermion_components(orbitals.layout, symtype, site, sublattice_index);
  return std::vector<Operator>{(-factor) * spinplus(site), spinz(site), factor * spinminus(site)};
}

std::vector<Observable> prepare_observables(const Params &params, ModelOrbitals &orbitals, std::string_view symtype, WL::Evaluator &evaluator,
                                             std::vector<std::string> &notes, const std::optional<ImpuritySubsystem> &impurity = {});

ImpuritySubsystem impurity_subsystem(const SeedLayout &layout) {
  if (!layout.has_neutral_factors() && !layout.basis_projection && !layout.spin_up_only) {
    if (layout.impurities == 1 && !layout.has_spin_kets()) {
      if (layout.singly_occupied_orbital) return {1};
      return {};
    }
    if (!layout.impurities && layout.local_spin[0] && !layout.local_spin[1] && !layout.spectator_spin)
      return {layout.local_spin[0]};
  }
  throw std::invalid_argument("impurity_entanglement requires one spinful impurity orbital or one localized spin.");
}

void export_legacy_operator(WL::Evaluator &evaluator, const std::string &name, const WL::Call &table, const std::string_view symtype) {
  const auto &location = table.location;
  const auto &args = table.arguments;
  const auto orbital_or_callback = evaluator.evaluate_call("orbitalReference", location, {args[0]});
  if (table.head == "SpinTripletTable") {
    evaluator.evaluate_call("mtTripletOp", location, {name, orbital_or_callback});
    return;
  }
  const auto *callback = std::get_if<WL::PureFunctionPtr>(&orbital_or_callback);
  if (!callback && !std::holds_alternative<WL::Orbital>(orbital_or_callback))
    location.fail("ireducTable expects an orbital or callback");
  const auto component = [&](const int action, const int spin) {
    if (callback) {
      const std::array<WL::Value, 2> inputs{WL::Exact(action), WL::Exact(spin)};
      return evaluator.evaluate_function(**callback, inputs);
    }
    return evaluator.evaluate_call(action == 0 ? "creation" : "annihilation", location, {orbital_or_callback, WL::Exact(spin)});
  };
  const auto blocks = perchannel(symtype);
  const bool isospin = SIAM::has_isospin(symtype);
  if (blocks == 1) {
    if (isospin && args.size() == 2) evaluator.evaluate_call("mtDoubletOp", location, {name, orbital_or_callback, args[1]});
    else {
      if (args.size() > 2) location.fail("ireducTable expects at most one optional index in this symmetry");
      evaluator.evaluate_call("mtDoubletOp", location, {name, orbital_or_callback});
    }
    return;
  }
  if (args.size() < 2) location.fail("ireducTable requires an explicit spin or fermion block index in this symmetry");
  if (blocks == 4) {
    const auto block = checked_integer(args[1], 0, 3, location, "Expected an irreducible fermion block from 0 to 3");
    evaluator.evaluate_call("mtDoubletOp", location, {name, component(block / 2, block % 2)});
    return;
  }
  const auto spin = checked_integer(args[1], 0, 1, location, "Expected UP or DO");
  if (!isospin) {
    evaluator.evaluate_call("mtDoubletOp", location, {name, component(0, spin)});
    return;
  }
  if (callback && args.size() != 3) location.fail("An isospin doublet callback requires a sublattice index");
  const auto index = args.size() == 3 ? args[2] : evaluator.evaluate_call("nnop", location, {orbital_or_callback});
  const auto sign = WL::real(evaluator.evaluate_call("isospinPhase", location, {index}), location) * (spin == 1 ? 1 : -1);
  const auto annihilation = evaluator.evaluate_call("Times", location, {sign, component(1, 1 - spin)});
  auto components = WL::make_call("List", location, {component(0, spin), annihilation});
  evaluator.evaluate_call("mtDoubletOp", location, {name, std::move(components)});
}

// What the evaluation of a model returns: the seed's Hamiltonian, a template's symbolic one, or the description.
enum class Purpose { seed, template_hamiltonian, description };

std::variant<Model, ModelDescription> evaluate(const ParameterSection &settings, const ParameterSection &extra, const Params &params,
                                               const PrepareChain &chain_for, const bool complex_data,
                                               const std::optional<int> floquet_cutoff, const Purpose purpose) {
  const auto model = SIAM::setting(settings, "model");
  const auto variant = SIAM::setting(settings, "variant");
  const auto band = SIAM::setting(settings, "band", "flat");
  const auto &symtype = params.symtype.value();
  const auto base = SIAM::without_mirror(symtype);
  const auto &traits = *find_symmetry_traits(symtype);
  ModelOrbitals orbitals{{params.Ninit.value()}};
  const auto &layout = orbitals.layout;
  const auto correction = SIAM::hybridization_correction(params);
  const std::size_t spin_blocks = params.polarized ? 2 : 1;
  const bool superconducting = traits.pairing;
  auto evaluator = make_model_evaluator(orbitals, symtype, settings);
  evaluator.add_builtin("clusterHopping", [&evaluator](const WL::Location &location, const WL::Arguments args) {
    return cluster_hopping(evaluator, location, args);
  });
  if (floquet_cutoff) add_floquet_builtins(evaluator, *floquet_cutoff);
  std::set<std::string> extra_read{"Gamma"}; // names read by this function or by param[name, "extra"]
  for (const bool exists : {false, true}) {
    const std::string head = exists ? "paramexists" : "param";
    evaluator.add_builtin(head, [&, exists, head](const WL::Location &location, const WL::Arguments args) -> WL::Value {
      if (args.size() != 2 || !std::holds_alternative<std::string>(args[0]) || !std::holds_alternative<std::string>(args[1]))
        location.fail(head + " expects a parameter name and section");
      const auto &name = std::get<std::string>(args[0]);
      const auto &section = std::get<std::string>(args[1]);
      if (section != "param" && section != "extra") location.fail(head + " expects section \"param\" or \"extra\"");
      const auto &parameters = section == "extra" ? extra : settings;
      const auto entry = parameters.find(name);
      if (section == "extra") extra_read.insert(name);
      if (exists) return entry != parameters.end();
      if (entry != parameters.end()) return entry->second;
      location.fail("Missing parameter " + name + " in [" + section + "]");
    });
  }
  evaluator.bind("MODEL", model);
  evaluator.bind("VARIANT", variant);
  std::istringstream requested(params.ops);
  std::vector<WL::Value> requested_names;
  for (std::string name; requested >> name;) requested_names.emplace_back(std::move(name));
  evaluator.bind("lops", WL::make_call("List", {}, std::move(requested_names)));
  evaluator.bind("z", params.z.value());
  evaluator.bind("POLARIZED", params.polarized.value());
  evaluator.bind("RUNGS", params.rungs.value());
  evaluator.add_builtin("optionvalue", [&settings](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    if (args.size() != 1 || !std::holds_alternative<std::string>(args[0])) location.fail("optionvalue expects an option name");
    const auto prefix = std::get<std::string>(args[0]) + "=";
    std::istringstream options(SIAM::setting(settings, "options"));
    for (std::string option; options >> option;)
      if (option.starts_with(prefix)) return option.substr(prefix.size());
    location.fail("Missing value for option " + prefix);
  });
  evaluator.add_builtin("ToExpression", [](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    if (args.size() != 1 || !std::holds_alternative<std::string>(args[0])) location.fail("ToExpression expects a numeric string");
    return evaluate_parameter_expression("ToExpression", "!" + std::get<std::string>(args[0]));
  });
  double gamma = 0.0;
  const bool local_qs_template = purpose == Purpose::template_hamiltonian && symtype == "QS" && model.ends_with(".m") && SIAM::setting(settings, "options").find("GENERATE_TEMPLATE_ALL") != std::string::npos;
  if (local_qs_template || chain_for) {
    const auto numbers = SIAM::model_parameters(extra, real_model_parameter);
    gamma = numbers.Gamma.value_or(0.0); // gammaPolCh stops if Gamma is missing
    if (numbers.U) evaluator.bind("U", *numbers.U);
    if (numbers.delta) evaluator.bind("delta", *numbers.delta);
    if (numbers.Gamma) evaluator.bind("Gamma", *numbers.Gamma);
    const bool builtin_model = !model.ends_with(".m");
    if (builtin_model && (variant == "EPS" || variant == "MAGFIELDEPS")) {
      const auto level = extra.find("eps");
      if (level == extra.end()) throw std::invalid_argument("param: variant=" + variant + " requires eps in [extra]");
      evaluator.bind("eps", real_model_parameter(level->second, "eps"));
    }
    if (builtin_model && (variant == "MAGFIELD" || variant == "MAGFIELDEPS" || variant == "SIAMFIELD")) {
      const auto field = extra.find("B");
      if (field == extra.end()) throw std::invalid_argument("param: variant=" + variant + " requires B in [extra]");
      const auto value = real_model_parameter(field->second, "B");
      if (base == "QS" || base == "SPSU2" || base == "ISO" || base == "ISO2")
        SIAM::require_setting(value == 0.0, symtype + " " + variant, "B=0");
      evaluator.bind("B", value);
    }
    if (variant == "COUPLED" || model == "SIDE") {
      const auto hopping = extra.find("t");
      if (hopping == extra.end()) throw std::invalid_argument("param: " + (model == "SIDE" ? "model=" + model : "variant=" + variant) + " requires t. Set it in [extra], also if it is zero");
      evaluator.bind("t", real_model_parameter(hopping->second, "t"));
    }
    if (model == "SL3") {
      SIAM::require_setting(Tools::parse_parameter_double(SIAM::setting(extra, "tpp", "0"), "tpp") == 0.0, "model=SL3", "tpp=0");
      extra_read.insert("tpp");
    }
    bind_extra(evaluator, extra);
  }
  if (!chain_for) {
    // In a template the legacy symbols stay symbolic. instantiate evaluates them as in direct generation: from Gamma1,
    // Gamma2 or Gamma3 in [extra] with a flat band, otherwise as gammaPolCh.
    for (const auto i : range1(3)) {
      const auto name = std::string(SIAM::channel_hybridization_symbol) + std::to_string(i);
      evaluator.bind(name, WL::Symbol{name, {}});
    }
  }
  const bool supplied_chain = params.matrix_chain_requested();
  const bool seed_matrices = supplied_chain && static_cast<bool>(chain_for);
  const auto matrices = [&]() -> const SeedMatrices & { return chain_for(layout.channels).matrices.value(); };
  // The per-channel symbols hold the diagonal of the site-zero blocks; for any other chain they are refused.
  const auto require_diagonal = [&](const WL::Location &location, const std::string_view symbol) {
    if (seed_matrices && !matrices().diagonal)
      location.fail(std::string(symbol) + " needs diagonal V 0 and E 0 with equal spins in chain_file; "
                    "the Hc and H0 of the band declarations carry the full blocks");
  };
  evaluator.bind("SEEDMATRIX", seed_matrices);
  if (seed_matrices) {
    const auto mode = [&](const WL::Value &value, const WL::Location &location) {
      return checked_index(value, 1, matrices().modes, location, "Expected a chain_file mode index in [1, modes]") - 1;
    };
    evaluator.add_builtin("seedModes", [&](const WL::Location &location, const WL::Arguments args) -> WL::Value {
      if (!args.empty()) location.fail("seedModes expects no arguments");
      return WL::Exact(matrices().modes);
    });
    evaluator.add_builtin("seedModeChannel", [&, mode](const WL::Location &location, const WL::Arguments args) -> WL::Value {
      if (args.size() != 1) location.fail("seedModeChannel expects a mode index");
      return WL::Exact(mode(args[0], location) / matrices().spins);
    });
    evaluator.add_builtin("seedSingleOrbital", [&](const WL::Location &location, const WL::Arguments args) -> WL::Value {
      if (!args.empty()) location.fail("seedSingleOrbital expects no arguments");
      const auto &m = matrices();
      double scale = 0, largest = 0;
      std::size_t row = 0, col = 0;
      for (const auto i : range0(m.modes))
        for (const auto j : range0(m.modes)) {
          const auto value = std::abs(m.coupling[i * m.modes + j]);
          scale = std::max(scale, value);
          if (i / m.spins != j / m.spins && value > largest) {
            largest = value;
            row = i;
            col = j;
          }
        }
      if (largest > 1e-12 * scale)
        location.fail(fmt::format("V 0 entry ({},{}) couples channels {} and {}, but one impurity orbital serves every channel; "
                                  "give impuritybasis with one orbital per channel",
                                  row + 1, col + 1, row / m.spins + 1, col / m.spins + 1));
      return {};
    });
    evaluator.add_builtin("seedModeSpin", [&, mode](const WL::Location &location, const WL::Arguments args) -> WL::Value {
      if (args.size() != 1) location.fail("seedModeSpin expects a mode index");
      const auto down = matrices().spins == 2 && mode(args[0], location) % 2 == 1;
      return WL::Exact(down ? 0 : 1);
    });
    for (const auto &[name, block] : std::array{std::pair{"hybV", &SeedMatrices::coupling}, std::pair{"E0", &SeedMatrices::onsite},
                                                std::pair{"D0", &SeedMatrices::pairing}}) {
      evaluator.add_builtin(name, [&, mode, builtin = name, member = block](const WL::Location &location, const WL::Arguments args) -> WL::Value {
        if (args.size() != 2) location.fail(std::string(builtin) + " expects two mode indices [i, j]");
        const auto &m = matrices();
        return WL::machine_number((m.*member).at(mode(args[0], location) * m.modes + mode(args[1], location)), location);
      });
    }
  }
  if (chain_for) {
    if (band == "flat" && !supplied_chain) {
      // These legacy symbols use Gamma1, Gamma2 or Gamma3 directly with the flat-band weight.
      for (const auto i : range1(3)) {
        const auto channel = std::to_string(i);
        if (const auto width = evaluator.lookup("extraGamma" + channel)) {
          const auto factor = (2.0 / std::numbers::pi_v<double> * correction) * params.bandrescale * WL::real(*width, {});
          evaluator.bind("gammaPolch" + channel, WL::machine_number(std::sqrt(WL::Complex(factor)), {}));
          evaluator.track("gammaPolch" + channel);
        }
      }
    }
    for (const auto &name : extra | ranges::views::keys) {
      evaluator.track(name);
      evaluator.track("extra" + name);
    }
    evaluator.add_builtin("coefxi", [&](const WL::Location &location, const WL::Arguments args) -> WL::Value {
      const auto [channel, site] = coefficient_index(args, layout, spin_blocks, location);
      return WL::machine_number(chain_for(layout.channels).coefficients.at(channel).xi.at(site), location);
    });
  }
  evaluator.bind("gammaA", SIAM::discretization(params) == Tools::NrgChain::FlatBandDiscretization::Y ? WL::Value(correction) : WL::Exact(1));
  evaluator.add_builtin("coefzeta", [&](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    const auto [channel, site] = coefficient_index(args, layout, spin_blocks, location);
    // With isospin symmetry the band is particle-hole symmetric and the onsite energies vanish (an onsite term would
    // break the symmetry in a template, where each symbolic term is checked separately). The flat band is symmetric too.
    if (!chain_for)
      return SIAM::has_isospin(symtype) || band == "flat" ? WL::Value(WL::Exact(0)) : WL::Value(WL::Symbol{std::string(SIAM::bath_onsite_symbol), location});
    require_diagonal(location, "coefzeta");
    return WL::machine_number(chain_for(layout.channels).coefficients.at(channel).zeta.at(site), location);
  });
  if (params.rungs) {
    for (const auto &[name, table] : std::array{std::pair{"coefxiR", &MixingTables::xi}, std::pair{"coefrung", &MixingTables::zeta}}) {
      evaluator.add_builtin(name, [&, member = table](const WL::Location &location, const WL::Arguments args) -> WL::Value {
        const auto [channel, site] = coefficient_index(args, layout, spin_blocks, location);
        return WL::machine_number((chain_for(layout.channels).rungs.at(channel).*member).at(site), location);
      });
    }
  }
  PairingTables pairing;
  std::vector<WL::Complex> channel_gaps;
  const auto prepare_pairing = [&] {
    const auto count = layout.channels * spin_blocks;
    if (pairing.delta.size() == count) return;
    const auto nmax = chain_for ? chain_for(layout.channels).nmax : layout.ninit;
    pairing = {};
    if (supplied_chain) {
      for (const auto gap : chain_for(layout.channels).pairing) {
        pairing.delta.push_back({gap});
        pairing.kappa.push_back({WL::Complex{}});
      }
      return;
    }
    if (params.tri.value() == "manual_nambu_new") {
      if (std::ranges::any_of(settings, [](const auto &entry) { return entry.first.starts_with("bcsgap"); }))
        throw std::invalid_argument("param: the bcsgap parameters conflict with the pairing tables of tri=manual_nambu_new");
      for (const auto channel : range1(count)) {
        const auto suffix = count == 1 ? std::string(".dat") : std::to_string(channel) + ".dat";
        const auto load = [&](const std::string &name) {
          // In energy units, like the other imported tables: bandrescale is already included.
          if (complex_data) return Tools::NrgChain::load_manual_complex_table(name + suffix, nmax + 1);
          const auto coefficients = Tools::NrgChain::load_manual_table(name + suffix, nmax + 1);
          return std::vector<WL::Complex>(coefficients.begin(), coefficients.end());
        };
        pairing.delta.push_back(load("scdelta"));
        pairing.kappa.push_back(load("sckappa"));
      }
      return;
    }
    SIAM::require_gap(settings, symtype);
    SIAM::validate_gap_indices(settings, layout.channels);
    channel_gaps = pairing_coefficients(settings, layout.channels, complex_data);
    auto scaled = channel_gaps;
    SIAM::scale_wilson_table(scaled, params.bandrescale, "bcsgap");
    // The two spin blocks of a polarized bath share each physical channel's singlet gap.
    for (const auto set : range0(count)) pairing.delta.emplace_back(nmax + 1, scaled[set % layout.channels]);
    pairing.kappa.assign(count, std::vector<WL::Complex>(nmax + 1));
  };
  // ONE/SDS combines the two leads into even and odd channels with the real couplings Cos[phi/4] and Sin[phi/4]; making
  // the odd coupling real reverses the odd channel's gap on every site. It is the S-D-S junction only for
  // bcsgap2 = -bcsgap1: with equal gaps the dot couples to one combination of the channels and phi drops out.
  bool require_sds_gaps = false;
  evaluator.add_builtin("sdsgapcheck", [&](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    if (!args.empty()) location.fail("sdsgapcheck[] expects no arguments");
    if (purpose == Purpose::description) return {};
    // tri=none leaves later sites to an external writer; imported tables need not agree with the constants.
    const auto &tri = params.tri.value();
    if (!chain_for || (tri != "old" && tri != "rkpw" && tri != "cpp"))
      location.fail("sdsgapcheck[] requires generated constant bcsgap1 and bcsgap2 (tri=old, rkpw or cpp), not a template or manual coefficients");
    if (layout.channels != 2 || !superconducting || params.polarized || band != "flat")
      location.fail("sdsgapcheck[] requires two unpolarized physical channels with a flat band and a pairing symmetry; call it after def2ch[1]");
    require_sds_gaps = true;
    return {};
  }, WL::Evaluator::BuiltinArguments::symbolic);
  if (superconducting) {
    evaluator.add_builtin("coefdelta", [&](const WL::Location &location, const WL::Arguments args) -> WL::Value {
      const auto [channel, site] = coefficient_index(args, layout, spin_blocks, location);
      if (!chain_for) {
        // One symbol per channel (instantiate resolves it from bcsgap, or bcsgap1, bcsgap2, ...). Mirror symmetry
        // requires equal gaps: there the channels share one symbol, since each channel's term alone breaks the symmetry.
        if (base != symtype || layout.channels * spin_blocks == 1) return WL::Symbol{std::string(SIAM::bath_pairing_symbol), location};
        return WL::Symbol{SIAM::channel_pairing_symbol(channel), location};
      }
      require_diagonal(location, "coefdelta");
      prepare_pairing();
      return WL::machine_number(pairing.delta.at(channel).at(site), location);
    });
    evaluator.add_builtin("coefkappa", [&](const WL::Location &location, const WL::Arguments args) -> WL::Value {
      const auto [channel, site] = coefficient_index(args, layout, spin_blocks, location);
      if (!chain_for) return WL::Exact(0);
      prepare_pairing();
      return WL::machine_number(pairing.kappa.at(channel).at(site), location);
    });
  }
  const bool integrated_weight = supplied_chain || band == "asymode" || band == "dmft" || band == "cosine" || band == "manual";
  evaluator.add_builtin("thetaCh", [&](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    const auto channel = channel_argument(args, layout.channels * spin_blocks, location);
    if (integrated_weight) {
      if (!chain_for) location.fail("An integrated bath weight is available when generating the Wilson chain");
      require_diagonal(location, "thetaCh");
      return chain_for(layout.channels).coefficients.at(channel).theta;
    }
    return WL::Exact(2); // Total weight of an unshifted or shifted flat band.
  });
  evaluator.add_builtin("gammaPolCh", [&](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    const auto channel = channel_argument(args, layout.channels * spin_blocks, location);
    if (!chain_for) return WL::Symbol{std::string(SIAM::hybridization_symbol), location};
    if (supplied_chain) {
      require_diagonal(location, "gammaPolCh");
      return WL::machine_number(chain_for(layout.channels).coupling.at(channel), location);
    }
    const auto weight = integrated_weight ? chain_for(layout.channels).coefficients.at(channel).theta : 2.0;
    if (band == "asymode") return SIAM::asymode_hybridization(weight);
    if (SIAM::missing_hybridization(settings, extra)) throw std::invalid_argument(SIAM::missing_hybridization_message(settings));
    // theta.dat holds the integral over the band in energy units; the other weights refer to the band [-1,1].
    return SIAM::hybridization(gamma, band == "manual" ? 1.0 : params.bandrescale.value(), correction, weight);
  });
  const auto script = load_model(model);
  evaluator.evaluate(script);
  resolve_impurity_basis(evaluator, orbitals, script.location);
  orbitals.layout.floquet_cutoff = floquet_cutoff;
  if (purpose != Purpose::description && !evaluator.has_value("H")) script.location.fail("Model must assign the Hamiltonian to H");
  const auto basis_hook = SIAM::setting(settings, "hook_basis");
  if (!basis_hook.empty()) {
    if (floquet_cutoff) evaluate_unit_basis_hook(basis_hook);
    else evaluate_basis_hook(evaluator, orbitals, basis_hook);
  }
  resolve_spin_kets(evaluator, orbitals.layout, symtype, script.location);
  orbitals.spin_kets_resolved = true;
  // The channel structure of the symmetries with several channels (it does not depend on the model parameters).
  const auto resolve_channel_layout = [&] {
    if (base != symtype) {
      SIAM::require_setting(traits.supports_channels(layout.channels), "symtype=" + symtype, "two conduction channels");
      resolve_mirror_positions(evaluator, orbitals.layout, script.location);
    }
    if (SIAM::has_channel_symmetries(symtype)) {
      SIAM::require_setting(traits.supports_channels(layout.channels), "symtype=" + symtype, "two conduction channels");
      resolve_orbital_channels(evaluator, orbitals.layout, script.location);
    }
    if (symtype == "SL3") {
      SIAM::require_setting(traits.supports_channels(layout.channels), "symtype=SL3", "three conduction channels");
      resolve_orbital_channels(evaluator, orbitals.layout, script.location);
    }
    if (SIAM::has_orbital_projection(symtype)) {
      SIAM::require_setting(traits.supports_channels(layout.channels), "symtype=" + symtype, "three conduction channels");
      resolve_orbital_charges(evaluator, orbitals, symtype, script.location);
    }
    if (SIAM::has_orbital_angular_momentum(symtype)) {
      SIAM::require_setting(traits.supports_channels(layout.channels), "symtype=" + symtype, "three conduction channels");
      SIAM::require_setting(layout.impurities == 0, "symtype=" + symtype, "zero fermionic impurity orbitals");
      if (symtype == "QJ") {
        if (const auto triplets = evaluator.lookup("qjImpurityTriplets")) {
          const auto *list = std::get_if<WL::CallPtr>(&*triplets);
          if (!list || (*list)->head != "List" || !(*list)->arguments.empty())
            script.location.fail("A bath-only QJ model requires empty qjImpurityTriplets");
        }
      }
    }
  };
  if (purpose == Purpose::description) return ModelDescription{layout.channels, impurity_labels(orbitals)};
  if (!chain_for || !superconducting) SIAM::validate_gap_indices(settings, layout.channels);
  if (!chain_for) {
    auto symbolic = local_qs_template ? evaluator.evaluate(WL::parse("<model parameters>", "H /. params")) : *evaluator.lookup("H");
    if (local_qs_template && (!layout.local_spin[0] || layout.local_spin[1] || layout.has_phonons()))
      script.location.fail("A local QS template requires one localized spin");
    resolve_channel_layout();
    // BASISRULE (e.g. the singly occupied orbital of a projected Kondo model) restricts the template's seed basis.
    resolve_basis_rule(evaluator, orbitals, symtype, script.location);
    if (local_qs_template && (layout.singly_occupied_orbital || layout.basis_projection || layout.charge_cutoff))
      script.location.fail("A local QS template requires an unprojected spin and fermion basis");
    // The isospin signs of the orbitals do not depend on the parameters; templates need them for the seed basis.
    if (SIAM::has_isospin(symtype)) resolve_isospin_signs(evaluator, orbitals.layout, symtype, script.location);
    std::vector<std::string> notes;
    auto observables = prepare_observables(params, orbitals, symtype, evaluator, notes);
    return Model{layout, std::move(symbolic), {}, std::move(observables), {}, std::move(notes)};
  }
  auto resolved = evaluator.evaluate(WL::parse("<model parameters>", "H /. params"));
  if (SIAM::has_isospin(symtype)) resolve_isospin_signs(evaluator, orbitals.layout, symtype, script.location);
  if (superconducting) prepare_pairing();
  if (require_sds_gaps) {
    if (evaluator.has_value("coefdelta") || evaluator.has_value("coefkappa"))
      script.location.fail("sdsgapcheck[] requires generated bcsgap1 and bcsgap2, not custom pairing coefficients");
    if (channel_gaps.at(0).imag() != 0.0 || channel_gaps.at(0) != -channel_gaps.at(1))
      script.location.fail("ONE/SDS requires real, opposite gaps: set both (e.g. bcsgap1=0.1 and bcsgap2=-0.1), "
                           "or set bcsgap=0 for the normal limit. Use a physical-lead model for independent gaps.");
  }
  resolve_channel_layout();
  if (base != symtype && pairing.delta.size() == 2 && pairing.delta[0] != pairing.delta[1])
    script.location.fail("Mirror symmetry requires equal pairing in both channels");
  resolve_basis_rule(evaluator, orbitals, symtype, script.location);
  orbitals.layout.spin_up_only = symtype == "QS" && SIAM::boolean_setting(settings, "spinless", false);
  if (layout.spin_up_only && layout.has_spin_kets()) script.location.fail("A spin-up-only QS seed cannot include local spin kets");
  const auto make_tensor = evaluator.lookup("MAKEPHONONTENSOR");
  if (make_tensor && !floquet_cutoff) {
    static_cast<void>(checked_integer(*make_tensor, 1, 1, script.location, "MAKEPHONONTENSOR expects one oscillator after a local spin"));
    if (!layout.local_spin[0] || layout.local_spin[1] || layout.phonon_cutoffs[1] || symtype == "QST")
      script.location.fail("MAKEPHONONTENSOR requires one local spin and one oscillator");
    const auto cutoff = evaluator.lookup("nph");
    if (!cutoff) script.location.fail("Specify nph with MAKEPHONONTENSOR");
    const auto nph = checked_integer(*cutoff, 0, std::numeric_limits<int>::max() - 1, script.location, "Expected a nonnegative phonon cutoff");
    if (layout.phonon_cutoffs[0] && *layout.phonon_cutoffs[0] != nph) script.location.fail("Inconsistent phonon cutoff");
    orbitals.layout.phonon_cutoffs[0] = nph;
    orbitals.layout.phonon_tensor = true;
  }
  if (const auto modes = evaluator.lookup("MAKEPHONON")) {
    if (layout.phonon_tensor) script.location.fail("Specify a single phonon basis declaration");
    const auto declared = checked_integer(*modes, 1, 2, script.location, "MAKEPHONON expects one or two phonon modes");
    const auto used = std::ranges::count_if(layout.phonon_cutoffs, [](const auto &cutoff) { return cutoff.has_value(); });
    if (declared != used) script.location.fail("Supply a cutoff for each declared phonon mode");
  } else if (layout.has_phonons() && !layout.phonon_tensor) {
    script.location.fail("Set MAKEPHONON to declare the phonon basis");
  }
  if (const auto make_floquet = evaluator.lookup("MAKEFLOQUET")) {
    static_cast<void>(checked_integer(*make_floquet, 1, 1, script.location, "MAKEFLOQUET expects one mode coordinate"));
    if (!floquet_cutoff) script.location.fail("MAKEFLOQUET requires floquet=true and an Ncut option");
    if (layout.phonon_cutoffs[1]) script.location.fail("Native Floquet seeds support one preceding phonon factor");
  } else if (floquet_cutoff) {
    script.location.fail("Set MAKEFLOQUET to declare the Floquet basis");
  }
  if (make_tensor && floquet_cutoff) {
    static_cast<void>(checked_integer(*make_tensor, 1, 1, script.location, "Native Floquet supports a single auxiliary phonon tensor factor"));
    const auto cutoff = evaluator.lookup("nph");
    if (!cutoff) script.location.fail("Specify nph=0 with MAKEPHONONTENSOR");
    static_cast<void>(checked_integer(*cutoff, 0, 0, script.location, "Native Floquet requires zero cutoff in MAKEPHONONTENSOR"));
  }
  if (layout.charge_cutoff && (layout.has_phonons() || layout.has_spin_kets() || floquet_cutoff))
    script.location.fail("A finite charge ladder requires a single local factor");
  if (const auto matched = layout.parity_matched_orbital) {
    if (!layout.phonon_cutoffs[0] || layout.phonon_cutoffs[1] != 1 || layout.has_spin_kets() || floquet_cutoff ||
        SIAM::is_spinless_symmetry(symtype) || SIAM::has_orbital_angular_momentum(symtype))
      script.location.fail("basisParityMatch requires a spinful seed with two local coordinates and a final parity coordinate of cutoff one");
    orbitals.layout.parity_matched_orbital = orbitals.seed_orbital(*matched, script.location);
  }
  if (layout.has_neutral_factors() && ((layout.has_spin_kets() && !layout.phonon_tensor) || layout.spin_up_only ||
                                     layout.singly_occupied_orbital || base != symtype))
    script.location.fail("Unsupported combination of local factors, basis projections or mirror parity");
  auto seed_hamiltonian = std::holds_alternative<WL::TensorOperator>(resolved) ? std::move(resolved)
      : WL::Value(orbitals.to_seed_operator(resolved, script.location));
  std::optional<ImpuritySubsystem> impurity;
  if (params.impurity_entanglement) impurity = impurity_subsystem(layout);
  std::vector<std::string> notes;
  auto observables = prepare_observables(params, orbitals, symtype, evaluator, notes, impurity);
  for (const auto &name : unused_extra(evaluator, extra, extra_read))
    notes.push_back("WARNING: [extra] " + name + " is read neither by the model nor by the operators in ops; it has no effect on data.");
  return Model{layout, std::move(seed_hamiltonian), std::move(pairing), std::move(observables), impurity, std::move(notes)};
}

} // namespace

Model evaluate_model(const ParameterSection &settings, const ParameterSection &extra, const Params &params,
                     const PrepareChain &chain_for, const bool complex_data, const std::optional<int> floquet_cutoff) {
  const auto purpose = chain_for ? Purpose::seed : Purpose::template_hamiltonian;
  return std::get<Model>(evaluate(settings, extra, params, chain_for, complex_data, floquet_cutoff, purpose));
}

ModelDescription describe_model(const ParameterSection &settings, const ParameterSection &extra, const Params &params) {
  return std::get<ModelDescription>(evaluate(settings, extra, params, {}, false, {}, Purpose::description));
}

namespace {

// Whether a dynamical susceptibility requested in param contains the singlet operator (settings of the form A-B).
bool in_bosonic_spectrum(const Params &params, const std::string &name) {
  std::istringstream input(params.specs.value() + " " + params.specchit.value());
  for (std::string pair; input >> pair;)
    if (pair.starts_with(name + "-") || pair.ends_with("-" + name)) return true;
  return false;
}

std::vector<Observable> prepare_observables(const Params &params, ModelOrbitals &orbitals, const std::string_view symtype, WL::Evaluator &evaluator,
                                             std::vector<std::string> &notes, const std::optional<ImpuritySubsystem> &impurity) {
  std::istringstream input(params.ops);
  std::set<std::string> names;
  for (std::string name; input >> name;) names.insert(std::move(name));
  const auto requested = names;
  std::vector<Observable> observables;
  const auto &layout = orbitals.layout;
  if (impurity) {
    const auto required = impurity->singlets(*find_symmetry_traits(symtype));
    if (layout.has_spin_kets()) {
      // Scalar |m><m| in a spin-projection symmetry. SU(2) needs no operators.
      for (const auto i : range0(required.size())) {
        WL::TensorTerm projector{AbelianShell::unity(), {}};
        projector.local[0] = ::Eigen::MatrixXcd::Zero(required.size(), required.size());
        projector.local[0](i, i) = 1.0;
        projector.spaces[0] = WL::LocalSpace::spin;
        observables.push_back({required[i], TensorRank::singlet, std::vector<WL::TensorOperator>{{std::move(projector)}}});
        names.erase(required[i]);
      }
    } else {
      names.insert(required.begin(), required.end()); // use the ordinary orbital definitions in observables.m
    }
  }
  if (names.empty()) return observables;
  const auto base = SIAM::without_mirror(symtype);
  evaluator.bind("CHANNELS", WL::Exact(layout.channels));
  evaluator.bind("NRDOTS", WL::Exact(layout.impurities));
  evaluator.bind("SPINSU2", base == "QS" || base == "SPSU2" || base == "QSTZ");
  evaluator.bind("MIRROREDCHANNELS", !layout.mirror_positions.empty());
  if (layout.phonon_cutoffs[0] && !layout.phonon_cutoffs[1] && !layout.phonon_tensor)
    evaluator.bind("PHONONCUTOFF", WL::Exact(*layout.phonon_cutoffs[0]));
  evaluator.bind("HASSPINKET", layout.local_spin[0].has_value() && !layout.second_spin_ket);
  evaluator.bind("HASTWOSPINKETS", layout.second_spin_ket);
  if (layout.second_spin_ket) {
    evaluator.bind("SPINKET1", WL::Exact(WL::Exact(*layout.local_spin[0]) / 2));
    evaluator.bind("SPINKET2", WL::Exact(WL::Exact(*layout.local_spin[1]) / 2));
  }
  evaluator.bind("SPINKETTOTALSPIN", spin_ket_total_spin(symtype) && !layout.spectator_spin);
  evaluator.bind("KONDOEXCHANGEFERMION", symtype == "QSZ" || symtype == "ISOSZ" || symtype == "SU2");
  evaluator.add_builtin("isospinSign", [&layout](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    if (args.size() != 1) location.fail("isospinSign expects an orbital");
    const auto sign = layout.isospin_signs.at(orbital(args[0], location));
    return WL::Exact(sign > 0.0 ? 1 : -1);
  });
  struct Registration {
    const char *head;
    TensorRank rank;
    bool global = false;
  };
  constexpr std::string_view tz_doublet = "mtTzDoubletOp";
  constexpr std::array registrations{Registration{"mtSingletOp", TensorRank::singlet}, Registration{"mtDoubletOp", TensorRank::doublet},
                                      Registration{tz_doublet.data(), TensorRank::doublet},
                                      Registration{"mtTripletOp", TensorRank::triplet}, Registration{"mtGlobalOp", TensorRank::singlet, true},
                                      Registration{"mtOrbTripletComponents", TensorRank::orbital_triplet}};
  std::set<std::string> defined; // names of all operators defined for this symmetry type
  bool custom_operators = false;
  // A definition in modeloperators.m replaces the built-in operator with the same name.
  std::set<std::string> custom_names;
  std::map<std::string, std::string> failed; // built-in definitions that do not fit the model, with the error
  const auto replaceable = [&requested, &custom_names, &custom_operators](const std::string &name) {
    return custom_operators && requested.contains(name) && !custom_names.contains(name);
  };
  const auto requested_operator = [&names, &defined, &custom_names, &custom_operators, replaceable](const WL::Value &value) {
    const auto *name = std::get_if<std::string>(&value);
    if (name) defined.insert(*name);
    return !name || names.contains(*name) || replaceable(*name) || (custom_operators && custom_names.contains(*name));
  };
  // Whether to define the operator now. It is removed from names, the operators that are still to be defined.
  const auto claim = [&names, &observables, &notes, &custom_names, &custom_operators, &failed, replaceable](const std::string &name,
                                                                                                         const WL::Location &location) {
    if (custom_operators && custom_names.contains(name)) location.fail("Operator " + name + " is defined twice in modeloperators.m");
    const bool replaced = replaceable(name);
    if (replaced) {
      custom_names.insert(name);
      failed.erase(name);
      if (std::erase_if(observables, [&name](const auto &observable) { return observable.name == name; }) != 0)
        notes.push_back("The definition of " + name + " in modeloperators.m replaces the built-in operator " + name + ".");
    }
    return names.erase(name) != 0 || replaced;
  };
  for (const auto &[head, tensor_rank, is_global] : registrations) {
    const bool tz = head == tz_doublet;
    if (tz && !SIAM::has_orbital_projection(symtype)) continue;
    if (tensor_rank == TensorRank::orbital_triplet && symtype != "QST") continue;
    evaluator.add_builtin(
        head, [&observables, &orbitals, &evaluator, &custom_operators, &failed, &params, &notes, claim, symtype, rank = tensor_rank, global = is_global, tz](
                  const WL::Location &location, const WL::Arguments args) -> WL::Value {
          const bool indexed_doublet = args.size() == 3 && rank == TensorRank::doublet && !tz;
          if ((args.size() != 2 && !indexed_doublet) || !std::holds_alternative<std::string>(args[0]))
            location.fail("Expected an operator name and expression, with an optional sublattice index for a doublet");
          const auto &name = std::get<std::string>(args[0]);
          if (claim(name, location)) {
            if (tz) static_cast<void>(orbital(args[1], location));
            std::optional<int> index;
            if (indexed_doublet) {
              if (!std::holds_alternative<WL::Orbital>(args[1]) && !std::holds_alternative<WL::PureFunctionPtr>(args[1]))
                location.fail("A doublet sublattice index requires an orbital or callback");
              index = checked_integer(args[2], std::numeric_limits<int>::min(), std::numeric_limits<int>::max(), location,
                                      "Expected an integer sublattice index");
            }
            // An orbital gives the components of both spins. Here data has a separate operator for each spin component.
            if (rank == TensorRank::doublet && SIAM::has_isospin(symtype) && perchannel(symtype) == 2 && std::holds_alternative<WL::Orbital>(args[1]))
              notes.push_back("WARNING: mtDoubletOp[\"" + name + "\", ...] with an orbital gives wrong matrix elements in symtype=" + std::string(symtype) +
                              ", where each spin component is a separate operator. Declare the components with their isospin partners, for the orbital d[]:"
                              " mtDoubletOp[\"" + name + "_u\", {d[CR,UP], (-1)^nnop[d[]] d[AN,DO]}] and mtDoubletOp[\"" + name +
                              "_d\", {d[CR,DO], -(-1)^nnop[d[]] d[AN,UP]}].");
            try {
              observables.push_back({name, rank, tensor_components(rank, args[1], location, orbitals, symtype, evaluator, index), global, {},
                                     custom_operators ? Observable::Source::custom : Observable::Source::builtin,
                                     rank == TensorRank::singlet && (custom_operators || in_bosonic_spectrum(params, name))});
            } catch (const std::runtime_error &error) {
              if (custom_operators || orbitals.layout.impurity_basis.empty()) throw;
              failed.emplace(name, std::string(error.what()) + ". The built-in definition of " + name +
                             " uses the orbitals d[], a[], b[]. Define it for the orbitals of impuritybasis in modeloperators.m,"
                             " e.g. mtSingletOp[\"n1\", number[d[1]]] or mtDoubletOp[\"A1\", d[1]], and request this name in ops");
            }
          }
          return WL::make_call("List", location, {});
        }, WL::Evaluator::BuiltinArguments::symbolic, requested_operator);
  }
  if (symtype == "QJ") {
    evaluator.add_builtin("ireducTableQJ", [&evaluator](const WL::Location &location, const WL::Arguments args) -> WL::Value {
      if (args.size() != 2) location.fail("ireducTableQJ expects a callback and tensor rank");
      const auto *callback = std::get_if<WL::PureFunctionPtr>(&args[0]);
      if (!callback) location.fail("ireducTableQJ expects a pure function");
      const auto two_j = qj_twice_rank(args[1], location);
      std::vector<WL::Value> components;
      for (const auto i : range0(two_j + 1)) {
        const auto two_m = two_j - 2 * static_cast<int>(i);
        const std::array<WL::Value, 2> inputs{WL::Exact(0), WL::Exact(WL::Exact(two_m) / 2)};
        components.push_back(evaluator.evaluate_function(**callback, inputs));
      }
      return WL::make_call("List", location, std::move(components));
    });
    evaluator.add_builtin("mtOp", [&](const WL::Location &location, const WL::Arguments args) -> WL::Value {
      if (args.size() != 4 || !std::holds_alternative<std::string>(args[0]) || !std::holds_alternative<std::string>(args[2]))
        location.fail("mtOp expects a name, callback, QJ tensor tag and table function");
      const auto &name = std::get<std::string>(args[0]);
      const auto &tag = std::get<std::string>(args[2]);
      if (tag != "d" && tag != "q") location.fail("QJ mtOp expects tensor tag d or q");
      if (claim(name, location)) {
        const auto *table = std::get_if<WL::PureFunctionPtr>(&args[3]);
        if (!table) location.fail("mtOp expects a pure table function");
        const auto rank = tag == "d" ? TensorRank::doublet : TensorRank::quadruplet;
        const auto components = evaluator.evaluate_function(**table, args.subspan(1, 1));
        observables.push_back({name, rank, tensor_components(rank, components, location, orbitals, symtype, evaluator)});
      }
      return WL::make_call("List", location, {});
    });
  }
  evaluator.add_builtin("mtQSZTZLadderOps", [&](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    if (symtype != "QSZTZ") location.fail("mtQSZTZLadderOps requires QSZTZ symmetry");
    if (args.size() != 3 || !std::holds_alternative<std::string>(args[0]) || !std::holds_alternative<std::string>(args[1]))
      location.fail("mtQSZTZLadderOps expects two names and a raising operator");
    const auto &plus = std::get<std::string>(args[0]);
    const auto &minus = std::get<std::string>(args[1]);
    if (plus == minus) location.fail("mtQSZTZLadderOps requires distinct raising and lowering names");
    const bool raising = claim(plus, location);
    const bool lowering = claim(minus, location);
    if (raising || lowering) {
      auto op = orbitals.to_seed_operator(args[2], location);
      if (raising) observables.push_back({plus, TensorRank::triplet, std::vector<WL::Operator>{op}, false, 2});
      if (lowering) observables.push_back({minus, TensorRank::triplet, std::vector<WL::Operator>{adjoint(std::move(op))}, false, -2});
    }
    return WL::make_call("List", location, {});
  });
  evaluator.add_builtin("ireducTable", [](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    if (args.empty() || args.size() > 3)
      location.fail("ireducTable expects an orbital or callback and optional spin, block or sublattice indices");
    return WL::make_call("List", location, {WL::make_call("FermionDoubletTable", location, std::vector<WL::Value>(args.begin(), args.end()))});
  }, WL::Evaluator::BuiltinArguments::symbolic);
  evaluator.add_builtin("ireducsigmaTable", [](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    if (args.size() != 1) location.fail("ireducsigmaTable expects one spin operator");
    return WL::make_call("List", location, {WL::make_call("SpinTripletTable", location, {args.front()})});
  }, WL::Evaluator::BuiltinArguments::symbolic);
  evaluator.evaluate(WL::parse("<nrginit++ observables>", model_observables));
  constexpr auto local_operators = "modeloperators.m";
  if (std::filesystem::exists(local_operators)) {
    custom_operators = true;
    const auto script = WL::parse(local_operators, read_text(local_operators));
    auto exported = evaluator.evaluate(script);
    if (evaluator.has_value("texportable")) exported = *evaluator.lookup("texportable");
    const auto *list = std::get_if<WL::CallPtr>(&exported);
    if (list && (*list)->head == "List") {
      const auto &entries = (*list)->arguments;
      for (const auto i : range0(entries.size())) {
        const auto *table = std::get_if<WL::CallPtr>(&entries[i]);
        if (!table || ((*table)->head != "FermionDoubletTable" && (*table)->head != "SpinTripletTable")) continue;
        const auto &call = **table;
        const auto prefix = call.head == "SpinTripletTable" ? 't' : 'd';
        if (i == 0) call.location.fail("An irreducible table requires a preceding operator header");
        const auto header = list_arguments(entries[i - 1], call.location);
        const auto *tag = header.size() == 1 ? std::get_if<std::string>(&header.front()) : nullptr;
        if (!tag || tag->size() <= 1 || tag->front() != prefix)
          call.location.fail(std::string("Expected an irreducible table header {\"") + prefix + "name\"}");
        if (const auto name = tag->substr(1); names.contains(name) || replaceable(name)) export_legacy_operator(evaluator, name, call, symtype);
      }
    }
  }
  if (!failed.empty()) throw std::invalid_argument(failed.begin()->second);
  // These archived models request longitudinal components without emitting blocks.
  if (layout.local_spin[0] && (spin_ket_total_spin(symtype) || symtype == "SPU1LR")) {
    names.erase("SZ");
    names.erase("SZ2");
  }
  const auto model_value = evaluator.lookup("MODEL");
  const auto *model = model_value ? std::get_if<std::string>(&*model_value) : nullptr;
  if (symtype == "SPU1LR" && model && *model == "ONEKONDO2CH") {
    // The archived reflected seed omits the singlet spin components it requests.
    for (const auto name : {"S1X", "S1Z", "S1X2", "S1Y2", "S1Z2"}) names.erase(name);
  }
  if (!names.empty()) {
    const auto &name = *names.begin();
    const auto by_spin = defined.contains(name + "_u") && defined.contains(name + "_d")
        ? "; for symtype=" + std::string(symtype) + " request " + name + "_u and " + name + "_d" : std::string{};
    throw std::invalid_argument("param: unsupported observable " + name + by_spin);
  }
  return observables;
}

} // namespace

} // namespace NRG::Initializer
