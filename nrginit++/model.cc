#include "model.hpp"
#include "models.hpp"
#include "spin-ket.hpp"

#include "common/flat_siam.hpp"

#include <array>
#include <cmath>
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

std::vector<WL::Complex> pairing_coefficients(const ParameterSection &settings, const std::size_t count, const double bandrescale,
                                              const bool complex_data) {
  const auto scaled_gap = [bandrescale, complex_data](const auto &setting) {
    WL::Complex gap;
    if (setting.second.starts_with('!')) {
      gap = WL::complex(evaluate_parameter_expression(setting.first, setting.second), {});
    } else {
      gap = Tools::parse_parameter_double(setting.second, setting.first);
    }
    if (!complex_data && gap.imag() != 0.0)
      throw std::invalid_argument("param: " + setting.first + " requires options=COMPLEX for a complex gap");
    const auto scaled = gap * bandrescale;
    if (!std::isfinite(scaled.real()) || !std::isfinite(scaled.imag())
        || (gap.real() != 0.0 && scaled.real() == 0.0) || (gap.imag() != 0.0 && scaled.imag() == 0.0))
      throw std::invalid_argument("param: scaled " + setting.first + " is out of machine range");
    return scaled;
  };
  if (const auto gap = settings.find("bcsgap"); gap != settings.end())
    return std::vector<WL::Complex>(count, scaled_gap(*gap));

  std::vector<WL::Complex> result(count);
  std::size_t supplied = 0;
  for (const auto channel : range0(count))
    if (const auto gap = settings.find("bcsgap" + std::to_string(channel + 1)); gap != settings.end()) {
      result[channel] = scaled_gap(*gap);
      ++supplied;
    }
  if (supplied != 0 && supplied != count)
    throw std::invalid_argument("param: specify bcsgap or one bcsgap value per coefficient set");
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
    const auto count = layout.orbital_count();
    const auto wilson_count = layout.wilson_orbital_count();
    if (site < wilson_count || (!layout.impurity_index && site < count)) return site;
    if (layout.impurity_index && site >= count && indexed_impurities.at(site - count) == *layout.impurity_index) return wilson_count;
    location.fail("The expression uses an orbital outside impuritybasis");
  }

  AbelianShell::Operator to_seed_operator(const WL::Value &value, const WL::Location &location) const {
    auto op = WL::as_operator(value, location);
    if (layout.impurity_index || !indexed_impurities.empty()) {
      std::erase_if(op, [](const auto &term) { return term.coef == WL::Complex{}; });
      for (auto &term : op)
        for (auto &fermion : term.ops) fermion.mode = 2 * seed_orbital(fermion.mode / 2, location) + fermion.mode % 2;
    }
    return op;
  }

  void declare(const WL::Arguments args, const WL::Location &location, const bool spinless) {
    if (args.size() != 2) location.fail("Expected channel and impurity counts");
    const auto channels = checked_index(args[0], 1, 4, location, "Expected one to four channels");
    const auto impurities = checked_index(args[1], 0, spinless ? 3 : 2, location,
                                          spinless ? "Expected zero to three impurity orbitals" : "Expected zero, one or two impurity orbitals");
    if (used && (channels != layout.channels || impurities != layout.impurities))
      location.fail("Declare the channel and impurity counts before using orbitals");
    const SeedLayout declared{layout.ninit, channels, impurities};
    if (declared.orbital_count() > (spinless ? 8 : 4))
      location.fail(spinless ? "Spinless seeds support up to eight orbitals including retained Wilson sites"
                             : "Seeds support up to four orbitals including retained Wilson sites");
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
  constexpr auto range = "Expected an exact integer or half-integer spin in [0, 2]";
  if (!spin) location.fail(range);
  return checked_integer(WL::Exact(2 * *spin), 0, 4, location, range);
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

void add_spin_ket_builtins(WL::Evaluator &evaluator, ModelOrbitals &orbitals) {
  using Kind = WL::SpinState::Kind;
  for (const auto &[name, kind] : std::array{std::pair{"spinket", Kind::ket}, std::pair{"spinbra", Kind::bra}}) {
    evaluator.add_builtin(name, [name = name, kind = kind](const WL::Location &location, const WL::Arguments args) {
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
  for (const auto &[suffix, component] : components) {
    evaluator.add_builtin(std::string("spinmatrix") + suffix, [component = component](const WL::Location &location, const WL::Arguments args) {
      if (args.size() != 1) location.fail("spinmatrix expects one spin");
      return matrix_list(spin_matrix(twice_spin(args[0], location), component), location);
    });
    evaluator.add_builtin(std::string("spinketbra") + suffix, [&orbitals, component = component](const WL::Location &location,
                                                                                                  const WL::Arguments args) -> WL::Value {
      if (args.size() != 1 && args.size() != 2) location.fail("spinketbra expects a spin and optional position");
      const auto position = spin_ket_position(args, location);
      const auto two_j = twice_spin(args[0], location);
      use_spin_ket(orbitals, position, two_j, location);
      WL::TensorTerm term{AbelianShell::unity(), {}};
      term.local[position] = spin_matrix(two_j, component);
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
    return WL::TensorOperator{
        {identity, {spin_matrix(first, SpinComponent::z), spin_matrix(second, SpinComponent::z)}},
        {0.5 * identity, {spin_matrix(first, SpinComponent::raising), spin_matrix(second, SpinComponent::lowering)}},
        {0.5 * identity, {spin_matrix(first, SpinComponent::lowering), spin_matrix(second, SpinComponent::raising)}}};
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
  if (layout.impurities != 0 || layout.ninit != 0) location.fail("Spin kets require Ninit=0 and zero fermionic impurity orbitals");
  if (symtype == "QST" && layout.local_spin[1].value_or(0) % 2 != 0) location.fail("QST requires integer orbital momentum");
}

void add_phonon_builtins(WL::Evaluator &evaluator, ModelOrbitals &orbitals) {
  enum class Component { number, raising, lowering };
  constexpr std::array functions{std::pair{"phononnumber", Component::number}, std::pair{"phononplus", Component::raising},
                                 std::pair{"phononminus", Component::lowering}};
  for (const auto &[name, component] : functions) {
    evaluator.add_builtin(name, [&orbitals, component = component](const WL::Location &location, const WL::Arguments args) -> WL::Value {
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
      matrix = ::Eigen::MatrixXcd::Zero(cutoff + 1, cutoff + 1);
      if (component == Component::number) {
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
      const auto cutoff = orbitals.layout.phonon_cutoffs[0];
      if (args.size() != 1 || !cutoff) location.fail("Expected an occupation in a declared phonon space");
      const auto occupation = checked_integer(args[0], 0, *cutoff, location, "Phonon occupation exceeds the cutoff");
      WL::TensorTerm term{AbelianShell::unity(), {}};
      term.local[0] = ::Eigen::MatrixXcd::Zero(*cutoff + 1, *cutoff + 1);
      // Multiplying these factors in nc[ket[i], bra[j]] produces the matrix unit |i><j|.
      term.local[0](ket ? occupation : 0, ket ? 0 : occupation) = 1.0;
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
  Operator result;
  for (const auto i : range0(left.size())) {
    const auto row = list_arguments(matrix[i], location);
    for (const auto j : range0(right.size())) {
      const auto coefficient = WL::complex(row[j], location);
      if (coefficient != cmpl{})
        result = std::move(result) + coefficient * product(WL::as_operator(left[i], location), WL::as_operator(right[j], location));
    }
  }
  return result;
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

void resolve_orbital_charges(WL::Evaluator &evaluator, ModelOrbitals &orbitals, const std::string_view symtype, const WL::Location &location) {
  auto &layout = orbitals.layout;
  const auto name = symtype == "QSTZ" ? "qstzImpurityCharges" : "qsztzImpurityCharges";
  const auto count = layout.orbital_count();
  const auto wilson_count = layout.wilson_orbital_count();
  if (const auto basis = evaluator.lookup("impuritybasis")) {
    const auto *list = std::get_if<WL::CallPtr>(&*basis);
    if (!list || (*list)->head != "List" || (*list)->arguments.size() != layout.impurities)
      location.fail("impuritybasis must contain the declared impurity orbitals");
    for (const auto &entry : (*list)->arguments) {
      const auto site = orbital(entry, location);
      if (site < wilson_count) location.fail("impuritybasis must contain only impurity orbitals");
      if (site >= count) layout.impurity_index = orbitals.indexed_impurities.at(site - count);
    }
  }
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
  if (!source) location.fail("BASISRULE requires a string with projector1 on one impurity orbital");
  if (source->empty()) return;
  const auto rule = WL::parse("<BASISRULE>", *source);
  if (!rule.is_call("projector1", 1) || SIAM::is_spinless_symmetry(symtype))
    rule.location.fail("BASISRULE supports projector1 on one spinful impurity orbital");
  auto &layout = orbitals.layout;
  const auto site = orbitals.seed_orbital(orbital(evaluator.evaluate(rule.parts[1]), rule.location), rule.location);
  if (site < layout.wilson_orbital_count()) rule.location.fail("BASISRULE requires an impurity orbital");
  const auto position = layout.basis_orbital(site);
  if (!layout.mirror_positions.empty() && 2 * position + 1 != layout.orbital_count())
    rule.location.fail("BASISRULE requires an impurity orbital fixed by reflection");
  layout.singly_occupied_orbital = position;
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
  evaluator.bind("GLOBALSPINZ",
                 symtype == "U1" || symtype == "QSZ" || symtype == "QSZ4" || symtype == "SU2" || SIAM::has_channel_symmetries(symtype));
  evaluator.bind("UP", WL::Exact(1));
  evaluator.bind("DO", WL::Exact(0));
  evaluator.bind("CR", WL::Exact(0));
  evaluator.bind("AN", WL::Exact(1));
  evaluator.add_builtin("declareModelOrbitals", [&orbitals, spinless, orbital_labels, angular_momentum](
                                                     const WL::Location &location, const WL::Arguments args) -> WL::Value {
    orbitals.declare(args, location, spinless);
    if (orbital_labels && orbitals.layout.channels != 3) location.fail("Orbital symmetry requires three conduction channels");
    if (angular_momentum && orbitals.layout.impurities != 0) location.fail("QST and QJ require zero fermionic impurity orbitals");
    return {};
  });
  constexpr std::array impurity_names{"d", "a", "b"};
  for (const auto index : range0(spinless ? impurity_names.size() : 2u)) {
    const auto name = impurity_names[index];
    evaluator.add_builtin(name, [&orbitals, index, name, orbital_projection](const WL::Location &location, const WL::Arguments args) -> WL::Value {
      if (index >= orbitals.layout.impurities) location.fail(std::string(name) + "[] is unavailable for this model");
      orbitals.used = true;
      const bool fermion = args.size() == 2 || (orbital_projection && args.size() > 2);
      const auto labels = fermion ? args.subspan(1, args.size() - 2) : args;
      auto site = orbitals.layout.wilson_orbital_count() + index;
      if (labels.size() == 1 && orbital_projection && index == 0 && orbitals.layout.impurities == 1) {
        const auto label = checked_integer(labels[0], std::numeric_limits<int>::min(), std::numeric_limits<int>::max(), location,
                                           "Expected an integer impurity index");
        site = orbitals.indexed_impurity(label);
      } else if (!labels.empty()) {
        location.fail(std::string("Invalid arguments for ") + name);
      }
      if (fermion) return fermion_operator(site, args.front(), args.back(), location);
      return WL::Orbital{site};
    });
  }
  evaluator.add_builtin("f", [&orbitals, orbital_labels](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    const bool fermion = args.size() == 3;
    if (!fermion && args.size() != 1 && args.size() != 2) location.fail("Expected f[ch], f[ch, i], or f[CR or AN, ch, spin]");
    const auto &layout = orbitals.layout;
    const auto &label = args[fermion ? 1 : 0];
    const auto channel = orbital_labels
        ? static_cast<std::size_t>(1 - checked_integer(label, -1, 1, location, "Expected a Wilson orbital charge in [-1, 1]"))
        : checked_index(label, 0, layout.channels - 1, location, "Expected a Wilson channel index in [0, CHANNELS)");
    if (channel >= layout.channels) location.fail("Wilson orbital charge is unavailable in this model");
    const auto site = args.size() == 2 ? checked_index(args[1], 0, layout.ninit, location, "Expected a Wilson site index in [0, Ninit]") : 0;
    orbitals.used = true;
    const auto orbital = layout.wilson_orbital(channel, site);
    if (fermion) return fermion_operator(orbital, args.front(), args.back(), location);
    return WL::Orbital{orbital};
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
  evaluator.add_builtin("hubbard", [](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    if (args.size() != 1) location.fail("hubbard expects an orbital");
    const auto site = orbital(args[0], location);
    return product(number(site, Spin::up), number(site, Spin::down));
  });
  evaluator.add_builtin("hop", [](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    if (args.size() != 2 && args.size() != 3) location.fail("hop expects two orbitals and optionally UP or DO");
    const auto left = orbital(args[0], location);
    const auto right = orbital(args[1], location);
    if (args.size() == 2) return hop(left, right);
    return hop(left, right, spin_argument(args[2], location));
  });
  evaluator.add_builtin("nc", [](const WL::Location &location, const WL::Arguments args) -> WL::Value {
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
    if (args.size() != 1) location.fail("conj expects one number, operator or spin state");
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
    if (const auto *z = std::get_if<WL::Complex>(&args[0])) return WL::machine_number(std::conj(*z), location);
    static_cast<void>(WL::real(args[0], location));
    return args[0];
  });
  const std::array local_operators{std::pair{"spinz", &spinz}, std::pair{"spinx", &spinx}, std::pair{"spiny", &spiny},
                                   std::pair{"spinplus", &spinplus}, std::pair{"spinminus", &spinminus},
                                   std::pair{"isospinx", &isospinx}, std::pair{"isospiny", &isospiny}, std::pair{"isospinz", &isospinz},
                                   std::pair{"isospinplus", &isospinplus}, std::pair{"isospinminus", &isospinminus}};
  for (const auto &[name, component] : local_operators)
    evaluator.add_builtin(name, [name = name, component = component](const WL::Location &location, const WL::Arguments args) -> WL::Value {
      const auto operator_name = std::string_view(name);
      if (operator_name.starts_with("isospin") && args.size() == 2) {
        const auto index = checked_integer(args[1], std::numeric_limits<int>::min(), std::numeric_limits<int>::max(), location,
                                           "Expected an integer isospin site index");
        const auto sign = operator_name == "isospinz" || index % 2 == 0 ? 1.0 : -1.0;
        return sign * component(orbital(args[0], location));
      }
      if (args.size() != 1) location.fail(std::string(name) + " expects an orbital");
      return component(orbital(args[0], location));
    });
  for (const auto &[name, component] : std::array{std::pair{"creation", &cdag}, std::pair{"annihilation", &c}})
    evaluator.add_builtin(name, [name = name, component = component](const WL::Location &location, const WL::Arguments args) -> WL::Value {
      if (args.size() != 2) location.fail(std::string(name) + " expects an orbital and UP or DO");
      return component(orbital(args[0], location), spin_argument(args[1], location));
    });
  evaluator.add_builtin("defaultIsospinIndex", [&orbitals, symtype](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    if (args.size() != 1) location.fail("defaultIsospinIndex expects an orbital");
    return WL::Exact(default_isospin_index(orbitals.layout, orbital(args[0], location), symtype));
  });
  for (const auto *name : {"Expand", "Simplify"})
    evaluator.add_builtin(name, [name](const WL::Location &location, const WL::Arguments args) -> WL::Value {
      if (args.size() != 1) location.fail(std::string(name) + " expects one scalar or operator expression");
      // Arithmetic and nc already evaluate the native operator expression.
      if (std::holds_alternative<Operator>(args[0]) || std::holds_alternative<WL::TensorOperator>(args[0])) return args[0];
      static_cast<void>(WL::complex(args[0], location));
      return args[0];
    });
  // Model parameters are resolved as numerical values.
  evaluator.add_builtin("snegrealconstants", [](const WL::Location &, const WL::Arguments) -> WL::Value { return {}; });
  evaluator.add_builtin("VMV", [&orbitals](const WL::Location &location, const WL::Arguments args) {
    return vector_matrix_vector(orbitals, location, args);
  });
  add_spin_ket_builtins(evaluator, orbitals);
  add_phonon_builtins(evaluator, orbitals);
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
  if (rank == TensorRank::singlet || (rank == TensorRank::doublet && blocks > 1 && !isospin && symtype != "QJ")
      || (rank == TensorRank::triplet && SIAM::has_spin_modulo_four(symtype))) {
    if (const auto *op = std::get_if<WL::TensorOperator>(&value)) return std::vector<WL::TensorOperator>{*op};
    return std::vector<Operator>{orbitals.to_seed_operator(value, location)};
  }
  if (rank == TensorRank::doublet) {
    if (const auto *callback = std::get_if<WL::PureFunctionPtr>(&value)) {
      std::vector<Operator> components;
      if (orbital_labels) {
        for (const int tz : {1, 0, -1})
          for (const int spin : {1, 0}) {
            const std::array<WL::Value, 3> args{WL::Exact(0), WL::Exact(tz), WL::Exact(spin)};
            components.push_back(orbitals.to_seed_operator(evaluator.evaluate_function(**callback, args), location));
          }
      } else {
        if (blocks != 1 || symtype == "QJ" || SIAM::is_spinless_symmetry(symtype))
          location.fail("Spin doublet callbacks require a spinful symmetry with one fermion block per channel");
        const auto component = [&](const int action, const int spin) {
          const std::array<WL::Value, 2> args{WL::Exact(action), WL::Exact(spin)};
          return orbitals.to_seed_operator(evaluator.evaluate_function(**callback, args), location);
        };
        components = {component(0, 1), component(0, 0)};
        if (isospin) {
          if (!sublattice_index) location.fail("An isospin doublet callback requires a sublattice index");
          const double sign = *sublattice_index % 2 == 0 ? 1.0 : -1.0;
          components.push_back(sign * component(1, 0));
          components.push_back(-sign * component(1, 1));
        }
      }
      return components;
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
      if (std::ranges::any_of(args, [](const auto &arg) { return std::holds_alternative<WL::TensorOperator>(arg); })) {
        std::vector<WL::TensorOperator> result;
        for (const auto &arg : args) result.push_back(WL::as_tensor_operator(arg, location));
        return result;
      }
      std::vector<Operator> result;
      for (const auto &arg : args) result.push_back(orbitals.to_seed_operator(arg, location));
      return result;
    }
  }
  if (rank == TensorRank::orbital_triplet || rank == TensorRank::quadruplet
      || (rank == TensorRank::doublet && SIAM::has_orbital_angular_momentum(symtype)))
    location.fail("This tensor requires a list of components");
  // Spherical components from m=+1 to m=-1, in the SNEG convention.
  const auto factor = 1.0 / std::sqrt(2.0);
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

std::vector<Observable> prepare_observables(const std::string &requested, ModelOrbitals &orbitals, std::string_view symtype,
                                             WL::Evaluator &evaluator);

} // namespace

Model evaluate_model(const ParameterSection &settings, const ParameterSection &extra, const Params &params,
                     const PrepareChain &chain_for, const bool complex_data, const std::optional<int> floquet_cutoff) {
  const auto model = SIAM::setting(settings, "model", "SIAM");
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
  if (floquet_cutoff) add_floquet_builtins(evaluator, *floquet_cutoff);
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
      if (exists) return entry != parameters.end();
      if (entry != parameters.end()) return entry->second;
      location.fail("Missing parameter " + name + " in [" + section + "]");
    });
  }
  evaluator.bind("MODEL", model);
  evaluator.bind("VARIANT", variant);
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
  if (chain_for) {
    const auto numbers = SIAM::model_parameters(settings, extra, real_model_parameter);
    gamma = numbers.Gamma;
    evaluator.bind("U", numbers.U);
    evaluator.bind("delta", numbers.delta);
    evaluator.bind("Gamma", numbers.Gamma);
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
      const auto hopping = SIAM::setting(extra, "t", SIAM::setting(settings, "t", "0"));
      evaluator.bind("t", real_model_parameter(hopping, "t"));
    }
    if (model == "SL3")
      SIAM::require_setting(Tools::parse_parameter_double(SIAM::setting(extra, "tpp", "0"), "tpp") == 0.0, "model=SL3", "tpp=0");
    bind_extra(evaluator, extra);
    if (band == "flat") {
      // These legacy symbols use Gamma1, Gamma2 or Gamma3 directly with the flat-band weight.
      for (const auto i : range1(3)) {
        const auto channel = std::to_string(i);
        if (const auto width = evaluator.lookup("extraGamma" + channel)) {
          const auto factor = (2.0 / std::numbers::pi_v<double> * correction) * WL::real(*width, {});
          evaluator.bind("gammaPolch" + channel, WL::machine_number(std::sqrt(WL::Complex(factor)), {}));
        }
      }
    }
    evaluator.add_builtin("coefxi", [&](const WL::Location &location, const WL::Arguments args) -> WL::Value {
      const auto [channel, site] = coefficient_index(args, layout, spin_blocks, location);
      return WL::machine_number(chain_for(layout.channels).coefficients.at(channel).xi.at(site), location);
    });
  }
  evaluator.bind("gammaA", SIAM::discretization(params) == Tools::NrgChain::FlatBandDiscretization::Y ? WL::Value(correction) : WL::Exact(1));
  evaluator.add_builtin("coefzeta", [&](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    const auto [channel, site] = coefficient_index(args, layout, spin_blocks, location);
    if (!chain_for) return WL::Symbol{std::string(SIAM::bath_onsite_symbol), location};
    return WL::machine_number(chain_for(layout.channels).coefficients.at(channel).zeta.at(site), location);
  });
  if (params.rungs) {
    for (const auto &[name, table] : std::array{std::pair{"coefxiR", &MixingTables::xi}, std::pair{"coefrung", &MixingTables::zeta}}) {
      evaluator.add_builtin(name, [&, table = table](const WL::Location &location, const WL::Arguments args) -> WL::Value {
        const auto [channel, site] = coefficient_index(args, layout, spin_blocks, location);
        return WL::machine_number((chain_for(layout.channels).rungs.at(channel).*table).at(site), location);
      });
    }
  }
  PairingTables pairing;
  const auto prepare_pairing = [&] {
    const auto count = layout.channels * spin_blocks;
    if (pairing.delta.size() == count) return;
    const auto nmax = chain_for ? chain_for(layout.channels).nmax : layout.ninit;
    pairing = {};
    if (params.tri.value() == "manual_nambu_new") {
      for (const auto channel : range1(count)) {
        const auto suffix = count == 1 ? std::string(".dat") : std::to_string(channel) + ".dat";
        const auto load = [&](const std::string &name) {
          auto table = [&] {
            if (complex_data) return Tools::NrgChain::load_manual_complex_table(name + suffix, nmax + 1);
            const auto coefficients = Tools::NrgChain::load_manual_table(name + suffix, nmax + 1);
            return std::vector<WL::Complex>(coefficients.begin(), coefficients.end());
          }();
          SIAM::scale_wilson_table(table, params.bandrescale, name);
          return table;
        };
        pairing.delta.push_back(load("scdelta"));
        pairing.kappa.push_back(load("sckappa"));
      }
      return;
    }
    for (const auto gap : pairing_coefficients(settings, count, params.bandrescale, complex_data))
      pairing.delta.emplace_back(nmax + 1, gap);
    pairing.kappa.assign(count, std::vector<WL::Complex>(nmax + 1));
    // The archived SDS convention reverses the second gap on sites added after site zero.
    if (model == "ONE" && variant == "SDS")
      for (auto &gap : std::span(pairing.delta.at(1)).subspan(1)) gap = -gap;
  };
  if (superconducting) {
    evaluator.add_builtin("coefdelta", [&](const WL::Location &location, const WL::Arguments args) -> WL::Value {
      const auto [channel, site] = coefficient_index(args, layout, spin_blocks, location);
      if (!chain_for) return WL::Symbol{std::string(SIAM::bath_pairing_symbol), location};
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
  const bool integrated_weight = band == "asymode" || band == "dmft" || band == "cosine" || band == "manual";
  evaluator.add_builtin("thetaCh", [&](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    const auto channel = channel_argument(args, layout.channels * spin_blocks, location);
    if (integrated_weight) return chain_for(layout.channels).coefficients.at(channel).theta;
    return WL::Exact(2); // Total weight of an unshifted or shifted flat band.
  });
  evaluator.add_builtin("gammaPolCh", [&](const WL::Location &location, const WL::Arguments args) -> WL::Value {
    const auto channel = channel_argument(args, layout.channels * spin_blocks, location);
    if (!chain_for) return WL::Symbol{std::string(SIAM::hybridization_symbol), location};
    const auto weight = integrated_weight ? chain_for(layout.channels).coefficients.at(channel).theta : 2.0;
    if (band == "asymode") return std::sqrt(1.0 / std::numbers::pi_v<double>) * std::sqrt(weight);
    return SIAM::hybridization(gamma, params.bandrescale, correction, weight);
  });
  const auto script = load_model(model);
  evaluator.evaluate(script);
  orbitals.layout.floquet_cutoff = floquet_cutoff;
  if (!evaluator.has_value("H")) script.location.fail("Model must assign the Hamiltonian to H");
  if (!chain_for) {
    auto symbolic = evaluator.lookup("H");
    if (symtype == "SPSU2") {
      const auto modes = evaluator.lookup("MAKEPHONON");
      if (!modes || !layout.phonon_cutoffs[0] || layout.phonon_cutoffs[1])
        script.location.fail("SPSU2 templates require a local phonon basis with one mode");
      static_cast<void>(checked_integer(*modes, 1, 1, script.location, "SPSU2 templates require MAKEPHONON=1"));
    }
    return {layout, std::move(*symbolic), {}, prepare_observables(params.ops, orbitals, symtype, evaluator)};
  }
  auto resolved = evaluator.evaluate(WL::parse("<model parameters>", "H /. params"));
  resolve_spin_kets(evaluator, orbitals.layout, symtype, script.location);
  orbitals.spin_kets_resolved = true;
  if (SIAM::has_isospin(symtype)) resolve_isospin_signs(evaluator, orbitals.layout, symtype, script.location);
  if (superconducting) prepare_pairing();
  if (base != symtype) {
    SIAM::require_setting(traits.supports_channels(layout.channels), "symtype=" + symtype, "two conduction channels");
    resolve_mirror_positions(evaluator, orbitals.layout, script.location);
    if (pairing.delta.size() == 2 && pairing.delta[0] != pairing.delta[1])
      script.location.fail("Mirror symmetry requires equal pairing in both channels");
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
  resolve_basis_rule(evaluator, orbitals, symtype, script.location);
  orbitals.layout.spin_up_only = symtype == "QS" && parse_bool(SIAM::setting(settings, "spinless", "false"));
  if (layout.spin_up_only && layout.has_spin_kets()) script.location.fail("A spin-up-only QS seed cannot include local spin kets");
  if (const auto modes = evaluator.lookup("MAKEPHONON")) {
    const auto declared = checked_integer(*modes, 1, 2, script.location, "MAKEPHONON expects one or two phonon modes");
    const auto used = std::ranges::count_if(layout.phonon_cutoffs, [](const auto &cutoff) { return cutoff.has_value(); });
    if (declared != used) script.location.fail("Supply a cutoff for each declared phonon mode");
  } else if (layout.has_phonons()) {
    script.location.fail("Set MAKEPHONON to declare the phonon basis");
  }
  if (const auto make_floquet = evaluator.lookup("MAKEFLOQUET")) {
    static_cast<void>(checked_integer(*make_floquet, 1, 1, script.location, "MAKEFLOQUET expects one mode coordinate"));
    if (!floquet_cutoff) script.location.fail("MAKEFLOQUET requires floquet=true and an Ncut option");
    if (layout.phonon_cutoffs[1]) script.location.fail("Native Floquet seeds support one preceding phonon factor");
  } else if (floquet_cutoff) {
    script.location.fail("Set MAKEFLOQUET to declare the Floquet basis");
  }
  if (const auto make_tensor = evaluator.lookup("MAKEPHONONTENSOR")) {
    if (!floquet_cutoff) script.location.fail("MAKEPHONONTENSOR requires a native Floquet basis");
    static_cast<void>(checked_integer(*make_tensor, 1, 1, script.location, "Native Floquet supports a single auxiliary phonon tensor factor"));
    const auto cutoff = evaluator.lookup("nph");
    if (!cutoff) script.location.fail("Specify nph=0 with MAKEPHONONTENSOR");
    static_cast<void>(checked_integer(*cutoff, 0, 0, script.location, "Native Floquet requires zero cutoff in MAKEPHONONTENSOR"));
  }
  const auto basis_hook = SIAM::setting(settings, "hook_basis");
  if (!basis_hook.empty()) evaluate_unit_basis_hook(basis_hook);
  if (layout.has_neutral_factors() && (layout.has_spin_kets() || layout.spin_up_only || layout.singly_occupied_orbital || base != symtype))
    script.location.fail("Phonon and Floquet factors require an unprojected fermionic seed without local spin kets or mirror parity");
  auto seed_hamiltonian = std::holds_alternative<WL::TensorOperator>(resolved) ? std::move(resolved)
      : WL::Value(orbitals.to_seed_operator(resolved, script.location));
  auto observables = prepare_observables(params.ops, orbitals, symtype, evaluator);
  return {layout, std::move(seed_hamiltonian), std::move(pairing), std::move(observables)};
}

namespace {

std::vector<Observable> prepare_observables(const std::string &requested, ModelOrbitals &orbitals, const std::string_view symtype,
                                             WL::Evaluator &evaluator) {
  std::istringstream input(requested);
  std::set<std::string> names;
  for (std::string name; input >> name;) names.insert(std::move(name));
  if (names.empty()) return {};

  std::vector<Observable> observables;
  const auto &layout = orbitals.layout;
  const auto base = SIAM::without_mirror(symtype);
  evaluator.bind("CHANNELS", WL::Exact(layout.channels));
  evaluator.bind("NRDOTS", WL::Exact(layout.impurities));
  evaluator.bind("SPINSU2", base == "QS" || base == "SPSU2" || base == "QSTZ");
  evaluator.bind("MIRROREDCHANNELS", !layout.mirror_positions.empty());
  evaluator.bind("HASSPINKET", layout.local_spin[0].has_value() && !layout.second_spin_ket);
  evaluator.bind("HASTWOSPINKETS", layout.second_spin_ket);
  if (layout.second_spin_ket) {
    evaluator.bind("SPINKET1", WL::Exact(WL::Exact(*layout.local_spin[0]) / 2));
    evaluator.bind("SPINKET2", WL::Exact(WL::Exact(*layout.local_spin[1]) / 2));
  }
  evaluator.bind("SPINKETTOTALSPIN", spin_ket_total_spin(symtype));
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
  for (const auto &[head, rank, global] : registrations) {
    const bool tz = head == tz_doublet;
    if (tz && !SIAM::has_orbital_projection(symtype)) continue;
    if (rank == TensorRank::orbital_triplet && symtype != "QST") continue;
    evaluator.add_builtin(
        head, [&names, &observables, &orbitals, &evaluator, symtype, rank = rank, global = global, tz](
                  const WL::Location &location, const WL::Arguments args) -> WL::Value {
          const bool indexed_doublet = args.size() == 3 && rank == TensorRank::doublet && !tz;
          if ((args.size() != 2 && !indexed_doublet) || !std::holds_alternative<std::string>(args[0]))
            location.fail("Expected an operator name and expression, with an optional sublattice index for a doublet");
          const auto &name = std::get<std::string>(args[0]);
          if (names.erase(name)) {
            if (tz) static_cast<void>(orbital(args[1], location));
            std::optional<int> index;
            if (indexed_doublet) {
              if (!std::holds_alternative<WL::Orbital>(args[1]) && !std::holds_alternative<WL::PureFunctionPtr>(args[1]))
                location.fail("A doublet sublattice index requires an orbital or callback");
              index = checked_integer(args[2], std::numeric_limits<int>::min(), std::numeric_limits<int>::max(), location,
                                      "Expected an integer sublattice index");
            }
            observables.push_back({name, rank, tensor_components(rank, args[1], location, orbitals, symtype, evaluator, index), global});
          }
          return WL::make_call("List", location, {});
        }, WL::Evaluator::BuiltinArguments::symbolic);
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
      if (names.erase(name)) {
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
    const bool raising = names.erase(plus);
    const bool lowering = names.erase(minus);
    if (raising || lowering) {
      auto op = orbitals.to_seed_operator(args[2], location);
      if (raising) observables.push_back({plus, TensorRank::triplet, std::vector<WL::Operator>{op}, false, 2});
      if (lowering) observables.push_back({minus, TensorRank::triplet, std::vector<WL::Operator>{adjoint(std::move(op))}, false, -2});
    }
    return WL::make_call("List", location, {});
  });
  evaluator.evaluate(WL::parse("<nrginit++ observables>", model_observables));
  constexpr auto local_operators = "modeloperators.m";
  if (!names.empty() && std::filesystem::exists(local_operators))
    evaluator.evaluate(WL::parse(local_operators, read_text(local_operators)));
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
  if (!names.empty()) throw std::invalid_argument("param: unsupported observable " + *names.begin());
  return observables;
}

} // namespace

} // namespace NRG::Initializer
