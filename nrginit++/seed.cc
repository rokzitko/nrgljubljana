#include "seed.hpp"

#include "common/flat_siam.hpp"
#include "diag.hpp"
#include "instantiate/seed_eigenvectors.hpp"
#include "spin-ket.hpp"
#include "su2_shell.hpp"

#include <unsupported/Eigen/KroneckerProduct>

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <ostream>
#include <set>
#include <span>
#include <sstream>
#include <stdexcept>
#include <type_traits>
#include <utility>

namespace NRG::Initializer {

bool BasisProjection::operator==(const BasisProjection &other) const {
  return Wolfram::same_operator(op, other.op);
}

std::vector<AbelianShell::Operator> fermion_components(const SeedLayout &layout, const std::string_view symtype, const std::size_t orbital,
                                                      const std::optional<int> sublattice_index) {
  using namespace AbelianShell;
  if (Tools::FlatSIAM::is_spinless_symmetry(symtype)) return {cdag(orbital, Spin::up)};
  if (perchannel(symtype) == 4)
    return {cdag(orbital, Spin::down), cdag(orbital, Spin::up), c(orbital, Spin::down), c(orbital, Spin::up)};

  std::vector<Operator> components{cdag(orbital, Spin::up), cdag(orbital, Spin::down)};
  if (Tools::FlatSIAM::has_orbital_projection(symtype)) {
    const auto charge = layout.orbital_charges.at(orbital);
    if (charge < -1 || charge > 1) throw std::invalid_argument("A fermion doublet requires an orbital charge in [-1, 1]");
    std::vector<Operator> projected(6);
    const auto first = 2 * (1 - charge);
    projected[first] = std::move(components[0]);
    projected[first + 1] = std::move(components[1]);
    return projected;
  }
  if (Tools::FlatSIAM::has_isospin(symtype)) {
    const auto sign = sublattice_index ? (*sublattice_index % 2 == 0 ? 1.0 : -1.0) : layout.isospin_signs.at(orbital);
    components.push_back(sign * c(orbital, Spin::down));
    components.push_back(-sign * c(orbital, Spin::up));
  }
  return components;
}

AbelianShell::Operator qst_orbital_moment(const bool raising) {
  auto spec = SU2Shell::Orbital::spec(true);
  auto &orbital = spec.groups[1];
  return std::move(raising ? orbital.raise : orbital.z);
}

AbelianShell::Operator qj_creation(const SeedLayout &layout, const int two_j, const int two_m) {
  using namespace AbelianShell;
  Operator op;
  for (const auto ch : range0(layout.channels)) {
    const auto two_ml = 2 * SU2Shell::Orbital::tz.at(ch);
    for (const auto spin : both_spins) {
      const auto two_ms = spin == Spin::up ? 1 : -1;
      const auto cg = SU2Shell::clebsch_gordan(2, two_ml, 1, two_ms, two_j, two_m);
      if (cg != 0.0) op = std::move(op) + cg * cdag(layout.wilson_orbital(ch, layout.ninit), spin);
    }
  }
  return op;
}

namespace {

namespace fs = std::filesystem;
namespace WL = Wolfram;

constexpr double symmetry_tolerance = 1e-12;

using Sector = Invar;
using Matrix = Matrix_traits<double>;
using Complex = AbelianShell::cmpl;
using Index = ::Eigen::Index;

int mod4(const int value) { return ((value % 4) + 4) % 4; }

template <scalar S>
struct Subspace {
  std::vector<Index> basis_states;
  std::vector<double> energies;
  Matrix_traits<S> eigenvectors;
  Matrix_traits<S> retained{}; // templates with BASISRULE: rows span the retained states in basis_states (empty: all)
};

template <scalar S>
using Subspaces = std::map<Sector, Subspace<S>>;

Sector multiplet_sector(const SU2Shell::Shell &shell, const int q, const SU2Shell::Qn &twoj, const std::string_view symtype) {
  if (symtype == "QST") return Sector(q, twoj[0] + 1, twoj[1] / 2);
  const auto base = Tools::FlatSIAM::without_mirror(symtype);
  const bool orbital_projection = Tools::FlatSIAM::has_orbital_projection(symtype);
  const bool charge = base == "QS" || base == "QSZ" || symtype == "QJ" || orbital_projection;
  const bool has_parity_factor = shell.kind(shell.factors() - 1) == SU2Shell::Kind::Z2;
  const auto spin_factor = shell.factors() - (has_parity_factor || orbital_projection ? 2 : 1);
  std::array<int, 3> labels{};
  std::size_t count = 0;
  if (charge) labels.at(count++) = q;
  for (const auto factor : range0(shell.factors())) {
    const auto kind = shell.kind(factor);
    // Spin projections and SU(2) labels are offset by one in data.
    const bool offset = kind == SU2Shell::Kind::SU2 || (kind == SU2Shell::Kind::U1 && factor == spin_factor);
    labels.at(count++) = twoj[factor] + (offset ? 1 : 0);
  }
  if (base != symtype && !has_parity_factor) labels.at(count++) = 1; // One-channel SPU1LR.
  return count == 3 ? Sector(labels[0], labels[1], labels[2])
       : count == 2 ? Sector(labels[0], labels[1])
                    : Sector(labels[0]);
}

template <typename Bath>
struct TensorSeed {
  const Bath &bath;
  std::array<int, 2> two_j;
  Matrix highest_weights; // Empty when the full product basis represents the sectors directly.
  std::vector<Sector> sectors;
  std::array<Index, 2> oscillator_dimensions{};
  std::vector<bool> retained{};

  Index local_dimension(const std::size_t factor) const {
    return oscillator_dimensions[factor] ? oscillator_dimensions[factor] : two_j[factor] + 1;
  }
  Index local_size() const { return local_dimension(0) * local_dimension(1); }
};

template <typename Shell> inline constexpr bool is_tensor_seed = false;
template <typename Bath> inline constexpr bool is_tensor_seed<TensorSeed<Bath>> = true;

TensorSeed<SU2Shell::Shell> couple_spin_kets(const SU2Shell::Shell &bath, const SeedLayout &layout, const std::string_view symtype) {
  TensorSeed<SU2Shell::Shell> seed{bath, {layout.local_spin[0].value_or(0), layout.local_spin[1].value_or(0)}, {}, {}};
  if (layout.phonon_tensor) seed.oscillator_dimensions[1] = *layout.phonon_cutoffs[0] + 1;
  const auto [spin, orbital] = seed.two_j;
  const bool couple_orbital = symtype == "QST";
  const auto size = static_cast<Index>(bath.size()) * seed.local_size();
  std::vector<::Eigen::VectorXd> states;
  Index full_size = 0;
  for (const auto &multiplet : bath.multiplets()) {
    const auto [bath_spin, bath_orbital, unused] = multiplet.twoj;
    for (const auto s : range0(std::min(spin, bath_spin) + 1)) {
      const auto total_spin = std::abs(spin - bath_spin) + 2 * s;
      const auto orbitals = couple_orbital ? std::min(orbital, bath_orbital) + 1 : seed.local_dimension(1);
      for (const auto t : range0(orbitals)) {
        const auto total_orbital = std::abs(orbital - bath_orbital) + 2 * t;
        auto &state = states.emplace_back(::Eigen::VectorXd::Zero(size));
        for (const auto &projection : multiplet.m) {
          const auto ms = total_spin - projection[0];
          const auto mt = total_orbital - projection[1];
          if (std::abs(ms) > spin || (couple_orbital && std::abs(mt) > orbital)) continue;
          const auto spin_cg = SU2Shell::clebsch_gordan(bath_spin, projection[0], spin, ms, total_spin, total_spin);
          const auto orbital_cg = couple_orbital
              ? SU2Shell::clebsch_gordan(bath_orbital, projection[1], orbital, mt, total_orbital, total_orbital) : 1.0;
          const auto local_index = couple_orbital ? (orbital - mt) / 2 : t;
          const auto row = multiplet.index(projection) * seed.local_size() + (spin - ms) / 2 * seed.local_dimension(1) + local_index;
          state[row] = spin_cg * orbital_cg;
        }
        auto twoj = multiplet.twoj;
        twoj[0] = total_spin;
        if (couple_orbital) twoj[1] = total_orbital;
        seed.sectors.push_back(multiplet_sector(bath, multiplet.q, twoj, symtype));
        full_size += (total_spin + 1) * (couple_orbital ? total_orbital + 1 : 1);
      }
    }
  }
  if (full_size != size) throw std::logic_error("The coupled seed has an incomplete basis");
  seed.highest_weights.resize(size, states.size());
  for (const auto i : range0(states.size())) seed.highest_weights.col(i) = std::move(states[i]);
  return seed;
}

template <scalar S, typename Bath>
Subspaces<S> make_subspaces(const TensorSeed<Bath> &seed, const std::string_view, const SeedLayout &) {
  Subspaces<S> subspaces;
  for (const auto i : range0(seed.sectors.size()))
    if (seed.retained.empty() || seed.retained[i]) subspaces[seed.sectors[i]].basis_states.push_back(static_cast<Index>(i));
  return subspaces;
}

SU2Shell::Spec channel_spec(const SeedLayout &layout, const std::string_view symtype) {
  const bool isospin = Tools::FlatSIAM::has_isospin(symtype);
  SU2Shell::Spec spec;
  spec.exact_occupation = !isospin;
  if (isospin) {
    spec.groups.resize(layout.channels);
    spec.sectors.resize(layout.channels);
  } else {
    spec.abelian.resize(layout.channels);
  }
  AbelianShell::Operator twosz;
  for (const auto i : range0(layout.orbital_count())) {
    const auto channel = layout.orbital_channels.at(i);
    const auto spin = AbelianShell::spinz(i);
    if (isospin) {
      auto &group = spec.groups[channel];
      group.raise = std::move(group.raise) + layout.isospin_signs.at(i) * AbelianShell::isospinplus(i);
      group.z = std::move(group.z) + AbelianShell::isospinz(i);
      spec.sectors[channel] = std::move(spec.sectors[channel]) + spin;
    } else {
      spec.abelian[channel] = std::move(spec.abelian[channel]) + AbelianShell::charge(i);
    }
    twosz = std::move(twosz) + 2.0 * spin;
  }
  if (symtype != "DBLSU2") spec.abelian.push_back(std::move(twosz));
  return spec;
}

SU2Shell::Spec seed_spec(const SeedLayout &layout, const std::string_view symtype) {
  if (symtype == "QST") return SU2Shell::Orbital::spec(true);
  if (symtype == "QJ") return SU2Shell::QJ::spec();
  if (Tools::FlatSIAM::has_channel_symmetries(symtype)) return channel_spec(layout, symtype);
  const auto orbitals = layout.orbital_count();
  const auto base = Tools::FlatSIAM::without_mirror(symtype);
  SU2Shell::Spec spec;
  if (Tools::FlatSIAM::has_isospin(symtype)) {
    if (base == "SU2") spec = SU2Shell::ISO::spec_isospin(orbitals, 0);
    else if (base == "ISOSZ") spec = SU2Shell::ISO::spec_sz(orbitals, 0);
    else spec = SU2Shell::ISO::spec(orbitals, 0, false);
    auto &raise = spec.groups.front().raise;
    raise.clear();
    std::vector<double> signs(orbitals);
    for (const auto i : range0(orbitals)) signs[layout.basis_orbital(i)] = layout.isospin_signs.at(i);
    for (const auto i : range0(orbitals)) {
      if (!layout.mirror_positions.empty() && signs[orbitals - 1 - i] != (base == "ISO2" ? -signs[i] : signs[i]))
        throw std::invalid_argument("nnop phases do not respect the isospin reflection for symtype=" + std::string(symtype));
      raise = std::move(raise) + signs[i] * AbelianShell::isospinplus(i);
    }
  } else if (base == "QSZ" || base == "SPU1" || base == "QSZTZ") {
    AbelianShell::Operator twosz;
    for (const auto i : range0(orbitals)) twosz = std::move(twosz) + 2.0 * AbelianShell::spinz(i);
    spec.abelian.push_back(std::move(twosz));
    spec.charge = base != "SPU1";
  } else {
    spec = SU2Shell::spin_spec(orbitals, base == "QS" || base == "QSTZ");
  }
  if (Tools::FlatSIAM::has_orbital_projection(symtype)) {
    AbelianShell::Operator tz;
    for (const auto i : range0(orbitals))
      tz = std::move(tz) + static_cast<double>(layout.orbital_charges.at(i)) * AbelianShell::number(i);
    spec.abelian.push_back(std::move(tz));
  }
  spec.mirror = !layout.mirror_positions.empty();
  if (spec.mirror && base == "ISO2") spec.mirror_ladder = 0;
  return spec;
}

template <scalar S = double>
Subspaces<S> make_subspaces(const SU2Shell::Shell &shell, const std::string_view symtype, const SeedLayout &layout) {
  Subspaces<S> subspaces;
  const auto single = layout.singly_occupied_orbital;
  for (const auto &multiplet : shell.multiplets()) {
    // Both the exact occupation and the odd parity sector identify a singly occupied spinful orbital.
    if (single && multiplet.occ.at(*single) != 1) continue;
    auto charge = multiplet.q;
    if (layout.spin_up_only) {
      charge += static_cast<int>(layout.orbital_count());
      if (multiplet.twoj[0] != charge) continue;
    }
    const auto sector = multiplet_sector(shell, charge, multiplet.twoj, symtype);
    subspaces[sector].basis_states.push_back(static_cast<Index>(multiplet.offset));
  }
  return subspaces;
}

Sector abelian_sector(const AbelianShell::Shell &shell, const std::size_t i, const std::string_view symtype, const SeedLayout &layout) {
  // Seed charges are occupation counts. The solver adds a shifted charge for each new Wilson site.
  if (symtype == "SL") return Sector(shell.electrons(i));
  if (symtype == "SL3") {
    std::array<int, 3> charges{};
    for (const auto orbital : range0(layout.orbital_count()))
      charges.at(layout.orbital_channels.at(orbital)) += shell.electrons(i, orbital);
    return Sector(charges[0], charges[1], charges[2]);
  }
  return shell.qn(i);
}

Sector shift_spin_projection(const Sector &sector, const std::string_view symtype, const int delta) {
  const auto base = Tools::FlatSIAM::without_mirror(symtype);
  std::size_t spin;
  if (base == "SPU1" || symtype == "SPZ4") spin = 0;
  else if (base == "QSZ" || base == "ISOSZ" || symtype == "QSZ4") spin = 1;
  else if (symtype == "DBLQSZ" || symtype == "DBLISOSZ") spin = 2;
  else return sector;

  std::array<int, 3> labels{};
  for (const auto i : range0(sector.size())) labels[i] = sector.getqn(i);
  labels[spin] += delta;
  if (Tools::FlatSIAM::has_spin_modulo_four(symtype)) labels[spin] = mod4(labels[spin]);
  return sector.size() == 3 ? Sector(labels[0], labels[1], labels[2])
       : sector.size() == 2 ? Sector(labels[0], labels[1])
                            : Sector(labels[0]);
}

template <scalar S>
Subspaces<S> make_subspaces(const AbelianShell::Shell &shell, const std::string_view symtype, const SeedLayout &layout) {
  Subspaces<S> subspaces;
  const auto single = layout.singly_occupied_orbital;
  // Spin-projection sectors are offset by one in the seed.
  for (const auto i : range1(shell.size())) {
    if (single && shell.electrons(i, *single) != 1) continue;
    subspaces[shift_spin_projection(abelian_sector(shell, i, symtype, layout), symtype, 1)].basis_states.push_back(static_cast<Index>(i - 1));
  }
  return subspaces;
}

template <typename Bath>
TensorSeed<Bath> product_tensor_kets(const Bath &bath, const SeedLayout &layout, const std::string_view symtype) {
  TensorSeed<Bath> seed{bath, {layout.local_spin[0].value_or(0), layout.local_spin[1].value_or(0)}, {}, {}};
  if (layout.phonon_tensor)
    seed.oscillator_dimensions[1] = *layout.phonon_cutoffs[0] + 1;
  else if (layout.has_phonons())
    for (const auto i : range0(layout.phonon_cutoffs.size())) seed.oscillator_dimensions[i] = layout.phonon_cutoffs[i].value_or(0) + 1;
  if (layout.floquet_cutoff) seed.oscillator_dimensions[1] = 2 * *layout.floquet_cutoff + 1;
  if (layout.charge_cutoff) seed.oscillator_dimensions[0] = 2 * *layout.charge_cutoff + 1;
  const auto local_size = seed.local_size();
  constexpr bool reduced_bath = std::is_same_v<Bath, SU2Shell::Shell>;
  if constexpr (reduced_bath)
    seed.highest_weights = Matrix::Zero(bath.size() * local_size, bath.multiplets().size() * local_size);
  const auto append = [&](const Index bath_index, const Sector &sector) {
    for (const auto local : range0(local_size)) {
      if constexpr (reduced_bath)
        seed.highest_weights(bath_index * local_size + local, seed.sectors.size()) = 1;
      if (!layout.has_spin_kets() || layout.spectator_spin) {
        seed.sectors.push_back(sector);
        continue;
      }
      const auto spin_index = static_cast<int>(local / seed.local_dimension(1));
      auto two_m = seed.two_j[0] - 2 * spin_index;
      if (layout.second_spin_ket) {
        const auto second_index = static_cast<int>(local) % (seed.two_j[1] + 1);
        two_m += seed.two_j[1] - 2 * second_index;
      }
      seed.sectors.push_back(shift_spin_projection(sector, symtype, two_m));
    }
  };
  if constexpr (reduced_bath) {
    for (const auto &multiplet : bath.multiplets())
      append(multiplet.offset, multiplet_sector(bath, multiplet.q, multiplet.twoj, symtype));
  } else {
    for (const auto i : range1(bath.size()))
      append(i - 1, shift_spin_projection(abelian_sector(bath, i, symtype, layout), symtype, 1));
  }
  return seed;
}

template <scalar S>
Matrix_traits<S> project(const Matrix_traits<S> &op, const Subspace<S> &bra, const Subspace<S> &ket) {
  Matrix_traits<S> result(bra.basis_states.size(), ket.basis_states.size());
  for (std::size_t row = 0; row < bra.basis_states.size(); ++row)
    for (std::size_t col = 0; col < ket.basis_states.size(); ++col)
      result(row, col) = op(bra.basis_states[row], ket.basis_states[col]);
  return result;
}

// A block in the retained states of a template sector (unchanged without BASISRULE).
template <scalar S>
Matrix_traits<S> restrict_to_retained(const Matrix_traits<S> &block, const Subspace<S> &bra, const Subspace<S> &ket) {
  Matrix_traits<S> result = block;
  if (bra.retained.size() != 0) result = (bra.retained * result).eval();
  if (ket.retained.size() != 0) result = (result * ket.retained.adjoint()).eval();
  return result;
}

template <scalar S>
S matrix_value(const Complex value) {
  if constexpr (is_complex<S>::value) return value;
  else return value.real();
}

template <scalar S>
Matrix_traits<S> in_basis(const AbelianShell::Operator &op, const SU2Shell::Shell &shell) {
  const auto real = shell.in_basis(op);
  if constexpr (is_complex<S>::value) {
    // The multiplet basis is real, so transform the two components independently.
    const auto imag = shell.in_basis(Complex(0.0, -1.0) * op);
    return real.template cast<S>() + Complex(0.0, 1.0) * imag.template cast<S>();
  } else {
    return real;
  }
}

template <scalar S>
Matrix_traits<S> in_basis(const AbelianShell::Operator &op, const AbelianShell::Shell &shell) {
  Matrix_traits<S> result(shell.size(), shell.size());
  for (const auto row : range1(shell.size()))
    for (const auto col : range1(shell.size()))
      result(row - 1, col - 1) = matrix_value<S>(shell.me(row, op, col));
  return result;
}

template <scalar S, typename Bath>
Matrix_traits<S> project_highest_weights(const Matrix_traits<S> &op, const TensorSeed<Bath> &seed) {
  if (seed.highest_weights.size() == 0) return op;
  const auto basis = seed.highest_weights.template cast<S>();
  return basis.transpose() * op * basis;
}

template <scalar S, typename Bath>
Matrix_traits<S> in_basis(const AbelianShell::Operator &op, const TensorSeed<Bath> &seed) {
  const auto identity = Matrix_traits<S>::Identity(seed.local_size(), seed.local_size());
  const Matrix_traits<S> uncoupled = ::Eigen::kroneckerProduct(in_basis<S>(op, seed.bath), identity);
  return project_highest_weights<S>(uncoupled, seed);
}

template <scalar S, typename Shell>
Matrix_traits<S> in_basis(const AbelianShell::Operator &op, const Shell &shell, const SeedLayout &layout) {
  if (layout.mirror_positions.empty()) return in_basis<S>(op, shell);
  // Relabel each mode before taking matrix elements, retaining the order of factors.
  auto relabelled = op;
  for (auto &term : relabelled)
    for (auto &fermion : term.ops) fermion.mode = 2 * layout.basis_orbital(fermion.mode / 2) + fermion.mode % 2;
  return in_basis<S>(relabelled, shell);
}

// Generators, unlike operators from the model, already use seed orbital order.
template <typename Bath>
Matrix_traits<Complex> in_uncoupled_basis(const WL::TensorOperator &op, const TensorSeed<Bath> &seed, const SeedLayout &layout = SeedLayout{0}) {
  const auto size = static_cast<Index>(seed.bath.size()) * seed.local_size();
  Matrix_traits<Complex> result = Matrix_traits<Complex>::Zero(size, size);
  for (const auto &term : op) {
    auto factors = term.local;
    for (const auto i : range0(factors.size())) {
      const auto dimension = seed.local_dimension(i);
      if (term.spaces[i] != WL::LocalSpace::unspecified &&
          (term.spaces[i] == WL::LocalSpace::oscillator) != (seed.oscillator_dimensions[i] != 0))
        throw std::invalid_argument("Local operator acts on the wrong tensor coordinate");
      if (factors[i].size() == 0) factors[i] = ::Eigen::MatrixXcd::Identity(dimension, dimension);
      if (factors[i].rows() != dimension || factors[i].cols() != dimension)
        throw std::invalid_argument("Local tensor operator dimensions do not match the seed basis");
    }
    const auto local = ::Eigen::kroneckerProduct(factors[0], factors[1]).eval();
    result += ::Eigen::kroneckerProduct(in_basis<Complex>(term.fermions, seed.bath, layout), local);
  }
  return result;
}

template <typename Bath>
void select_matching_parity(TensorSeed<Bath> &seed, const std::string_view symtype, const SeedLayout &layout) {
  const auto orbital = *layout.parity_matched_orbital;
  using namespace AbelianShell;
  const auto odd = number(orbital) + (-2.0) * product(number(orbital, Spin::up), number(orbital, Spin::down));
  const auto even = unity() + (-1.0) * odd;
  ::Eigen::Matrix2cd p_even, p_odd;
  p_even << 1, 0, 0, 0;
  p_odd << 0, 0, 0, 1;
  const Matrix raw = in_uncoupled_basis(
      WL::TensorOperator{{even, {::Eigen::MatrixXcd{}, p_even}}, {odd, {::Eigen::MatrixXcd{}, p_odd}}}, seed, layout).real();
  const auto projector = project_highest_weights<double>(raw, seed);
  const auto retain = [&](const Index i, const double eigenvalue) {
    if (std::abs(eigenvalue) > symmetry_tolerance && std::abs(eigenvalue - 1.0) > symmetry_tolerance)
      throw std::invalid_argument("Parity matching does not define a projector within the seed sectors");
    seed.retained[i] = eigenvalue > 0.5;
  };
  if (projector.isDiagonal(symmetry_tolerance)) {
    seed.retained.resize(seed.sectors.size());
    for (const auto i : range0(projector.rows())) retain(i, projector(i, i));
    return;
  }
  for (const auto i : range0(projector.rows()))
    for (const auto j : range0(i))
      if (seed.sectors[i] != seed.sectors[j] && std::abs(projector(i, j)) > symmetry_tolerance)
        throw std::invalid_argument("Parity matching mixes distinct seed sectors");
  if (seed.highest_weights.size() == 0) seed.highest_weights = Matrix::Identity(raw.rows(), raw.cols());
  // Keep the entire adapted basis so Hamiltonian validation can check transitions out of the selected space.
  auto selected = seed.highest_weights;
  const auto subspaces = make_subspaces<double>(seed, symtype, layout);
  seed.retained.resize(seed.sectors.size());
  for (const auto &[sector, space] : subspaces) {
    const auto &indices = space.basis_states;
    auto block = project(projector, space, space);
    const auto diagonalized = diagonalise_dsyev(block);
    for (const auto i : range0(indices.size())) {
      const auto col = indices[i];
      retain(col, diagonalized.val[i]);
      selected.col(col).setZero();
      for (const auto j : range0(indices.size()))
        selected.col(col) += diagonalized.vec(i, j) * seed.highest_weights.col(indices[j]);
    }
  }
  seed.highest_weights = std::move(selected);
}

template <scalar S>
Matrix_traits<S> rotate(const Matrix_traits<S> &projected, const Subspace<S> &bra, const Subspace<S> &ket) {
  return bra.eigenvectors * projected * ket.eigenvectors.adjoint();
}

template <typename M>
void write_matrix(std::ostream &out, const M &matrix) {
  if (!matrix.allFinite()) throw std::runtime_error("Seed operator has nonfinite matrix elements");
  for (Index row = 0; row < matrix.rows(); ++row) {
    for (Index col = 0; col < matrix.cols(); ++col) {
      if (col != 0) out << ' ';
      out << matrix(row, col);
    }
    out << '\n';
  }
}

template <typename M>
void validate_symmetry(const M &normalized, const SU2Shell::Shell &shell, const std::string_view symtype, const SeedLayout &,
                       const SU2Shell::Spec &spec, const std::string_view subject = "H", const bool su2_only = false) {
  const auto base = Tools::FlatSIAM::without_mirror(symtype);
  const auto quantity = base == "QS" ? "charge and SU(2) spin"
      : base == "QSZ" ? "charge and spin projection"
      : base == "QSTZ" ? "charge, SU(2) spin and orbital projection"
      : base == "QSZTZ" ? "charge, spin projection and orbital projection"
      : base == "QST" ? "charge, SU(2) spin and SU(2) orbital momentum"
      : base == "QJ" ? "charge and total angular momentum"
      : base == "SPSU2" ? "SU(2) spin"
      : base == "SPU1" ? "spin projection"
      : base == "ISOSZ" ? "isospin and spin projection"
      : base == "SU2" ? "isospin"
      : base == "DBLSU2" ? "the isospin of each channel"
      : base == "DBLISOSZ" ? "the isospin of each channel and spin projection"
      : base == "DBLQSZ" ? "the charge of each channel and spin projection"
                        : "isospin and SU(2) spin";
  const bool orbital_projection = Tools::FlatSIAM::has_orbital_projection(symtype);
  const auto error = std::string(subject) + " does not conserve " + (su2_only ? "the SU(2) quantum numbers" : quantity)
                   + " for symtype=" + std::string(symtype);
  const auto check = [&](const AbelianShell::Operator &op) {
    const auto generator = in_basis<typename M::Scalar>(op, shell);
    if ((normalized * generator - generator * normalized).cwiseAbs().maxCoeff() > symmetry_tolerance)
      throw std::invalid_argument(error);
  };
  for (const auto &group : spec.groups) {
    check(group.z);
    check(group.raise);
  }
  if (su2_only) return;
  const auto abelian = std::span(spec.abelian);
  for (const auto &op : orbital_projection ? abelian.first(abelian.size() - 1) : abelian) check(op);
  if (spec.charge) {
    AbelianShell::Operator total_charge;
    for (const auto site : range0(shell.channels())) total_charge = std::move(total_charge) + AbelianShell::charge(site);
    check(total_charge);
  }
  if (spec.mirror || orbital_projection) {
    // Compare the final sector label between highest weights. For Tz this keeps
    // the tolerance on H independent of the magnitudes of the orbital charges.
    const auto index = shell.factors() - 1;
    for (const auto &bra : shell.multiplets())
      for (const auto &ket : shell.multiplets())
        if (bra.twoj[index] != ket.twoj[index] && std::abs(normalized(bra.offset, ket.offset)) > symmetry_tolerance)
          throw std::invalid_argument(spec.mirror ? std::string(subject) + " does not conserve mirror parity for symtype=" + std::string(symtype) : error);
  }
}

template <typename M>
void validate_symmetry(const M &normalized, const AbelianShell::Shell &shell, const std::string_view symtype, const SeedLayout &layout,
                       const std::string_view subject = "H") {
  auto quantity = "the quantum numbers";
  switch (shell.kind()) {
    case AbelianShell::Kind::NONE: return;
    case AbelianShell::Kind::QSZ: quantity = "charge and spin projection"; break;
    case AbelianShell::Kind::SPU1: quantity = "spin projection"; break;
    case AbelianShell::Kind::U1: quantity = "charge"; break;
    case AbelianShell::Kind::SL: quantity = symtype == "SL3" ? "the charge of each channel" : "charge"; break;
    case AbelianShell::Kind::P: quantity = "fermion parity"; break;
    case AbelianShell::Kind::PP: quantity = "the parity of each channel"; break;
    default: break;
  }
  std::vector<Sector> sectors;
  sectors.reserve(shell.size());
  for (const auto i : range1(shell.size())) sectors.push_back(abelian_sector(shell, i, symtype, layout));
  for (const auto row : range0(shell.size()))
    for (const auto col : range0(shell.size()))
      if (sectors[row] != sectors[col] && std::abs(normalized(row, col)) > symmetry_tolerance)
        throw std::invalid_argument(std::string(subject) + " does not conserve " + quantity + " for symtype=" + std::string(symtype));
}

// A uniform real energy origin must not set the tolerance for conservation or Hermiticity.
template <typename M>
M centered(const M &matrix) {
  M result = matrix;
  const auto diagonal = matrix.diagonal().real();
  result.diagonal().array() -= std::midpoint(diagonal.minCoeff(), diagonal.maxCoeff());
  return result;
}

// Remove explicit identity terms before adding any matrix elements in floating-point arithmetic.
template <scalar S>
Complex extract_scalar(WL::Operator &op) {
  Complex offset{};
  std::erase_if(op, [&](const auto &term) {
    if (!term.ops.empty()) return false;
    if (!std::isfinite(term.coef.real()) || !std::isfinite(term.coef.imag()))
      throw std::invalid_argument("H must have finite coefficients");
    if constexpr (!is_complex<S>::value)
      if (term.coef.imag() != 0.0) throw std::invalid_argument("H with imaginary coefficients requires options=COMPLEX");
    offset += term.coef;
    return true;
  });
  if (!std::isfinite(offset.real()) || !std::isfinite(offset.imag()))
    throw std::invalid_argument("H identity contribution must be finite");
  return offset;
}

template <typename Bath>
Complex extract_scalar(WL::TensorOperator &op, const TensorSeed<Bath> &seed) {
  Complex offset{};
  for (auto &term : op) {
    Complex local_scalar = 1.0;
    bool identity = true;
    for (const auto i : range0(term.local.size())) {
      const auto &factor = term.local[i];
      // Leave malformed factors in place so in_uncoupled_basis diagnoses them.
      if (term.spaces[i] != WL::LocalSpace::unspecified &&
          (term.spaces[i] == WL::LocalSpace::oscillator) != (seed.oscillator_dimensions[i] != 0)) {
        identity = false;
        break;
      }
      if (factor.size() == 0) continue;
      const auto dimension = seed.local_dimension(i);
      if (factor.rows() != dimension || factor.cols() != dimension || !factor.allFinite() ||
          !factor.isDiagonal(0.0) || !(factor.diagonal().array() == factor(0, 0)).all()) {
        identity = false;
        break;
      }
      local_scalar *= factor(0, 0);
    }
    if (identity) offset += local_scalar * extract_scalar<Complex>(term.fermions);
  }
  if (!std::isfinite(offset.real()) || !std::isfinite(offset.imag()))
    throw std::invalid_argument("H identity contribution must be finite");
  return offset;
}

template <scalar S, typename Shell>
double extract_energy_offset(WL::Value &value, const Shell &shell) {
  Complex offset{};
  if constexpr (is_tensor_seed<Shell>) {
    if (auto *op = std::get_if<WL::TensorOperator>(&value)) offset = extract_scalar(*op, shell);
    else offset = extract_scalar<Complex>(std::get<WL::Operator>(value));
  } else {
    offset = extract_scalar<S>(std::get<WL::Operator>(value));
  }
  // Keep the imaginary part in H so Hermiticity is checked on the complete
  // operator, including cancellations with fermionic or local terms.
  if (offset.imag() != 0.0) {
    const WL::Operator imaginary{{Complex(0.0, offset.imag()), {}}};
    if (auto *op = std::get_if<WL::Operator>(&value)) *op = std::move(*op) + imaginary;
    else std::get<WL::TensorOperator>(value).push_back({imaginary, {}});
  }
  return offset.real();
}

template <scalar S = double, typename Shell, typename... Generators>
Matrix_traits<S> represent_hamiltonian(const AbelianShell::Operator &op, const Shell &shell, const std::string_view symtype,
                                       const SeedLayout &layout, const Generators &...generators) {
  for (const auto &term : op) {
    if (!std::isfinite(term.coef.real()) || !std::isfinite(term.coef.imag())) throw std::invalid_argument("H must have finite coefficients");
    if constexpr (!is_complex<S>::value)
      if (term.coef.imag() != 0.0) throw std::invalid_argument("H with imaginary coefficients requires options=COMPLEX");
  }

  auto represented = in_basis<S>(op, shell, layout);
  if (!represented.allFinite()) throw std::invalid_argument("H has nonfinite matrix elements");
  const auto variation = centered(represented);
  const auto magnitude = variation.cwiseAbs().maxCoeff();
  if (!std::isfinite(magnitude)) throw std::invalid_argument("H has nonfinite matrix variation");
  if (magnitude == 0.0) return represented;
  const Matrix_traits<S> normalized = variation.unaryExpr([magnitude](const S value) { return value / magnitude; });
  if ((normalized - normalized.adjoint()).cwiseAbs().maxCoeff() > symmetry_tolerance)
    throw std::invalid_argument("H is not Hermitian");
  validate_symmetry(normalized, shell, symtype, layout, generators...);
  return represented;
}

template <scalar S, typename Bath>
Matrix_traits<S> project_tensor_operator(const Matrix_traits<Complex> &uncoupled, const TensorSeed<Bath> &seed, const std::string_view name) {
  if constexpr (is_complex<S>::value) {
    return project_highest_weights<S>(uncoupled, seed);
  } else {
    // Imaginary components of local spin operators can yield a real product.
    if (uncoupled.imag().cwiseAbs().maxCoeff() != 0.0)
      throw std::invalid_argument(std::string(name) + " with imaginary matrix elements requires options=COMPLEX");
    return project_highest_weights<S>(uncoupled.real(), seed);
  }
}

template <typename Bath>
void validate_tensor_generators(const Matrix_traits<Complex> &normalized, const TensorSeed<Bath> &seed, const SU2Shell::Spec &spec,
                                const std::string_view symtype, const SeedLayout &layout, const std::string_view subject) {
  const auto check = [&](const WL::TensorOperator &op) {
    const auto generator = in_uncoupled_basis(op, seed);
    if ((normalized * generator - generator * normalized).cwiseAbs().maxCoeff() > symmetry_tolerance)
      throw std::invalid_argument(std::string(subject) + " does not conserve the coupled quantum numbers for symtype=" + std::string(symtype));
  };
  for (const auto g : range0(spec.groups.size())) {
    const auto &group = spec.groups[g];
    if (layout.has_spin_kets() && spin_ket_total_spin(symtype) && !layout.spectator_spin) {
      WL::TensorTerm local{AbelianShell::unity(), {}};
      local.local[g] = spin_matrix(seed.two_j[g], SpinComponent::z);
      check({{group.z, {}}, local});
      local.local[g] = spin_matrix(seed.two_j[g], SpinComponent::raising);
      check({{group.raise, {}}, std::move(local)});
    } else {
      // Isospin acts on the bath only.
      check({{group.z, {}}});
      check({{group.raise, {}}});
    }
  }
}

template <scalar S, typename Bath>
Matrix_traits<S> represent_tensor_hamiltonian(const WL::Value &value, const TensorSeed<Bath> &seed, const SU2Shell::Spec &spec,
                                             const std::string_view symtype, const SeedLayout &layout, const std::string_view subject = "H",
                                             const bool hermitian = true) {
  const auto represented = in_uncoupled_basis(WL::as_tensor_operator(value, {}), seed, layout);
  if (!represented.allFinite()) throw std::invalid_argument(std::string(subject) + " has nonfinite matrix elements");
  const auto variation = centered(represented);
  const auto magnitude = variation.cwiseAbs().maxCoeff();
  if (!std::isfinite(magnitude)) throw std::invalid_argument(std::string(subject) + " has nonfinite matrix variation");
  if (magnitude != 0.0) {
    const Matrix_traits<Complex> normalized = variation.unaryExpr([magnitude](const Complex z) { return z / magnitude; });
    if (hermitian && (normalized - normalized.adjoint()).cwiseAbs().maxCoeff() > symmetry_tolerance)
      throw std::invalid_argument(std::string(subject) + " is not Hermitian");
    validate_tensor_generators(normalized, seed, spec, symtype, layout, subject);
    // After verifying SU(2) conservation, the highest weights suffice to check the other labels.
    const auto projected = project_highest_weights<Complex>(normalized, seed);
    for (const auto i : range0(seed.sectors.size()))
      for (const auto j : range0(seed.sectors.size())) {
        if (j == i) continue;
        const auto &bra = seed.sectors[i];
        const auto &ket = seed.sectors[j];
        if (std::abs(projected(i, j)) <= symmetry_tolerance) continue;
        if (!seed.retained.empty() && seed.retained[i] != seed.retained[j])
          throw std::invalid_argument(std::string(subject) + " changes the matched local parity");
        if (bra == ket) continue;
        const auto last = bra.size() - 1;
        if (symtype.ends_with("LR") && bra.getqn(last) != ket.getqn(last))
          throw std::invalid_argument(std::string(subject) + " does not conserve mirror parity for symtype=" + std::string(symtype));
        throw std::invalid_argument(std::string(subject) + " does not conserve the coupled quantum numbers for symtype=" + std::string(symtype));
      }
  }
  return project_tensor_operator<S>(represented, seed, subject);
}

template <typename WriteElement>
void write_recipe(std::ostream &out, const Index rows, const Index cols, WriteElement write_element) {
  out << '{';
  for (Index row = 0; row < rows; ++row) {
    if (row != 0) out << ", ";
    out << '{';
    for (Index col = 0; col < cols; ++col) {
      if (col != 0) out << ", ";
      write_element(row, col);
    }
    out << '}';
  }
  out << '}';
}

// A number in a template recipe: Complex[re, im] for a complex one.
std::string complex_literal(const Complex value) {
  std::ostringstream out;
  out << std::setprecision(std::numeric_limits<double>::max_digits10);
  if (value.imag() == 0.0) out << value.real();
  else out << "Complex[" << value.real() << ", " << value.imag() << ']';
  return std::move(out).str();
}

std::ofstream open_template_output(const fs::path &file) {
  std::ofstream out;
  out.exceptions(std::ios::failbit | std::ios::badbit);
  out.open(file);
  out << std::setprecision(std::numeric_limits<double>::max_digits10);
  return out;
}

int spin_label(const Sector &sector, const std::string_view symtype) {
  const bool middle = symtype.ends_with("LR") || symtype == "QST" || Tools::FlatSIAM::has_orbital_projection(symtype);
  return sector.getqn(sector.size() - (middle ? 2 : 1));
}

struct TensorCoupling {
  std::size_t component = 0;
  std::optional<std::size_t> isospin_factor{};
};

std::optional<TensorCoupling> tensor_coupling(const TensorRank rank, const Sector &bra, const Sector &ket, const std::string_view symtype,
                                              const std::optional<int> spin_transfer) {
  constexpr std::optional<TensorCoupling> first_component{TensorCoupling{}};
  if (rank == TensorRank::singlet) return bra == ket ? first_component : std::nullopt;

  if (symtype == "QJ") {
    const int two_rank = static_cast<int>(rank);
    const auto jj_bra = bra.getqn(1);
    const auto jj_ket = ket.getqn(1);
    const auto difference = jj_bra - jj_ket;
    if (bra.getqn(0) - ket.getqn(0) != 1 || std::abs(difference) > two_rank || jj_bra + jj_ket - 2 < two_rank
        || (two_rank - difference) % 2 != 0)
      return std::nullopt;
    return TensorCoupling{static_cast<std::size_t>((two_rank - difference) / 2)};
  }

  if (rank == TensorRank::doublet) {
    if (symtype == "NONE") return first_component;
    if (symtype == "U1") return bra.getqn(0) == ket.getqn(0) + 1 ? first_component : std::nullopt;
    if (Tools::FlatSIAM::is_spinless_symmetry(symtype)) {
      int added = 0;
      for (const auto i : range0(bra.size())) {
        const auto difference = bra.getqn(i) - ket.getqn(i);
        if (difference < 0 || difference > 1) return std::nullopt;
        added += difference;
      }
      return added == 1 ? first_component : std::nullopt;
    }
    if (symtype == "P") return bra != ket ? first_component : std::nullopt;
    if (symtype == "PP") {
      const bool flip_a = bra.getqn(0) != ket.getqn(0);
      const bool flip_b = bra.getqn(1) != ket.getqn(1);
      return flip_a != flip_b ? first_component : std::nullopt;
    }
  }

  TensorCoupling coupling;
  bool annihilation = false;
  if (rank == TensorRank::doublet && Tools::FlatSIAM::has_isospin(symtype)) {
    std::size_t factor = 0;
    if (Tools::FlatSIAM::has_channel_symmetries(symtype)) {
      const auto first = bra.getqn(0) - ket.getqn(0);
      const auto second = bra.getqn(1) - ket.getqn(1);
      if (first == 0) factor = 1;
      else if (second != 0) return std::nullopt;
    }
    const auto difference = bra.getqn(factor) - ket.getqn(factor);
    if (std::abs(difference) != 1) return std::nullopt;
    coupling.isospin_factor = factor;
    annihilation = difference == -1;
    if (perchannel(symtype) == 2) {
      coupling.component = annihilation ? 1 : 0;
      return coupling;
    }
  }

  const bool mirror = symtype.ends_with("LR");
  const bool orbital_projection = Tools::FlatSIAM::has_orbital_projection(symtype);
  const bool qst = symtype == "QST";
  int spin_difference = spin_label(bra, symtype) - spin_label(ket, symtype);
  const bool first_label = bra.size() == (mirror || orbital_projection || qst ? 3u : 2u);
  const int first_difference = first_label ? bra.getqn(0) - ket.getqn(0) : 0;
  if (rank == TensorRank::orbital_triplet) {
    const auto difference = bra.getqn(2) - ket.getqn(2);
    if (first_difference != 0 || spin_difference != 0 || std::abs(difference) > 1) return std::nullopt;
    return TensorCoupling{static_cast<std::size_t>(1 - difference)};
  }
  if (Tools::FlatSIAM::has_spin_modulo_four(symtype)) {
    spin_difference = mod4(spin_difference);
    if (rank == TensorRank::triplet)
      return first_difference == 0 && spin_difference == 2 ? first_component : std::nullopt;
    if (spin_difference == 3) spin_difference = -1;
  }

  if (rank == TensorRank::doublet) {
    // DBLQSZ uses the legacy spin-compatible list, including zero blocks for incompatible charge changes.
    if (std::abs(spin_difference) != 1 || (!coupling.isospin_factor && first_label && first_difference != 1))
      return std::nullopt;
    coupling.component = (1 - spin_difference) / 2 + (annihilation ? 2 : 0);
    if (orbital_projection || qst) {
      const auto tz_difference = bra.getqn(2) - ket.getqn(2);
      if (std::abs(tz_difference) > 1) return std::nullopt;
      if (qst && bra.getqn(2) == 0 && ket.getqn(2) == 0) return std::nullopt;
      coupling.component += 2 * (1 - tz_difference);
    }
    return coupling;
  }
  if ((mirror || orbital_projection || qst) && bra.getqn(bra.size() - 1) != ket.getqn(ket.size() - 1)) return std::nullopt;
  if (first_difference != 0) return std::nullopt;
  if (spin_transfer) return spin_difference == *spin_transfer ? first_component : std::nullopt;
  if (spin_difference != 0 && std::abs(spin_difference) != 2) return std::nullopt;
  coupling.component = (2 - spin_difference) / 2;
  return coupling;
}

bool spin_su2(const std::string_view symtype) {
  const auto base = Tools::FlatSIAM::without_mirror(symtype);
  return base == "QS" || base == "SPSU2" || base == "ISO" || base == "ISO2" || base == "QSTZ"
      || Tools::FlatSIAM::has_orbital_angular_momentum(base);
}

char operator_tag(const TensorRank rank) {
  switch (rank) {
    case TensorRank::singlet: return 's';
    case TensorRank::doublet: return 'd';
    case TensorRank::triplet: return 't';
    case TensorRank::quadruplet: return 'q';
    case TensorRank::orbital_triplet: return 'o';
  }
  throw std::logic_error("Unknown tensor rank");
}

// A triplet in a spin-projection symmetry (no spin SU(2)): each component connects its own pairs of subspaces, and the
// solver adds up their contributions to the correlation functions. With the weight 1/sqrt(n) for n nonzero components,
// the sum is their average, which for a full spin triplet without field is the result with spin SU(2).
template <scalar S>
void normalize_projected_triplet(std::vector<Matrix_traits<S>> &components, const std::string_view symtype) {
  if (components.size() != 3 || spin_su2(symtype)) return;
  const auto nonzero = std::ranges::count_if(components, [](const auto &m) { return !m.isZero(0.0); });
  if (nonzero > 1)
    for (auto &component : components) component /= std::sqrt(static_cast<double>(nonzero));
}

template <typename Shell, scalar S>
void write_tensor(std::ostream &out, const std::string_view header, const TensorRank rank, const std::span<const Matrix_traits<S>> components,
                  const Subspaces<S> &subspaces, const std::string_view symtype, const bool diagonalized, std::ostream *companion,
                  const std::optional<int> spin_transfer) {
  struct MatrixBlock {
    Sector bra;
    Sector ket;
    TensorCoupling coupling;
  };
  std::vector<MatrixBlock> pairs;
  for (const auto &bra : subspaces | ranges::views::keys)
    for (const auto &ket : subspaces | ranges::views::keys)
      if (const auto coupling = tensor_coupling(rank, bra, ket, symtype, spin_transfer)) pairs.push_back({bra, ket, *coupling});
  if (rank != TensorRank::singlet) std::ranges::reverse(pairs);

  out << header << '\n' << pairs.size() << '\n';
  if (companion) *companion << '{';
  for (const auto &[bra, ket, coupling] : pairs) {
    const auto &bra_space = subspaces.at(bra);
    const auto &ket_space = subspaces.at(ket);
    auto projected = project(components[coupling.component], bra_space, ket_space);
    if constexpr (std::is_same_v<Shell, SU2Shell::Shell> || is_tensor_seed<Shell>) {
      if (coupling.isospin_factor) {
        const int bra_iso = bra.getqn(*coupling.isospin_factor) - 1;
        const int ket_iso = ket.getqn(*coupling.isospin_factor) - 1;
        const int iso_component = bra_iso - ket_iso;
        projected /= SU2Shell::clebsch_gordan(ket_iso, ket_iso, 1, iso_component, bra_iso, bra_iso);
      }
      if (spin_su2(symtype) && rank != TensorRank::singlet && rank != TensorRank::orbital_triplet) {
        const int bra_spin = spin_label(bra, symtype) - 1;
        const int ket_spin = spin_label(ket, symtype) - 1;
        const int component = bra_spin - ket_spin;
        const int two_rank = static_cast<int>(rank);
        if (rank == TensorRank::triplet && bra_spin == 0 && ket_spin == 0)
          projected.setZero(); // The version-9 format includes these identically zero blocks.
        else
          projected /= SU2Shell::clebsch_gordan(ket_spin, ket_spin, two_rank, component, bra_spin, bra_spin);
      }
      if (symtype == "QST" && (rank == TensorRank::doublet || rank == TensorRank::orbital_triplet)) {
        const auto bra_orbital = 2 * bra.getqn(2);
        const auto ket_orbital = 2 * ket.getqn(2);
        if (bra_orbital == 0 && ket_orbital == 0)
          projected.setZero();
        else
          projected /= SU2Shell::clebsch_gordan(ket_orbital, ket_orbital, 2, bra_orbital - ket_orbital, bra_orbital, bra_orbital);
      }
    }

    if (!diagonalized) projected = restrict_to_retained(projected, bra_space, ket_space);
    out << bra << ' ' << ket << '\n';
    write_matrix(out, diagonalized ? rotate(projected, bra_space, ket_space) : projected);
    if (companion) {
      if (bra != pairs.front().bra || ket != pairs.front().ket) *companion << ", ";
      if (rank == TensorRank::singlet) {
        *companion << "{{";
        bra.insertor(*companion, ", ") << "}, ";
      } else {
        *companion << "{{{";
        bra.insertor(*companion, ", ") << "}, {";
        ket.insertor(*companion, ", ") << "}}, ";
      }
      write_recipe(*companion, projected.rows(), projected.cols(), [&](const Index row, const Index col) {
        if constexpr (is_complex<S>::value) *companion << complex_literal(projected(row, col));
        else *companion << projected(row, col);
      });
      *companion << '}';
    }
  }
  if (companion) *companion << "}\n";
}

template <typename Shell, scalar S>
void write_operator(std::ostream &out, const std::string_view header, const TensorRank rank, const std::span<const AbelianShell::Operator> ops,
                    const Shell &shell, const Subspaces<S> &subspaces, const std::string_view symtype, const SeedLayout &layout,
                    const bool diagonalized, std::ostream *companion = nullptr, const std::optional<int> spin_transfer = {}) {
  std::vector<Matrix_traits<S>> components;
  for (const auto &op : ops) {
    if constexpr (!is_complex<S>::value)
      if (std::ranges::any_of(op, [](const auto &term) { return term.coef.imag() != 0.0; }))
        throw std::invalid_argument("Operator " + std::string(header) + " with imaginary coefficients requires options=COMPLEX");
    components.push_back(in_basis<S>(op, shell, layout));
  }
  if (rank == TensorRank::triplet && !spin_transfer) normalize_projected_triplet<S>(components, symtype);
  write_tensor<Shell, S>(out, header, rank, components, subspaces, symtype, diagonalized, companion, spin_transfer);
}

// data holds only the blocks of a singlet that are diagonal in the subspaces.
template <scalar S>
void warn_if_dropped(const Matrix_traits<S> &matrix, const Subspaces<S> &subspaces, const std::string_view name, const std::string_view symtype) {
  std::vector<std::size_t> subspace_of(static_cast<std::size_t>(matrix.rows()), 0); // 0: not retained in the seed
  std::size_t index = 0;
  for (const auto &space : subspaces | ranges::views::values) {
    ++index;
    for (const auto state : space.basis_states) subspace_of[static_cast<std::size_t>(state)] = index;
  }
  double kept = 0.0, dropped = 0.0;
  for (const auto row : range0(matrix.rows()))
    for (const auto col : range0(matrix.cols())) {
      const auto bra = subspace_of[static_cast<std::size_t>(row)], ket = subspace_of[static_cast<std::size_t>(col)];
      if (!bra || !ket) continue;
      auto &largest = bra == ket ? kept : dropped;
      largest = std::max(largest, static_cast<double>(std::abs(matrix(row, col))));
    }
  if (dropped <= symmetry_tolerance * std::max(kept, dropped)) return;
  std::cerr << "nrginit++: WARNING: Operator " << name
            << (kept <= symmetry_tolerance * dropped ? " only connects states with different quantum numbers of symtype="
                                                     : " has a part that connects states with different quantum numbers of symtype=")
            << symtype << (kept <= symmetry_tolerance * dropped ? ". All its blocks in data are zero" : ". This part is not written to data")
            << ": <" << name << "> is correct, but dynamical susceptibilities (specs, specchit) lack its contribution. "
               "Declare the part as a triplet or doublet operator, or use a lower symmetry.\n";
}

// Upper bound for a single matrix element of the terms. The sum of terms that cancel is a rounding error relative to it.
double largest_term(const WL::Operator &op) {
  double result = 0.0;
  for (const auto &term : op) result = std::max(result, std::abs(term.coef));
  return result;
}

double largest_term(const WL::TensorOperator &op) {
  double result = 0.0;
  for (const auto &term : op) {
    auto size = largest_term(term.fermions);
    for (const auto &factor : term.local)
      if (factor.size() != 0) size *= factor.cwiseAbs().maxCoeff();
    result = std::max(result, size);
  }
  return result;
}

// The reason why an operator that breaks an SU(2) symmetry cannot be a singlet, for the error message.
std::string scalar_hint(const std::string_view symtype) {
  if (Tools::FlatSIAM::has_isospin(symtype))
    return ". Charge operators are components of the isospin: <n>=1 in every orbital by symmetry, and only isospin scalars such as"
           " q_d^2 can be requested. For other charge observables use a symtype with a charge quantum number, e.g. QS or QSZ";
  if (symtype == "QST" || symtype == "QJ")
    return ". With these symmetries only sums over the three orbitals are scalars; the operators of a single orbital are not";
  return {};
}

template <typename Shell, scalar S>
void write_fermion(std::ostream &out, const Shell &shell, const Subspaces<S> &subspaces, const std::string_view symtype,
                   const SeedLayout &layout, const std::size_t channel, const bool diagonalized) {
  const auto orbital = layout.wilson_orbital(channel, layout.ninit);
  const auto header = "f " + std::to_string(channel) + " ";
  if (symtype == "QJ") {
    if (channel == 2) {
      out << header << "0\n0\n";
      return;
    }
    const auto rank = channel == 0 ? TensorRank::doublet : TensorRank::quadruplet;
    const auto two_j = static_cast<int>(rank);
    std::vector<AbelianShell::Operator> components;
    for (const auto i : range0(two_j + 1)) components.push_back(qj_creation(layout, two_j, two_j - 2 * static_cast<int>(i)));
    write_operator(out, header + "0", rank, components, shell, subspaces, symtype, layout, diagonalized);
    return;
  }
  if (Tools::FlatSIAM::has_orbital_projection(symtype) || symtype == "QST") {
    if (channel != 0) {
      out << header << "0\n0\n";
      return;
    }
    // The Tz transfer selects a boundary channel within the combined f 0 0 block.
    std::vector<AbelianShell::Operator> components;
    for (const auto ch : range0(layout.channels))
      for (const auto spin : AbelianShell::both_spins)
        components.push_back(AbelianShell::cdag(layout.wilson_orbital(ch, layout.ninit), spin));
    write_operator(out, header + "0", TensorRank::doublet, components, shell, subspaces, symtype, layout, diagonalized);
    return;
  }
  const auto ops = fermion_components(layout, symtype, orbital);
  const auto emit = [&](const std::size_t block, const std::span<const AbelianShell::Operator> components) {
    const auto name = header + std::to_string(block);
    if constexpr (is_tensor_seed<Shell>) {
      if (layout.parity_matched_orbital == orbital) {
        ::Eigen::Matrix2cd flip;
        flip << 0, 1, 1, 0;
        std::vector<Matrix_traits<S>> represented;
        for (const auto &op : components)
          represented.push_back(project_tensor_operator<S>(
              in_uncoupled_basis({{op, {::Eigen::MatrixXcd{}, flip}}}, shell, layout), shell, name));
        write_tensor<Shell, S>(out, name, TensorRank::doublet, represented, subspaces, symtype, diagonalized, nullptr, {});
        return;
      }
    }
    write_operator(out, name, TensorRank::doublet, components, shell, subspaces, symtype, layout, diagonalized);
  };
  const auto blocks = perchannel(symtype);
  if (blocks == 1) {
    emit(0, ops);
  } else if (Tools::FlatSIAM::has_isospin(symtype)) {
    for (const auto i : range0(blocks)) {
      const std::array components{ops[i], ops[i + blocks]};
      emit(i, components);
    }
  } else {
    const std::span components(ops);
    for (const auto i : range0(blocks))
      emit(i, components.subspan(i, 1));
  }
}

template <typename Shell, scalar S>
void write_observable(std::ostream &out, const Observable &observable, const Shell &shell, const Subspaces<S> &subspaces,
                      const std::string_view symtype, const SeedLayout &layout, const SU2Shell::Spec &spec, std::ostream *companion = nullptr) {
  const auto tag = observable.global ? 'g' : operator_tag(observable.rank);
  const auto header = tag + observable.name;
  const auto subject = "Operator " + observable.name;
  // Validate singlet declarations in the full multiplet space, before taking highest weights.
  const auto validate = [&](WL::Value value) {
    if constexpr (is_tensor_seed<Shell>) {
      auto op = WL::as_tensor_operator(value, {});
      extract_scalar(op, shell);
      const auto variation = centered(in_uncoupled_basis(op, shell, layout));
      const auto magnitude = variation.cwiseAbs().maxCoeff();
      if (magnitude > symmetry_tolerance * largest_term(op)) {
        const Matrix_traits<Complex> normalized = variation.unaryExpr([magnitude](const Complex z) { return z / magnitude; });
        validate_tensor_generators(normalized, shell, spec, symtype, layout, subject);
      }
    } else if constexpr (std::is_same_v<Shell, SU2Shell::Shell>) {
      auto &op = std::get<WL::Operator>(value);
      extract_scalar<Complex>(op);
      const auto variation = centered(in_basis<Complex>(op, shell, layout));
      const auto magnitude = variation.cwiseAbs().maxCoeff();
      if (magnitude > symmetry_tolerance * largest_term(op)) {
        const Matrix_traits<Complex> normalized = variation.unaryExpr([magnitude](const Complex z) { return z / magnitude; });
        validate_symmetry(normalized, shell, symtype, layout, spec, subject, true);
      }
    }
  };
  const auto validate_scalar = [&](const WL::Value &value) {
    try {
      validate(value);
    } catch (const std::invalid_argument &error) {
      throw std::invalid_argument(error.what() + scalar_hint(symtype));
    }
  };
  const bool validate_singlet = observable.rank == TensorRank::singlet && observable.source != Observable::Source::solver && !spec.groups.empty();
  if (const auto *ops = std::get_if<std::vector<WL::Operator>>(&observable.components)) {
    if (validate_singlet)
      for (const auto &op : *ops) validate_scalar(op);
    write_operator(out, header, observable.rank, *ops, shell, subspaces, symtype, layout, companion == nullptr, companion, observable.spin_transfer);
    if (observable.report_dropped) warn_if_dropped<S>(in_basis<S>(ops->front(), shell, layout), subspaces, observable.name, symtype);
    return;
  }
  if constexpr (is_tensor_seed<Shell>) {
    std::vector<Matrix_traits<S>> components;
    for (const auto &op : std::get<std::vector<WL::TensorOperator>>(observable.components)) {
      if (validate_singlet) validate_scalar(op);
      components.push_back(project_tensor_operator<S>(in_uncoupled_basis(op, shell, layout), shell, "Operator " + header));
    }
    if (observable.rank == TensorRank::triplet && !observable.spin_transfer) normalize_projected_triplet<S>(components, symtype);
    write_tensor<Shell, S>(out, header, observable.rank, components, subspaces, symtype, companion == nullptr, companion, observable.spin_transfer);
    if (observable.report_dropped) warn_if_dropped<S>(components.front(), subspaces, observable.name, symtype);
  } else {
    throw std::logic_error("Local tensor observables require a local tensor seed basis");
  }
}

template <scalar S>
struct TemplateTerm {
  std::string factor;
  Matrix_traits<S> matrix;
};

// The symbolic coefficient of a template term, in the syntax of instantiate's recipes (also valid Wolfram Language):
// model parameters (real) as names, numbers, and the scalar functions of the evaluator. real is false if the
// coefficient can be complex (a complex number or a function other than the real Cos and Sin).
struct TemplateFactor {
  std::string text;
  bool real = true;
  std::set<std::string> symbols;
};

void print_scalar(const WL::Value &value, const WL::Location &location, std::ostream &out, TemplateFactor &factor) {
  if (const auto *symbol = std::get_if<WL::Symbol>(&value)) {
    out << symbol->name;
    factor.symbols.insert(symbol->name);
    return;
  }
  if (const auto *call = std::get_if<WL::CallPtr>(&value)) {
    const auto &head = (*call)->head;
    const auto &args = (*call)->arguments;
    constexpr std::array<std::string_view, 7> functions{"Power", "Sqrt", "Exp", "Cos", "Sin", "Conjugate", "Complex"};
    if (head == "Times" || head == "Plus") {
      out << '(';
      for (const auto i : range0(args.size())) {
        if (i) out << (head == "Times" ? " * " : " + ");
        print_scalar(args[i], (*call)->location, out, factor);
      }
      out << ')';
      return;
    }
    if (std::ranges::find(functions, head) == functions.end()) location.fail("Unsupported function " + head + " in a template coefficient");
    // Model parameters are real: Conjugate of a parameter is the parameter.
    if (head == "Conjugate" && args.size() == 1 && std::holds_alternative<WL::Symbol>(args[0])) {
      print_scalar(args[0], (*call)->location, out, factor);
      return;
    }
    if (head != "Cos" && head != "Sin") factor.real = false;
    out << head << '[';
    for (const auto i : range0(args.size())) {
      if (i) out << ", ";
      print_scalar(args[i], (*call)->location, out, factor);
    }
    out << ']';
    return;
  }
  const auto number = WL::complex(value, location);
  if (number.imag() == 0.0) {
    out << number.real();
  } else {
    out << "Complex[" << number.real() << ", " << number.imag() << ']';
    factor.real = false;
  }
}

// Preserve the scalar factors that instantiate will resolve.
void collect_factors(const WL::Value &value, const WL::Location &location, const WL::Value *&op, std::ostringstream &scalar,
                     TemplateFactor &factor) {
  if (const auto *call = std::get_if<WL::CallPtr>(&value)) {
    if ((*call)->head == "Times") {
      for (const auto &arg : (*call)->arguments) collect_factors(arg, (*call)->location, op, scalar, factor);
      return;
    }
    if ((*call)->head == "Conjugate" && (*call)->arguments.size() == 1 && std::holds_alternative<WL::Symbol>((*call)->arguments[0])) {
      collect_factors((*call)->arguments[0], (*call)->location, op, scalar, factor);
      return;
    }
  }
  if (std::holds_alternative<WL::Operator>(value) || std::holds_alternative<WL::TensorOperator>(value)) {
    if (op) location.fail("A Hamiltonian term can contain only one operator; use nc for an ordered product");
    op = &value;
    return;
  }

  if (scalar.tellp() != std::streampos(0)) scalar << " * ";
  // A model parameter that instantiate reads from [extra] (or the hybridization, bath onsite energy and pairing that it
  // computes from the chain), a number, or a scalar function of them.
  print_scalar(value, location, scalar, factor);
}

// The expression as a sum of products: each product is a list of factors (with their locations), sums inside products
// distributed, e.g. J (X + Y) -> J X + J Y.
using TemplateProduct = std::vector<std::pair<const WL::Value *, WL::Location>>;

std::vector<TemplateProduct> expand_products(const WL::Value &value, const WL::Location &location) {
  if (const auto *call = std::get_if<WL::CallPtr>(&value)) {
    if ((*call)->head == "Plus") {
      std::vector<TemplateProduct> terms;
      for (const auto &arg : (*call)->arguments) std::ranges::move(expand_products(arg, (*call)->location), std::back_inserter(terms));
      return terms;
    }
    if ((*call)->head == "Times") {
      std::vector<TemplateProduct> terms{{}};
      for (const auto &arg : (*call)->arguments) {
        std::vector<TemplateProduct> next;
        for (const auto &factor : expand_products(arg, (*call)->location))
          for (const auto &term : terms) {
            auto product = term;
            product.insert(product.end(), factor.begin(), factor.end());
            next.push_back(std::move(product));
          }
        terms = std::move(next);
      }
      return terms;
    }
  }
  return {{{&value, location}}};
}

struct TemplateOperator {
  WL::TensorOperator op;
  TemplateFactor factor;
};

void collect_template_operators(const WL::Value &value, const WL::Location &location, std::map<std::string, TemplateOperator> &operators) {
  for (const auto &product : expand_products(value, location)) {
    const WL::Value *op = nullptr;
    std::ostringstream scalar;
    scalar << std::setprecision(std::numeric_limits<double>::max_digits10);
    TemplateFactor factor;
    for (const auto &[item, where] : product) collect_factors(*item, where, op, scalar, factor);
    auto components = WL::as_tensor_operator(op ? *op : WL::Value(WL::Exact(1)), location);
    // Pair creation and annihilation share a coefficient and are Hermitian together.
    factor.text = std::move(scalar).str();
    auto &entry = operators[factor.text];
    entry.factor = std::move(factor);
    std::ranges::move(components, std::back_inserter(entry.op));
  }
}

template <scalar S>
void write_channel_tables(std::ostream &out, const std::size_t channels, const std::vector<S> &values,
                          const bool preserve_complex_type = true) {
  if (values.empty()) throw std::runtime_error("Missing Wilson coefficient table");
  for (std::size_t channel = 0; channel < channels; ++channel) {
    out << values.size() - 1 << '\n';
    for (const auto &value : values) {
      if constexpr (is_complex<S>::value) {
        if (!preserve_complex_type && value.imag() == 0.0) {
          out << value.real() << '\n';
          continue;
        }
      }
      out << value << '\n';
    }
  }
}

void write_star_tables(std::ostream &out, const std::span<const Tools::NrgChain::StarData> stars) {
  using Tools::NrgChain::StarData;
  for (const auto table : {&StarData::ep, &StarData::em, &StarData::u0p, &StarData::u0m})
    for (const auto &block : stars) write_channel_tables(out, 1, block.*table);
}

template <scalar S, typename Shell>
std::optional<Matrix_traits<S>> represent_basis_projection(const Shell &shell, const std::string_view symtype, const SeedLayout &layout,
                                                           const SU2Shell::Spec &spec) {
  if (!layout.basis_projection) return std::nullopt;
  const auto &op = layout.basis_projection->op;
  Matrix_traits<Complex> projector;
  if constexpr (is_tensor_seed<Shell>) {
    projector = represent_tensor_hamiltonian<Complex>(op, shell, spec, symtype, layout, "BASISRULE");
  } else {
    projector = in_basis<Complex>(op, shell, layout);
    if (!projector.allFinite()) throw std::invalid_argument("BASISRULE has nonfinite matrix elements");
    if ((projector - projector.adjoint()).cwiseAbs().maxCoeff() > symmetry_tolerance)
      throw std::invalid_argument("BASISRULE is not Hermitian");
    if constexpr (std::is_same_v<Shell, SU2Shell::Shell>) validate_symmetry(projector, shell, symtype, layout, spec, "BASISRULE");
    else validate_symmetry(projector, shell, symtype, layout, "BASISRULE");
  }
  if constexpr (is_complex<S>::value) return projector;
  else {
    if (projector.imag().cwiseAbs().maxCoeff() != 0.0)
      throw std::invalid_argument("BASISRULE with imaginary matrix elements requires options=COMPLEX");
    return projector.real().eval();
  }
}

// The states that BASISRULE retains in a sector, one per row; nullopt if it retains all of them, an empty matrix if
// none.
template <scalar S>
std::optional<Matrix_traits<S>> retained_states(const Matrix_traits<S> &projector, const Subspace<S> &subspace) {
  auto restriction = project(projector, subspace, subspace);
  if (restriction.isIdentity(symmetry_tolerance)) return std::nullopt;
  const auto selected = [&] {
    if constexpr (is_complex<S>::value) return diagonalise_zheev(restriction);
    else return diagonalise_dsyev(restriction);
  }();
  Index count = 0;
  for (const auto eigenvalue : selected.val) {
    if (!std::isfinite(eigenvalue) || (std::abs(eigenvalue) > symmetry_tolerance && std::abs(eigenvalue - 1.0) > symmetry_tolerance))
      throw std::invalid_argument("BASISRULE must be a projector within each symmetry sector");
    if (eigenvalue > 0.5) ++count;
  }
  if (count == static_cast<Index>(subspace.basis_states.size())) return std::nullopt;
  return Matrix_traits<S>(selected.vec.bottomRows(count));
}

template <scalar S, typename Shell>
void write_diagonalized_seed(std::ostream &out, const Matrix_traits<S> &represented, const double scale, const std::string_view symtype,
                             const SeedLayout &layout, const SeedChain &chain, const PairingTables &pairing,
                             const std::vector<Observable> &observables, const Shell &shell,
                             const std::optional<Matrix_traits<S>> &tangent, SeedDerivatives *derivatives,
                             const std::optional<Matrix_traits<S>> &projector, SeedVectorsOutput *vectors,
                             const double scalar_offset, const SU2Shell::Spec &spec) {
  auto subspaces = make_subspaces<S>(shell, symtype, layout);
  const auto diagonalise = [](Matrix_traits<S> &matrix) {
    if constexpr (is_complex<S>::value) return diagonalise_zheev(matrix);
    else return diagonalise_dsyev(matrix);
  };

  double ground = std::numeric_limits<double>::infinity();
  for (auto &[sector, subspace] : subspaces) {
    auto block = project(represented, subspace, subspace);
    Matrix_traits<S> retained;
    if (projector) {
      if (auto states = retained_states(*projector, subspace)) {
        if (states->rows() == 0) continue;
        retained = std::move(*states);
        block = (retained * block * retained.adjoint()).eval();
      }
    }
    auto diagonalized = diagonalise(block);
    for (const auto energy : diagonalized.val)
      if (!std::isfinite(energy)) throw std::runtime_error("Seed diagonalization returned a nonfinite energy");
    ground = std::min(ground, diagonalized.val.front());
    if (retained.size() != 0) diagonalized.vec = (diagonalized.vec * retained).eval();
    Spawn::canonicalize_seed_eigenvectors(diagonalized.vec);
    subspace.energies = std::move(diagonalized.val);
    subspace.eigenvectors = std::move(diagonalized.vec);
    if (tangent) {
      const auto rotated = rotate(project(*tangent, subspace, subspace), subspace, subspace);
      derivatives->blocks.emplace(sector, ((rotated + rotated.adjoint()) * 0.5).template cast<Complex>());
    }
  }
  if (projector) {
    std::erase_if(subspaces, [](const auto &entry) { return entry.second.energies.empty(); });
    if (subspaces.empty()) throw std::invalid_argument("BASISRULE removes every seed state");
  }
  if (vectors) {
    // One eigenvector per row in the basis states of the subspace (all of them, also with BASISRULE), in the order of
    // the energies in data; complex entries as real and imaginary parts.
    auto fingerprint = checkpoint_fingerprint_offset_basis;
    const auto hash = [&](const std::string &text) {
      for (const char ch : text) {
        fingerprint ^= static_cast<unsigned char>(ch);
        fingerprint *= checkpoint_fingerprint_prime;
      }
    };
    hash(fmt::format("nrginit++ {} {} {}\n", vectors->model, symtype, layout.orbital_count()));
    std::ostringstream body;
    body << std::setprecision(std::numeric_limits<double>::max_digits10);
    for (const auto &[sector, subspace] : subspaces) {
      std::ostringstream qn;
      qn << sector;
      hash(qn.str() + '\n');
      for (const auto state : subspace.basis_states) hash(std::to_string(state) + ' ');
      hash("\n");
      body << qn.str() << '\n' << subspace.basis_states.size() << '\n';
      for (std::size_t index = 0; index < subspace.energies.size(); ++index)
        body << (index ? " " : "") << subspace.energies[index] - ground;
      body << '\n';
      for (Index row = 0; row < subspace.eigenvectors.rows(); ++row) {
        for (Index col = 0; col < subspace.eigenvectors.cols(); ++col) {
          if (col) body << ' ';
          if constexpr (is_complex<S>::value) body << subspace.eigenvectors(row, col).real() << ' ' << subspace.eigenvectors(row, col).imag();
          else body << subspace.eigenvectors(row, col);
        }
        body << '\n';
      }
    }
    *vectors = SeedVectorsOutput{vectors->model, fingerprint, subspaces.size(), is_complex<S>::value, body.str()};
  }

  const auto energy_origin = layout.floquet_cutoff ? 0.0 : ground;
  out << std::setprecision(std::numeric_limits<double>::max_digits10);
  out << "# Input file for NRG Ljubljana\n# symtype " << symtype << '\n';
  if constexpr (is_complex<S>::value) out << "# COMPLEX\n";
  out << "#!9\n" << layout.channels << ' ' << chain.nmax << ' ' << subspaces.size() << "\n# SCALE " << scale << '\n';
  for (const auto &[sector, subspace] : subspaces) {
    out << sector << '\n' << subspace.energies.size() << '\n';
    for (std::size_t index = 0; index < subspace.energies.size(); ++index) {
      if (index != 0) out << ' ';
      const auto relative = (layout.floquet_cutoff ? subspace.energies[index] + scalar_offset
                                                 : subspace.energies[index] - energy_origin) / scale;
      if (!std::isfinite(relative)) throw std::runtime_error("Nonfinite scaled seed energy");
      out << relative;
    }
    out << '\n';
  }

  for (const auto channel : range0(layout.channels))
    write_fermion(out, shell, subspaces, symtype, layout, channel, true);
  const auto absolute_origin = layout.floquet_cutoff ? 0.0 : energy_origin + scalar_offset;
  if (!std::isfinite(absolute_origin)) throw std::runtime_error("Nonfinite seed ground energy");
  out << "e\n" << absolute_origin << '\n';
  for (const auto &observable : observables) write_observable(out, observable, shell, subspaces, symtype, layout, spec);

  if (chain.omit_coefficients) return;
  out << "z\n";
  for (const auto table : {&SeedWilsonChannel::xi, &SeedWilsonChannel::zeta})
    for (const auto &block : chain.coefficients) write_channel_tables(out, 1, block.*table, false);
  if (!pairing.delta.empty()) {
    // Pairing is available through Nmax even when the normal chain is deferred.
    out << "Z\n";
    for (const auto *table : {&pairing.delta, &pairing.kappa})
      for (const auto &channel : *table) {
        std::vector<S> values;
        values.reserve(channel.size());
        for (const auto coefficient : channel) values.push_back(matrix_value<S>(coefficient));
        write_channel_tables(out, 1, values);
      }
  }
  if (!chain.rungs.empty()) {
    out << "X\n";
    for (const auto table : {&MixingTables::xi, &MixingTables::zeta})
      for (const auto &block : chain.rungs) write_channel_tables(out, 1, block.*table, false);
  }
  if (!chain.stars.empty()) {
    out << "T\n";
    write_star_tables(out, chain.stars);
  }
}

// Direct generation and templates couple the seed basis with SU(2) shells for the symmetries with a non-Abelian
// factor and use Abelian shells otherwise (QSZ, U1, NONE, P, PP, QSZ4, SPZ4, SL, ...).
bool uses_su2_shell(const std::string_view symtype) {
  return symtype == "QS" || symtype == "SPSU2" || Tools::FlatSIAM::has_isospin(symtype) || symtype.ends_with("LR")
      || Tools::FlatSIAM::has_channel_symmetries(symtype) || Tools::FlatSIAM::has_orbital_projection(symtype)
      || Tools::FlatSIAM::has_orbital_angular_momentum(symtype);
}

template <scalar S>
void write_seed_impl(std::ostream &out, const WL::Value &hamiltonian, const double scale, const std::string_view symtype,
                     const SeedLayout &layout, const SeedChain &chain, const PairingTables &pairing,
                     const std::vector<Observable> &observables, SeedDerivatives *derivatives, SeedVectorsOutput *vectors) {
  const auto write = [&](const auto &shell, const auto &represent, const SU2Shell::Spec &spec) {
    auto physical = hamiltonian;
    const auto offset = extract_energy_offset<S>(physical, shell);
    const auto represented = represent(physical);
    std::optional<Matrix_traits<S>> tangent;
    if (derivatives) {
      auto first_op = derivatives->first;
      auto second_op = derivatives->second;
      const auto first_offset = extract_energy_offset<S>(first_op, shell);
      const auto second_offset = extract_energy_offset<S>(second_op, shell);
      const auto first = represent(first_op);
      const auto second = represent(second_op);
      const auto &stencil = derivatives->stencil;
      tangent.emplace(stencil.weight_first * (first - represented) + stencil.weight_second * (second - represented));
      tangent->diagonal().array() += stencil.weight_first * (first_offset - offset) + stencil.weight_second * (second_offset - offset);
    }
    const auto projector = represent_basis_projection<S>(shell, symtype, layout, spec);
    write_diagonalized_seed<S>(out, represented, scale, symtype, layout, chain, pairing, observables, shell, tangent, derivatives, projector,
                               vectors, offset, spec);
  };
  if (uses_su2_shell(symtype)) {
    const auto spec = seed_spec(layout, symtype);
    const SU2Shell::Shell shell(layout.orbital_count(), spec);
    if (layout.has_spin_kets() || layout.has_neutral_factors()) {
      auto seed = layout.has_spin_kets() && spin_ket_total_spin(symtype) && !layout.spectator_spin
          ? couple_spin_kets(shell, layout, symtype) : product_tensor_kets(shell, layout, symtype);
      if (layout.parity_matched_orbital) select_matching_parity(seed, symtype, layout);
      write(seed, [&](const WL::Value &op) { return represent_tensor_hamiltonian<S>(op, seed, spec, symtype, layout); }, spec);
      return;
    }
    write(shell, [&](const WL::Value &op) { return represent_hamiltonian<S>(std::get<WL::Operator>(op), shell, symtype, layout, spec); }, spec);
  } else {
    // The SL Fock basis enumerates spinless states across all retained orbitals. SL3 assigns their charges by channel.
    const auto kind = AbelianShell::kind_from_name(symtype == "SL3" ? "SL" : std::string(symtype));
    const AbelianShell::Shell shell(kind, layout.orbital_count());
    if (layout.has_spin_kets() || layout.has_neutral_factors()) {
      auto seed = product_tensor_kets(shell, layout, symtype);
      if (layout.parity_matched_orbital) select_matching_parity(seed, symtype, layout);
      write(seed, [&](const WL::Value &op) { return represent_tensor_hamiltonian<S>(op, seed, {}, symtype, layout); }, {});
      return;
    }
    write(shell, [&](const WL::Value &op) { return represent_hamiltonian<S>(std::get<WL::Operator>(op), shell, symtype, layout); }, {});
  }
}

} // namespace

void write_seed(std::ostream &out, const WL::Value &hamiltonian, const double scale, const std::string_view symtype,
                const SeedLayout &layout, const SeedChain &chain, const PairingTables &pairing,
                const std::vector<Observable> &observables, const bool complex_data, SeedDerivatives *derivatives,
                SeedVectorsOutput *vectors) {
  if (complex_data) write_seed_impl<Complex>(out, hamiltonian, scale, symtype, layout, chain, pairing, observables, derivatives, vectors);
  else write_seed_impl<double>(out, hamiltonian, scale, symtype, layout, chain, pairing, observables, derivatives, vectors);
}

void write_derivative_stars(std::ostream &out, const ZStencil &stencil,
                            const std::span<const Tools::NrgChain::StarData> first,
                            const std::span<const Tools::NrgChain::StarData> second) {
  if (first.empty() || first.size() != second.size()) throw std::invalid_argument("Neighboring twists require matching star channels");
  out << "stars " << stencil.first << ' ' << stencil.second << '\n';
  write_star_tables(out, first);
  write_star_tables(out, second);
}

namespace {

// The parameters of a coefficient "0.5 * U * delta" that vanish for the given values; empty if the coefficient does not
// vanish or a parameter has no value.
std::vector<std::string> vanishing_parameters(const std::string &factor, const std::map<std::string, double> &parameters) {
  std::vector<std::string> zero;
  bool vanishes = false;
  std::istringstream words(factor);
  for (std::string word; words >> word;) {
    if (word == "*") continue;
    char *end = nullptr;
    const auto number = std::strtod(word.c_str(), &end);
    if (end != word.c_str() && *end == '\0') {
      vanishes = vanishes || number == 0.0;
      continue;
    }
    const auto value = parameters.find(word);
    if (value == parameters.end()) return {};
    if (value->second == 0.0) {
      vanishes = true;
      zero.push_back(word);
    }
  }
  return vanishes ? zero : std::vector<std::string>{};
}

// The value of a template coefficient for generic values of its parameters.
Complex generic_value(const TemplateFactor &factor) {
  if (factor.text.empty()) return 1.0;
  WL::Evaluator evaluator;
  double value = 0.3;
  for (const auto &name : factor.symbols) evaluator.bind(name, (value += 0.0731));
  return WL::complex(evaluator.evaluate(WL::parse("<template coefficient>", factor.text)), {});
}

template <scalar S, typename Seed>
std::vector<std::string> write_template_seed(const fs::path &directory, const WL::Value &hamiltonian, const double scale, const unsigned nmax,
                                             const std::string_view symtype, const SeedLayout &layout,
                                             const std::vector<Observable> &observables, const Seed &seed, const SU2Shell::Spec &spec,
                                             const std::map<std::string, double> &parameters) {
  auto subspaces = make_subspaces<S>(seed, symtype, layout);
  // BASISRULE: the recipes and operators are written in the retained states. A singly occupied orbital (projector1)
  // is the odd occupation parity n - 2 n_up n_down of that orbital, as in make_subspaces of the shells.
  auto projector = represent_basis_projection<S>(seed, symtype, layout, spec);
  if (const auto position = layout.singly_occupied_orbital) {
    using namespace AbelianShell;
    // singly_occupied_orbital is a position in the basis order (reordered by reflection with mirror symmetry); the
    // operator takes the model orbital index.
    std::size_t single = 0;
    while (layout.basis_orbital(single) != *position) ++single;
    const auto odd = number(single) + (-2.0) * product(number(single, Spin::up), number(single, Spin::down));
    projector = represent_tensor_hamiltonian<S>(WL::TensorOperator{{odd, {}}}, seed, spec, symtype, layout, "BASISRULE");
  }
  if (projector) {
    for (auto &subspace : subspaces | ranges::views::values)
      if (auto states = retained_states(*projector, subspace)) subspace.retained = std::move(*states);
    // A sector without retained states has a retained matrix with zero rows (and as many columns as states).
    std::erase_if(subspaces, [](const auto &entry) { return entry.second.retained.rows() == 0 && entry.second.retained.cols() != 0; });
    if (subspaces.empty()) throw std::invalid_argument("BASISRULE removes every seed state");
  }
  std::map<std::string, TemplateOperator> operators;
  collect_template_operators(hamiltonian, {}, operators);
  std::vector<TemplateTerm<S>> terms;
  std::set<std::string> fixed;
  std::ostringstream energy_offset;
  energy_offset << std::setprecision(std::numeric_limits<double>::max_digits10) << '0';
  // A complex template writes each term f O as Re(f) (O + O^+)/2 + Im(f) i (O - O^+)/2, the same Hermitian H, so that
  // each term is Hermitian (with a real f only the first). H itself must be Hermitian: checked for generic parameters.
  Matrix_traits<Complex> generic;
  Complex generic_offset{};
  for (auto &[factor, entry] : operators) {
    try {
      const auto offset = extract_scalar(entry.op, seed);
      const auto append_offset = [&](const double value, const std::string &coefficient) {
        if (value == 0.0) return;
        energy_offset << " + (" << value << ')';
        if (!coefficient.empty()) energy_offset << " * " << coefficient;
      };
      if constexpr (is_complex<S>::value) {
        const auto represented = represent_tensor_hamiltonian<S>(std::move(entry.op), seed, spec, symtype, layout, "H", false);
        generic = generic.size() ? (generic + generic_value(entry.factor) * represented).eval() : (generic_value(entry.factor) * represented).eval();
        generic_offset += generic_value(entry.factor) * offset;
        const Matrix_traits<S> even = (represented + represented.adjoint()) * 0.5;
        const Matrix_traits<S> odd = (represented - represented.adjoint()) * Complex(0.0, 0.5);
        if (entry.factor.real) {
          terms.push_back({factor, even});
          append_offset(offset.real(), factor);
        } else {
          terms.push_back({"Re[" + factor + "]", even});
          if (odd.cwiseAbs().maxCoeff() != 0.0) terms.push_back({"Im[" + factor + "]", odd});
          append_offset(offset.real(), "Re[" + factor + "]");
          append_offset(-offset.imag(), "Im[" + factor + "]");
        }
      } else {
        if (offset.imag() != 0.0) entry.op.push_back({{{Complex(0.0, offset.imag()), {}}}, {}});
        terms.push_back({factor, represent_tensor_hamiltonian<S>(std::move(entry.op), seed, spec, symtype, layout)});
        append_offset(offset.real(), factor);
      }
    } catch (const std::invalid_argument &error) {
      // A term that breaks the symmetry: allowed only if its coefficient vanishes (e.g. a field B=0 with spin SU(2), or
      // the level delta=0 with isospin symmetry), as in direct generation. The template then fixes it at zero.
      const auto zero = vanishing_parameters(factor, parameters);
      if (std::string_view(error.what()).find("does not conserve") == std::string_view::npos) throw;
      if (zero.empty())
        throw std::invalid_argument(std::string(error.what()) + " (the term with coefficient " + factor
                                    + "; a template can omit it only if the coefficient is zero in [extra])");
      fixed.insert(zero.begin(), zero.end());
    }
  }
  if (generic.size() != 0) {
    generic.diagonal().array() += Complex(0.0, generic_offset.imag());
    const auto variation = centered(generic);
    const auto magnitude = variation.cwiseAbs().maxCoeff();
    if (magnitude != 0.0 && (variation - variation.adjoint()).cwiseAbs().maxCoeff() > symmetry_tolerance * magnitude)
      throw std::invalid_argument("H is not Hermitian");
  }

  const std::string main_file = "data.in";
  auto out = open_template_output(directory / main_file);
  const auto marker = symtype == "SPSU2" ? Tools::FlatSIAM::pairing_template_marker
      : layout.has_spin_kets() ? Tools::FlatSIAM::spin_template_marker : Tools::FlatSIAM::template_marker;
  out << marker << '\n' << Tools::FlatSIAM::template_onsite_marker << "\n# Input file for NRG Ljubljana\n# symtype " << symtype << '\n';
  if constexpr (is_complex<S>::value) out << "# COMPLEX\n";
  if (!fixed.empty()) {
    out << Tools::FlatSIAM::template_fixed_marker;
    for (const auto &name : fixed) out << ' ' << name;
    out << '\n';
  }
  out << "#!9\n"
      << layout.channels << ' ' << nmax << ' ' << subspaces.size() << "\n# SCALE " << scale << '\n';
  if (energy_offset.str() != "0") out << "ENERGY_OFFSET " << energy_offset.str() << '\n';
  std::vector<std::string> files;
  for (const auto &[sector, subspace] : subspaces) {
    std::ostringstream filename;
    filename << "ham_";
    sector.insertor(filename, ".");
    const auto name = std::move(filename).str();
    std::vector<Matrix_traits<S>> blocks;
    for (const auto &term : terms) blocks.push_back(restrict_to_retained(project(term.matrix, subspace, subspace), subspace, subspace));
    const auto size = subspace.retained.size() != 0 ? static_cast<std::size_t>(subspace.retained.rows()) : subspace.basis_states.size();
    out << sector << '\n' << size << "\nDIAG " << name << '\n';

    auto recipe = open_template_output(directory / name);
    write_recipe(recipe, size, size, [&](const Index row, const Index col) {
      bool first = true;
      for (const auto k : range0(terms.size())) {
        const auto &term = terms[k];
        const auto value = blocks[k](row, col);
        if (value == 0.0) continue;
        if (!first) recipe << " + ";
        first = false;
        if (term.factor.empty() || value != 1.0) {
          if constexpr (is_complex<S>::value) recipe << complex_literal(value);
          else recipe << value;
          if (!term.factor.empty()) recipe << " * ";
        }
        recipe << term.factor;
      }
      if (first) recipe << '0';
    });
    recipe << '\n';
    recipe.close();
    files.push_back(name);
  }

  for (const auto channel : range0(layout.channels)) write_fermion(out, seed, subspaces, symtype, layout, channel, false);
  out << "e\n1\n"; // instantiate replaces the ground-energy placeholder.
  for (const auto &observable : observables) {
    const auto name = "op." + observable.name;
    auto companion = open_template_output(directory / name);
    write_observable(out, observable, seed, subspaces, symtype, layout, spec, &companion);
    companion.close();
    files.push_back(name);
  }
  out.close();
  files.push_back(main_file);
  return files;
}

} // namespace

std::vector<std::string> write_template(const fs::path &directory, const WL::Value &hamiltonian, const double scale, const unsigned nmax,
                                        const std::string_view symtype, const SeedLayout &layout, const std::vector<Observable> &observables,
                                        const std::map<std::string, double> &parameters, const bool complex_data) {
  if (layout.ninit != 0) throw std::invalid_argument("Templates require Ninit=0");
  const auto write = [&](const auto &seed, const SU2Shell::Spec &spec) {
    if (complex_data) return write_template_seed<Complex>(directory, hamiltonian, scale, nmax, symtype, layout, observables, seed, spec, parameters);
    return write_template_seed<double>(directory, hamiltonian, scale, nmax, symtype, layout, observables, seed, spec, parameters);
  };
  // The same seed basis as in direct generation (write_seed_impl): SU(2)-coupled shells for the symmetries with a
  // non-Abelian factor, Abelian shells otherwise.
  if (uses_su2_shell(symtype)) {
    const auto spec = seed_spec(layout, symtype);
    const SU2Shell::Shell shell(layout.orbital_count(), spec);
    auto seed = layout.has_spin_kets() && spin_ket_total_spin(symtype) && !layout.spectator_spin
        ? couple_spin_kets(shell, layout, symtype) : product_tensor_kets(shell, layout, symtype);
    if (layout.parity_matched_orbital) select_matching_parity(seed, symtype, layout);
    return write(seed, spec);
  }
  const auto kind = AbelianShell::kind_from_name(symtype == "SL3" ? "SL" : std::string(symtype));
  const AbelianShell::Shell shell(kind, layout.orbital_count());
  auto seed = product_tensor_kets(shell, layout, symtype);
  if (layout.parity_matched_orbital) select_matching_parity(seed, symtype, layout);
  return write(seed, SU2Shell::Spec{});
}


} // namespace NRG::Initializer
