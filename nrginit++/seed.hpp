#ifndef NRGLJUBLJANA_INIT_SEED_HPP
#define NRGLJUBLJANA_INIT_SEED_HPP

#include "abelian_shell.hpp"
#include "evaluator.hpp"
#include "invar.hpp"
#include "matrix.hpp"
#include "nrgchain/nrgchain.hpp"
#include "z_stencil.hpp"

#include <array>
#include <filesystem>
#include <iosfwd>
#include <map>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <variant>
#include <vector>

namespace NRG::Initializer {

struct BasisProjection {
  AbelianShell::Operator op;
  bool operator==(const BasisProjection &other) const;
};

struct SeedLayout {
  std::size_t ninit;
  std::size_t channels = 1;
  std::size_t impurities = 1;
  std::vector<double> isospin_signs{};
  std::vector<std::size_t> mirror_positions{}; // Model orbital index to position in lrchain.
  std::vector<std::size_t> orbital_channels{}; // Charge or isospin factor of each orbital for separate channel symmetries.
  std::vector<int> orbital_charges{}; // Tz per electron in each orbital.
  // The model orbitals listed in impuritybasis, in its order: entry k is impurity orbital k of the seed. Empty when the
  // model gives no impuritybasis, and the declared orbitals d[], a[] are used as they are.
  std::vector<std::size_t> impurity_basis{};
  std::optional<std::size_t> singly_occupied_orbital{}; // Orbital in seed order selected by BASISRULE.
  std::array<std::optional<int>, 2> local_spin{}; // Doubled angular momenta of the neutral impurity factors.
  bool second_spin_ket = false; // Both factors contribute to the spin projection when MAKESPINKET is a list.
  bool spectator_spin = false; // The local spin is a tensor factor with the original sector labels.
  bool spin_up_only = false; // The legacy QS seed retains only fully spin-up configurations.
  std::array<std::optional<int>, 2> phonon_cutoffs{};
  bool phonon_tensor = false; // The first oscillator follows a local spin.
  std::optional<int> floquet_cutoff{};
  std::optional<int> charge_cutoff{};
  std::optional<std::size_t> parity_matched_orbital{};
  std::optional<BasisProjection> basis_projection{};

  bool operator==(const SeedLayout &) const = default;
  std::size_t wilson_orbital(std::size_t channel, std::size_t site) const { return site * channels + channel; }
  std::size_t wilson_orbital_count() const { return (ninit + 1) * channels; }
  std::size_t orbital_count() const { return wilson_orbital_count() + impurities; }
  std::size_t basis_orbital(std::size_t orbital) const { return mirror_positions.empty() ? orbital : mirror_positions.at(orbital); }
  bool has_spin_kets() const { return local_spin[0] || local_spin[1]; }
  bool has_phonons() const { return phonon_cutoffs[0] || phonon_cutoffs[1]; }
  bool has_neutral_factors() const { return has_phonons() || floquet_cutoff || charge_cutoff; }
};

struct SeedWilsonChannel {
  double theta;
  std::vector<AbelianShell::cmpl> xi;
  std::vector<AbelianShell::cmpl> zeta;
};

struct MixingTables {
  std::vector<AbelianShell::cmpl> xi;
  std::vector<AbelianShell::cmpl> zeta;
};

// The site-zero blocks of a chain read from chain_file, row-major in its modes (channel-major, spin up first).
struct SeedMatrices {
  std::size_t modes = 0, spins = 2;
  std::vector<AbelianShell::cmpl> coupling, onsite, pairing; // V/sqrt(pi), E 0, D 0
  // Whether the per-channel symbols (gammaPolCh, thetaCh, coefzeta, coefdelta) describe the blocks exactly.
  bool diagonal = true;
};

struct SeedChain {
  std::size_t nmax;
  // One block per channel, with all spin-up channels before spin-down for polarized bands.
  std::vector<SeedWilsonChannel> coefficients;
  std::vector<Tools::NrgChain::StarData> stars;
  std::vector<MixingTables> rungs{};
  bool omit_coefficients = false;
  // The impurity coupling of each block, V/sqrt(pi), when the chain is read from chain_file.
  std::vector<AbelianShell::cmpl> coupling{};
  // The onsite pairing D 0 (up, down) of the channel of each block, when the chain is read from chain_file.
  std::vector<AbelianShell::cmpl> pairing{};
  std::optional<SeedMatrices> matrices{};
};

struct PairingTables {
  // Both tables are indexed by coefficient channel and Wilson site.
  std::vector<std::vector<AbelianShell::cmpl>> delta;
  std::vector<std::vector<AbelianShell::cmpl>> kappa;
};

struct SeedDerivatives {
  ZStencil stencil;
  const Wolfram::Value &first;
  const Wolfram::Value &second;
  std::map<Invar, Matrix_traits<Wolfram::Complex>> blocks{};
};

// The seed eigenvectors for seed.vec (TDNRG overlaps, docs/docs/tdnrg.md): the subspace blocks in the format read by the
// solver, and a fingerprint of the seed basis (model, symmetry, orbitals and the basis states of each subspace).
struct SeedVectorsOutput {
  std::string model{}; // set by the caller: the model setting, which fixes the meaning of the orbitals
  std::uint64_t basis = 0;
  std::size_t subspaces = 0;
  bool complex = false;
  std::string body{};
};

inline bool spin_ket_total_spin(const std::string_view symtype) {
  return symtype == "QS" || symtype == "QSLR" || symtype == "SPSU2" || symtype == "SPSU2LR" || symtype == "QST";
}

enum class TensorRank { singlet = 0, doublet = 1, triplet = 2, quadruplet = 3, orbital_triplet }; // Spin or total-J ranks are doubled.
using ObservableComponents = std::variant<std::vector<AbelianShell::Operator>, std::vector<Wolfram::TensorOperator>>;

struct Observable {
  std::string name;
  TensorRank rank;
  ObservableComponents components; // Descending isospin or orbital projection, then descending spin projection.
  bool global = false; // The solver adds a site contribution at each iteration.
  std::optional<int> spin_transfer{}; // Explicit change of 2*Sz for a single QSZTZ ladder component.
  enum class Source { solver, builtin, custom };
  Source source = Source::solver; // Singlets declared in observables.m or modeloperators.m must be SU(2) scalars.
  bool report_dropped = false; // Warn if a singlet has a part that changes the quantum numbers, which data omits.
};

std::vector<AbelianShell::Operator> fermion_components(const SeedLayout &layout, std::string_view symtype, std::size_t orbital,
                                                      std::optional<int> sublattice_index = {});
AbelianShell::Operator qst_orbital_moment(bool raising);
AbelianShell::Operator qj_creation(const SeedLayout &layout, int two_j, int two_m);
void write_seed(std::ostream &out, const Wolfram::Value &hamiltonian, double scale, std::string_view symtype,
                const SeedLayout &layout, const SeedChain &chain, const PairingTables &pairing,
                const std::vector<Observable> &observables, bool complex_data, SeedDerivatives *derivatives = nullptr,
                SeedVectorsOutput *vectors = nullptr);
void write_derivative_stars(std::ostream &out, const ZStencil &stencil,
                            std::span<const Tools::NrgChain::StarData> first, std::span<const Tools::NrgChain::StarData> second);
// complex_data: a complex template (options=COMPLEX).
// parameters: the numerical model parameters at generation. A symbolic term that breaks the symmetry is dropped if its
// coefficient vanishes for these values; its parameters are then fixed at zero (recorded in data.in).
std::vector<std::string> write_template(const std::filesystem::path &directory, const Wolfram::Value &hamiltonian, double scale,
                                        unsigned nmax, std::string_view symtype, const SeedLayout &layout,
                                        const std::vector<Observable> &observables, const std::map<std::string, double> &parameters,
                                        bool complex_data = false);

} // namespace NRG::Initializer

#endif
