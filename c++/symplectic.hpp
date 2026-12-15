#ifndef NRG_SYMPLECTIC_HPP
#define NRG_SYMPLECTIC_HPP

#include <array>
#include <compare>
#include <cstddef>
#include <map>
#include <memory>
#include <string_view>
#include <vector>

namespace NRG::Symplectic {

inline constexpr int max_rank = 6;
inline constexpr int convention = 1;

// Coordinates on the orthonormal e_i axes. A highest weight is a decreasing
// sequence. Its Dynkin labels are consecutive differences.
using Weight = std::array<int, max_rank>;
using Product = std::map<Weight, int>;

struct Branch {
  Weight ancestor;
  int local; // fundamental weight index, with 0 denoting the singlet
  int copy;
  auto operator<=>(const Branch &) const = default;
};

struct TensorLeg {
  Weight weight;
  int copy; // embedding in the corresponding operator matrix element
};

struct Statistics {
  double recoupling_seconds;
  size_t hopping_factors;
  size_t end_factors;
  size_t largest_irrep;
};

class Coefficients {
 public:
  explicit Coefficients(int rank);
  ~Coefficients();
  [[nodiscard]] size_t dimension(const Weight &weight) const;
  [[nodiscard]] Product fuse(const Weight &weight, int local) const;
  [[nodiscard]] Product fuse(const Weight &weight, const Weight &tensor) const;

  // The factors exclude spin, the reduced local fermion, and the fermionic
  // string. Hopping takes creation on the ancestor and annihilation on the site.
  [[nodiscard]] double hopping(const Weight &child, const Branch &bra, const Branch &ket) const;
  [[nodiscard]] double end(const Weight &bra, const Weight &ket, const Branch &out, const Branch &in) const;
  // Fundamental tensor acting on the ancestor, with the added site a spectator.
  [[nodiscard]] double propagate(const Weight &bra, const Weight &ket, const Branch &out, const Branch &in) const;
  // sum_u A_u B_u^dagger. The two operator embeddings and both site-fusion
  // copies are independent, including for a tensor with repeated weights.
  [[nodiscard]] double contract(const Weight &child, const Branch &bra, const Branch &ket, const Weight &tensor,
                                int ancestor_copy, int site_copy) const;
  [[nodiscard]] double propagate(const Weight &bra, const Weight &ket, const Branch &out, const Branch &in,
                                 const Weight &tensor, int new_copy, int old_copy) const;
  // <bra||[A x B]_C||ket> through mid. B acts first. The A x B -> C
  // embedding is independent of the three matrix-element embeddings.
  [[nodiscard]] double compose(const Weight &bra, const Weight &mid, const Weight &ket,
                               TensorLeg a, TensorLeg b, TensorLeg c, int coupling) const;
  [[nodiscard]] double local_creation(int bra, int ket) const;
  void release_weight_spaces() const;
  [[nodiscard]] Statistics statistics() const;

 private:
  struct Impl;
  std::unique_ptr<Impl> impl;
};

[[nodiscard]] Weight fundamental_weight(int a);
[[nodiscard]] Weight from_dynkin(const Weight &labels, int rank);
[[nodiscard]] std::vector<int> parse_groups(std::string_view text, size_t channels);
[[nodiscard]] size_t fundamental_group(const Weight &weight, const std::vector<int> &groups);
[[nodiscard]] bool valid_name(std::string_view name);
[[nodiscard]] int fermion_sign(const Weight &weight);

} // namespace NRG::Symplectic
#endif
