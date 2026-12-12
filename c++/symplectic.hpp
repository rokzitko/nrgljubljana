#ifndef NRG_SYMPLECTIC_HPP
#define NRG_SYMPLECTIC_HPP

#include <array>
#include <compare>
#include <cstddef>
#include <map>
#include <memory>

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

  // The factors exclude spin, the reduced local fermion, and the fermionic
  // string. Hopping takes creation on the ancestor and annihilation on the site.
  [[nodiscard]] double hopping(const Weight &child, const Branch &bra, const Branch &ket) const;
  [[nodiscard]] double end(const Weight &bra, const Weight &ket, const Branch &out, const Branch &in) const;
  // Fundamental tensor acting on the ancestor, with the added site a spectator.
  [[nodiscard]] double propagate(const Weight &bra, const Weight &ket, const Branch &out, const Branch &in) const;
  [[nodiscard]] double local_creation(int bra, int ket) const;
  void release_weight_spaces() const;
  [[nodiscard]] Statistics statistics() const;

 private:
  struct Impl;
  std::unique_ptr<Impl> impl;
};

[[nodiscard]] Weight fundamental_weight(int a);
[[nodiscard]] int fermion_sign(const Weight &weight);

} // namespace NRG::Symplectic
#endif
