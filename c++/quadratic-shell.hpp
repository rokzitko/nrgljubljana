#ifndef _quadratic_shell_hpp_
#define _quadratic_shell_hpp_

#include <array>
#include <compare>
#include <map>
#include <memory>
#include <mutex>
#include <string_view>
#include <vector>

#include "matrix-chain.hpp"

namespace NRG::AbelianShell { class Shell; }
namespace NRG::SU2Shell { class Shell; }

namespace NRG::MatrixChain {

enum class Term { number, create_pair, annihilate_pair, hop, anomalous_hop };

struct Row {
  std::size_t i, j, channel, block;
  double factor;
};

struct RowKey {
  std::array<int, 3> sector{};
  std::size_t parity{}, i{}, j{};
  Term term{};
  auto operator<=>(const RowKey &) const = default;
};

class ShellCache {
  mutable std::mutex mutex;
  mutable std::map<RowKey, std::shared_ptr<const std::vector<Row>>> cache;
 public:
  template<typename Shell>
  const std::vector<Row> &rows(const Shell &shell, std::string_view symmetry, const RowKey &key) const {
    const std::lock_guard lock(mutex);
    auto &entry = cache[key];
    if (!entry) entry = std::make_shared<const std::vector<Row>>(make_rows(shell, symmetry, key));
    return *entry;
  }
 private:
  static std::vector<Row> make_rows(const AbelianShell::Shell &shell, std::string_view symmetry, const RowKey &key);
  static std::vector<Row> make_rows(const SU2Shell::Shell &shell, std::string_view symmetry, const RowKey &key);
};

} // namespace NRG::MatrixChain

#endif
