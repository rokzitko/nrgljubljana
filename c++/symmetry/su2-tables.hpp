// Shared code of the symmetry types whose coefficient tables are generated at run time by SU2Shell (QS, SPSU2, ISO,
// ISO2): conversion of the rows to recalculation tables, and a cache of the coefficients, which depend on the (iso)spins
// of the subspaces and are computed on first use.

#ifndef _su2_tables_hpp_
#define _su2_tables_hpp_

#include <cstddef>
#include <map>
#include <memory>
#include <mutex>
#include <vector>

#include "../su2_shell.hpp"

namespace NRG::SU2Shell {

// Rows <I1||O||Ip> of an operator of the previous sites; the ancestors of the combinations are I.combine(In[i]).
template<typename SC>
[[nodiscard]] RecalcTable<SC> recalc_table(const Shell &shell, const std::vector<Row> &rows, const Invar &I1, const Invar &Ip) {
  const auto ancestor = [&shell](const Invar &I, const std::size_t i) {
    auto anc = I;
    anc.combine(shell.in(i));
    return anc;
  };
  RecalcTable<SC> t;
  t.reserve(rows.size());
  for (const auto &r : rows) t.push_back({r.i1, r.ip, ancestor(I1, r.i1), ancestor(Ip, r.ip), coef_traits<SC>(r.factor)});
  return t;
}

// Rows <I1||f||Ip> of an operator of the added sites
template<typename SC>
[[nodiscard]] RecalcFTable<SC> recalc_ftable(const std::vector<Row> &rows) {
  RecalcFTable<SC> t;
  t.reserve(rows.size());
  for (const auto &r : rows) t.push_back({r.i1, r.ip, coef_traits<SC>(r.factor)});
  return t;
}

// Values computed on first use by make(key); safe for concurrent use (task-parallel loops). The references stay valid
// for the lifetime of the cache.
template<typename Key, typename Value>
class Cache {
   mutable std::mutex mutex;
   mutable std::map<Key, std::shared_ptr<const Value>> values;
 public:
   template<typename F>
   const Value &get(const Key &key, F make) const {
     const std::lock_guard lock(mutex);
     auto &v = values[key];
     if (!v) v = std::make_shared<const Value>(make());
     return *v;
   }
   void clear() {
     const std::lock_guard lock(mutex);
     values.clear();
   }
};

} // namespace NRG::SU2Shell

#endif
