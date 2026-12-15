#ifndef _coef_hpp_
#define _coef_hpp_

#include <cstddef>
#include <ios>
#include <vector>
#include <fstream>
#include <istream>
#include <optional>
#include <stdexcept>

#include "traits.hpp"
#include "matrix-chain.hpp"
#include "params.hpp"
#include "numerics.hpp" // read_vector

namespace NRG {

// Table of Wilson chain coefficients
template <scalar S, typename t_coef = coef_traits<S>>
class coef_table {
private:
  using t_coef_v = std::vector<t_coef>;
  t_coef_v table;
public:
  using t_ndx = typename t_coef_v::size_type;
  // Read values from a stream f
  void read_values(std::istream &f) {
    table = read_std_vector<t_coef>(f, true); // true means the number given is max index, thus len=#+1
  }
  [[nodiscard]] auto coef(const t_ndx n) const {
    my_assert(n < table.size());
    return table[n];
  }
  [[nodiscard]] auto size() const noexcept { return table.size(); }
  // Index of the last coefficient still included in the table
  [[nodiscard]] auto max() const {
    my_assert(table.size() >= 1);
    return table.size()-1;
  }
  void set(const t_ndx n, const t_coef val) {
    if (n+1 > table.size()) table.resize(n+1);
    table[n] = val;
  }
};

// Spin blocks of the coefficient tables. Without spin polarization there is one table per channel. For spin-polarized
// conduction bands (P.polarized) the data file holds the tables of all channels for spin up, followed by those for
// spin down; for the full 2x2 spin structure (P.pol2x2) these are followed by the spin-mixing tables up-down and
// down-up. The number of blocks is P.coeffactor.
enum class SpinBlock : size_t { up = 0, down = 1, updown = 2, downup = 3 };

// One table of discretization coefficients for each channel (and spin block)
template <scalar S, typename t_coef = coef_traits<S>>
class set_of_coef_tables {
private:
  using t_coef_vv = std::vector<coef_table<S>>;
  t_coef_vv tabs;
  size_t nr_channels = 0;
public:
  using t_ndx = typename coef_table<S>::t_ndx;
  using t_ch = typename t_coef_vv::size_type;
  [[nodiscard]] auto nr_tabs() const { return tabs.size(); }
  // Read the tables of 'channels' channels for each of 'blocks' spin blocks
  void resize(const t_ch channels, const t_ch blocks = 1) {
    nr_channels = channels;
    tabs.resize(channels * blocks);
  }
  void read(std::istream &fdata, const t_ch channels, const t_ch blocks = 1) {
    resize(channels, blocks);
    for (auto &i : tabs) i.read_values(fdata);
  }
  // Table number of channel ch in spin block b
  [[nodiscard]] t_ch index(const t_ch ch, const SpinBlock b) const {
    const auto alpha = ch + static_cast<t_ch>(b) * nr_channels;
    my_assert(ch < nr_channels && alpha < tabs.size());
    return alpha;
  }
  // Coefficient of table number alpha (the channel, if there is a single spin block)
  [[nodiscard]] auto operator()(const t_ndx N, const t_ch alpha) const {
    my_assert(alpha < tabs.size());
    return tabs[alpha].coef(N);
  }
  [[nodiscard]] auto operator()(const t_ndx N, const t_ch ch, const SpinBlock b) const { return tabs[index(ch, b)].coef(N); }
  [[nodiscard]] auto max(const t_ch alpha) const {
    my_assert(alpha < tabs.size());
    return tabs[alpha].max();
  }
  [[nodiscard]] auto size(const t_ch alpha) const { // number of coefficients in table alpha (may be 0)
    my_assert(alpha < tabs.size());
    return tabs[alpha].size();
  }
  void set(const t_ndx N, const t_ch alpha, const t_coef val) { // used in tridiag.hpp
    my_assert(alpha < tabs.size());
    tabs[alpha].set(N, val);
  }
};

template <scalar S>
class Coef {
private:
  const Params &P;

public:
  explicit Coef(const Params &P_) : P(P_) {}

  using t_ndx = typename set_of_coef_tables<S>::t_ndx;
  using t_ch  = typename set_of_coef_tables<S>::t_ch;

  std::optional<MatrixChain::Chain> matrix_chain;

  set_of_coef_tables<S> xi;   // f^dag_N f_N+1 terms
  set_of_coef_tables<S> zeta; // f^dag_N f_N terms

  // channel-mixing chains
  set_of_coef_tables<S> xiR;
  set_of_coef_tables<S> zetaR;

  // superconducting chains
  set_of_coef_tables<S> delta; // f^dag_up,N f^dag_down,N terms
  set_of_coef_tables<S> kappa; // f^dag_N f^dag_down,N+1 terms

  // star-representation coefficients
  set_of_coef_tables<S> ep, em;   // e_n coefficients
  set_of_coef_tables<S> u0p, u0m; // u_{0,m} coefficients

  // Spin-resolved coefficients (P.polarized, P.pol2x2) are accessed as xi(N, ch, SpinBlock::down), etc.
};

} // namespace

#endif
