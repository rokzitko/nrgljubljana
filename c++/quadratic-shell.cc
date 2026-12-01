#include "quadratic-shell.hpp"

#include "su2_shell.hpp"

namespace NRG::MatrixChain {
namespace {

using AbelianShell::Spin;
using SU2Shell::Qn;

Spin spin(std::size_t mode) { return mode % 2 == 0 ? Spin::up : Spin::down; }

AbelianShell::Operator local_operator(Term term, std::size_t i, std::size_t j, bool spinless) {
  const auto si = spinless ? Spin::up : spin(i), sj = spinless ? Spin::up : spin(j);
  const auto ci = spinless ? i : i / 2, cj = spinless ? j : j / 2;
  using namespace AbelianShell;
  if (term == Term::number) return product(cdag(ci, si), c(cj, sj));
  if (term == Term::create_pair) return product(cdag(ci, si), cdag(cj, sj));
  return product(c(cj, sj), c(ci, si));
}

struct TensorComponent {
  std::size_t channel, block;
  Qn rank, projection;
  double coefficient = 1.;
};

// Existing Opch blocks already decompose the physical creation operators into
// symmetry tensors. In a mirror basis the channel block contains both parities,
// distinguished by the ancestor sectors (and by the staggered ISO2LR rule).
std::vector<TensorComponent> creation_components(std::string_view sym, std::size_t mode) {
  const auto ch = mode / 2;
  const int sz = mode % 2 == 0 ? 1 : -1;
  const int tz = 1 - static_cast<int>(ch);
  if (sym == "QJ") {
    std::vector<TensorComponent> result;
    for (const int twice_j : {1, 3}) {
      const auto coefficient = SU2Shell::clebsch_gordan(2, 2*tz, 1, sz, twice_j, 2*tz+sz);
      if (coefficient != 0) result.push_back({std::size_t((twice_j-1)/2), 0, {twice_j}, {2*tz+sz}, coefficient});
    }
    return result;
  }
  if (sym == "QST") return {{0, 0, {1, 2}, {sz, 2*tz}}};
  if (sym == "QSTZ") return {{0, 0, {1, 0}, {sz, tz}}};
  if (sym == "QSZTZ") return {{0, 0, {}, {sz, tz}}};
  if (sym == "DBLQSZ") return {{ch, 0, {}, {int(ch==0), int(ch==1), sz}}};
  if (sym == "DBLSU2" || sym == "DBLISOSZ") {
    const Qn rank{int(ch==0), int(ch==1)};
    auto projection = rank;
    if (sym == "DBLISOSZ") projection[2] = sz;
    return {{ch, sym == "DBLSU2" ? mode % 2 : 0, rank, projection}};
  }
  if (sym == "SU2") return {{ch, mode % 2, {1}, {1}}};
  if (sym.starts_with("ISO")) {
    const bool axial = sym.starts_with("ISOSZ");
    return {{ch, 0, {1, !axial}, {1, sz}}};
  }
  if (sym == "QSZLR" || sym == "SPU1LR") return {{ch, 0, {}, {sz}}};
  return {{ch, 0, {1}, {sz}}}; // QS, SPSU2, QSLR, SPSU2LR
}

bool onsite(Term term) { return term != Term::hop && term != Term::anomalous_hop; }

} // namespace

std::vector<Row> ShellCache::make_rows(const AbelianShell::Shell &shell, std::string_view symmetry, const RowKey &key) {
  std::vector<Row> result;
  const bool spinless = shell.spinless();
  if (onsite(key.term)) {
    for (const auto &[i,j,value] : shell.entries(local_operator(key.term, key.i, key.j, spinless), true))
      result.push_back({i,j,0,0,value.real()});
  } else {
    const auto site_spin = spinless ? Spin::up : spin(key.i);
    const auto site_channel = spinless ? key.i : key.i / 2;
    const auto channel = spinless ? key.j : key.j / 2;
    const auto block = symmetry == "U1" ? key.j % 2 : (symmetry == "P" || symmetry == "PP" || symmetry == "NONE") ? 1-key.j%2 : 0;
    const auto op = key.term == Term::hop ? AbelianShell::c(site_channel, site_spin) : AbelianShell::cdag(site_channel, site_spin);
    for (const auto &[i,j,value] : shell.hop_cr(op))
      result.push_back({i,j,channel,block,value});
  }
  return result;
}

std::vector<Row> ShellCache::make_rows(const SU2Shell::Shell &shell, std::string_view symmetry, const RowKey &key) {
  std::vector<Row> result;
  if (onsite(key.term)) {
    for (const auto &[i,j,value] : shell.site_scalar(local_operator(key.term, key.i, key.j, false)))
      if (i <= j) result.push_back({i,j,0,0,value});
  } else {
    const auto &op = key.term == Term::hop ? shell.c(key.i/2, spin(key.i)) : shell.cdag(key.i/2, spin(key.i));
    for (const auto &[channel, block, rank, projection, coefficient] : creation_components(symmetry, key.j))
      for (const auto &[i,j,value] : shell.coupling({{projection, coefficient, &op}}, rank, key.sector))
        result.push_back({i,j,channel,block,value});
  }
  return result;
}

} // namespace NRG::MatrixChain
