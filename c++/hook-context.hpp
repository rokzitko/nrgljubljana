#ifndef NRG_HOOK_CONTEXT_HPP
#define NRG_HOOK_CONTEXT_HPP

#include "symmetry.hpp"
#include <functional>
#include <set>

namespace NRG {

struct TruncationDecision {
  size_t target = 0;    // nominal multiplet count, capped at available levels
  size_t safeguard = 0; // additional ranks traversed by the actual safeguard loop
};

template<scalar S> struct ShellContext {
  const Step &step;
  const Params &params;
  const Symmetry<S> &symmetry;
  const Stats<S> &stats;
  const DiagInfo<S> &diag;
  const SubspaceStructure &structure;
};

template<scalar S> struct SpectrumContext : ShellContext<S> {
  const DiagInfo<S> *all_values;       // additional values-only pass, if performed
  const TruncationDecision *decision; // null when replaying a checkpoint
};

template<scalar S> struct OperatorContext : ShellContext<S> {
  const Operators<S> &operators;
  bool kept_only;
};

template<scalar S> struct Hooks {
  std::set<std::pair<std::string, std::string>> requested; // (tensor family, seed name)
  std::function<void(const SpectrumContext<S> &)> spectrum_ready;
  std::function<void(const OperatorContext<S> &)> operators_recalculated;
  std::function<void()> finish;
};

} // namespace NRG
#endif
