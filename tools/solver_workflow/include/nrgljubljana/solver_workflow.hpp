#ifndef NRGLJUBLJANA_SOLVER_WORKFLOW_HPP
#define NRGLJUBLJANA_SOLVER_WORKFLOW_HPP

#include <string>

namespace NRG::Workflow {

inline constexpr unsigned workflow_api_version = 5;

enum class Branch { positive, negative };

struct DiscretizationOptions {
  std::string calculation_directory;
  std::string parameter_file = "param";
  Branch branch = Branch::positive;
  bool integral = true;
};

// Existing calculation directory required. Relative input paths are resolved there.
// integral=true overrides f_method; false retains the parameter/CLI default.
void discretize(const DiscretizationOptions &);
void discretize(const DiscretizationOptions &, const std::string &diagnostic_file);

struct InitializerOptions {
  std::string calculation_directory;
  std::string parameter_file = "param";
  std::string template_directory = "template";
  unsigned nmax = 0;
};

struct InitializerResult {
  std::string data_file;
  double ground_energy;
};

// nmax is required, already resolved by the caller, in [1,998]. The solver's
// parameter file is never modified. data_file is the absolute published path.
InitializerResult instantiate(const InitializerOptions &);
InitializerResult instantiate(const InitializerOptions &, const std::string &diagnostic_file);

struct SeedOptions {
  std::string calculation_directory;
};

struct SeedResult {
  std::string data_file;
};

// nrginit++ on the parameter file param of calculation_directory, with the model files it names there: writes data
// (and dhdz.in with adaptive_broadening), or data.in and its companion matrices with options=GENERATE_TEMPLATE.
// data_file is the absolute path of data, or of data.in for a template.
SeedResult generate_seed(const SeedOptions &);
SeedResult generate_seed(const SeedOptions &, const std::string &diagnostic_file);

void solve(const std::string &calculation_directory, const std::string &absolute_scratch_directory);
void solve(const std::string &calculation_directory, const std::string &absolute_scratch_directory, const std::string &diagnostic_file);

// A nonempty diagnostic_file exclusively creates a combined stdout/stderr log
// (C and C++), resolved against calculation_directory before any CWD change.
// Its parent must exist; existing files/symlinks are rejected, never truncated.
// Empty paths and the original overloads retain the caller's stream routing.
// Redirection is process-wide, scoped inside the workflow guard, and restored
// on success and exceptions. It does not make concurrent host I/O safe.

// Calls are serialized, not generally thread-safe. The host must not overlap
// other solver/GSL operations, changes to GMP defaults or stream formatting, or
// any CWD-dependent I/O. CWD, GMP defaults and cout/cerr formatting are restored
// on success and exceptions; the caller's directory must remain accessible.
// Diagnostics may be emitted. See solver-workflow.md for supported modes.

} // namespace NRG::Workflow

#endif
