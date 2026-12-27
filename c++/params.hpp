// params.hpp - Parameter parsing
// Copyright (C) 2009-2022 Rok Zitko

#ifndef _param_hpp_
#define _param_hpp_

#include <cstddef>
#include <cstdint>
#include <array>
#include <fstream>
#include <iomanip>
#include <ios>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <regex>
#include <sstream>
#include <ostream>
#include <utility>
#include <list>
#include <string>
#include <string_view>
#include <stdexcept>
#include <cmath>
#include <algorithm>
#include <cctype>
#include <filesystem>
#include <vector>

#include <boost/archive/binary_iarchive.hpp>
#include <boost/archive/binary_oarchive.hpp>
#include <boost/range/irange.hpp>
#include <boost/uuid/uuid_serialize.hpp>

#include <fmt/format.h>

#include "misc.hpp" // contains, from_string, is_stdout_redirected, parsing code
#include "mult_backend.hpp"
#include "workdir.hpp"
#include "h5.hpp"
#include "symmetry_traits.hpp"
#include "invar.hpp"

#include <boost/serialization/map.hpp>
#include <boost/serialization/string.hpp>

namespace NRG {

using namespace std::string_literals;

inline auto to_lower(std::string value) {
  std::transform(value.begin(), value.end(), value.begin(), [](const unsigned char c) { return static_cast<char>(std::tolower(c)); });
  return value;
}

inline constexpr std::uint64_t checkpoint_fingerprint_offset_basis = 14695981039346656037ULL;
inline constexpr std::uint64_t checkpoint_fingerprint_prime = 1099511628211ULL;

// FNV-1a fingerprint of an input file, used by checkpoints and derivative data.
inline std::uint64_t checkpoint_file_fingerprint(const std::string &filename) {
  auto fingerprint = checkpoint_fingerprint_offset_basis;
  auto input = safe_open_for_reading(filename, true);
  std::array<char, 8192> buffer{};
  while (input) {
    input.read(buffer.data(), static_cast<std::streamsize>(buffer.size()));
    for (std::streamsize i = 0; i < input.gcount(); i++) {
      fingerprint ^= static_cast<unsigned char>(buffer[static_cast<size_t>(i)]);
      fingerprint *= checkpoint_fingerprint_prime;
    }
  }
  if (input.bad() || !input.eof()) throw std::runtime_error(fmt::format("Error reading {} while fingerprinting checkpoint inputs", filename));
  return fingerprint;
}

// Checkpoint directory written by another calculation, read by TDNRG (the run with the initial Hamiltonian). Its files
// are not tied to the fingerprints of the current run; instead all files must come from one calculation, identified
// by the fingerprints of the first file read.
struct ForeignCheckpoint {
  std::string dir;
  std::uint64_t param_fingerprint = 0;
  std::uint64_t data_fingerprint = 0;
  bool identified = false;
  void identify(const std::uint64_t param_fp, const std::uint64_t data_fp, const std::string &filename) {
    if (!identified) {
      param_fingerprint = param_fp;
      data_fingerprint = data_fp;
      identified = true;
    } else if (param_fp != param_fingerprint || data_fp != data_fingerprint) {
      throw std::runtime_error(fmt::format("Checkpoint {} belongs to a different calculation than the other files in {}", filename, dir));
    }
  }
  [[nodiscard]] std::string filename(const std::string &prefix, const size_t N) const { return dir + "/" + prefix + std::to_string(N); }
};

enum class RUNTYPE { NRG, DMNRG }; // First or second sweep? Used in class Step.

inline const auto fn_rho {"rho"s};
inline const auto fn_rhoGS {"rhogs"s}; // unperturbed ground-state density matrix for a local TDNRG preparation
inline const auto fn_rhoFDM {"rhofdm"s};
inline const auto fn_rhoDD {"rhodd"s}; // discarded-state weights of the full density matrix, written by tdnrg=initial
#ifdef NDEBUG
inline const auto default_checkrho {"false"s};
#else
inline const auto default_checkrho {"true"s};
#endif

// Base class for parameter containers
// XXX C++20: std::string may be constexpr
class parambase {
 protected:
   std::string keyword;
   std::string desc;
 public:
   parambase(const std::string &keyword_, const std::string &desc_) : keyword(keyword_), desc(desc_) {};
   virtual ~parambase() = default;
   virtual void set_str(const std::string &new_value) = 0;
   virtual void dump(std::ostream &F = std::cout) = 0;
   virtual void h5save(H5Easy::File &file, std::string path) = 0;
   [[nodiscard]] virtual std::string value_str() const = 0; // current value, with full precision for doubles
   [[nodiscard]] virtual bool is_supplied() const noexcept = 0;
   [[nodiscard]] auto getkeyword() const noexcept { return keyword; }
   [[nodiscard]] auto getdesc() const noexcept { return desc; }
};

// Templated specialized classes for various storage types (int, double, string, bool)
template <typename T>
class param : public parambase {
 private:
   T data;
   bool is_default = true;
  public:
   // Constructor: keyword is a CASE SENSITIVE name of the parameter, desc is at this time used as in-line
   // documentation and default_value is a string containing a default value which is immediately parsed.
   // allparams is the list of all parameters.
   param(const std::string &keyword, const std::string &desc, const std::string &default_value, std::list<parambase*> &allparams) :
     parambase(keyword, desc) {
       data = from_string<T>(default_value);
       for (const auto &i : allparams)
         if (i->getkeyword() == keyword) throw std::runtime_error("param class internal error: keyword conflict.");
       allparams.push_back(this);
     }
   void dump(std::ostream &F = std::cout) override {
     F << keyword << "=" << data << (!is_default ? " *" : "") << std::endl;
   }
   void h5save(H5Easy::File &file, std::string path) override {
     h5_dump_scalar(file, path + "/" + keyword, data);
   }
   [[nodiscard]] std::string value_str() const override {
     std::ostringstream s;
     s << std::boolalpha << std::setprecision(std::numeric_limits<double>::max_digits10) << data;
     return s.str();
   }
   [[nodiscard]] bool is_supplied() const noexcept override { return !is_default; }
   // This line enables to access parameters using an object as a rvalue
   [[nodiscard]] inline operator const T &() const noexcept { return data; }
   [[nodiscard]] inline T value() const noexcept { return data; }
   [[nodiscard]] bool supplied() const noexcept { return !is_default; }
   void set_str(const std::string &new_value) override { // used in parser
     try {
       data = from_string<T>(new_value);
     } catch (const std::exception &e) {
       throw std::runtime_error("Invalid parameter " + keyword + ": " + e.what());
     }
     is_default = false;
   }
   param & operator= (const T newdata) noexcept { data = newdata; return *this; }
   [[nodiscard]] bool operator== (const T &b) const noexcept { return data == b; }
};

// CONVENTION: parameters that are user configurable are declared as param<T>, other parameters (set at runtime) are
// defined as basic types T.

// Interfacing:
// S = solver, C = constructor, L = low-level, * = hide (deprecated & experimental)
// //! lines define parameters that are only used in the high-level interface

class Params {
 private:
  std::list<parambase *> all; // Container for all parameters
  std::optional<double> floquet_omega_value;
  std::optional<std::pair<double, double>> floquet_mode_bounds_value;

 public:
  std::unique_ptr<Workdir> workdir;
  std::map<std::string, std::string> extra_params;

  param<std::string> symtype{"symtype", "Symmetry type", "", all}; // S

  // *************************************************************
  // Parameters controlling discretization scheme and Wilson chain

  param<double> Lambda{"Lambda", "Logarithmic discretization parameter", "2.0", all}; // S

  // Discretization scheme: Y)oshida-Whitaker-Oliveira, C)ampo-Oliveira, Z)itko-Pruschke
  param<std::string> discretization{"discretization", "Discretization scheme", "Z", all}; // N

  // Twist parameter for the mesh. See Yoshida, Whitaker, Oliveira PRB 41 9403 1990
  param<double> z{"z", "Parameter z in the logarithmic discretization", "1.0", all}; // N

  //! param<int> Nz {"Nz", "Number of discretization meshes", "1", all}; // S
  //! param<double> xmax {"xmax", "Largest x in discretization ODE solver", "20", all}; // S

  // Support of the hybridisation function, [-bandrescale:bandrescale]. The automatic rescaling is implemented as
  // follows: 1. The spectral function is rescaled on the x-axis by 1/bandrescale and on the y-axis by bandrescale.
  // 2. The Wilson chain coefficients of the band discretized on [-1:1] are scaled by bandrescale. Imported tables
  // (tri=manual, chain_file) are already in the units of the model parameters and are not scaled again. 3. In the data
  // file, all eigenvalues are reduced by the factor of bandrescale. 4. In the NRG code, the current scale is multiplied
  // by bandrescale in function SCALE(N).
  param<double> bandrescale{"bandrescale", "Band rescaling factor", "1.0", all}; // C

  // If polarized=true, the Wilson chain depends on the spin.
  param<bool> polarized{"polarized", "Spin-polarized Wilson chain", "false", all}; // N

  // If pol2x2=true for symtype=U1, the hybridisation function (and
  // thus Wilson chain) depends on two spin indexes, i.e., it is
  // described by a full 2x2 matrix in the spin space.
  param<bool> pol2x2{"pol2x2", "2x2 spin structure in Wilson chain", "false", all}; // N

  // Support for channel-mixing terms in the Wilson chain
  // (implemented for QS and QSZ symmetry types)
  param<bool> rungs{"rungs", "Channel-mixing terms in Wilson chain", "false", all}; // N

  // Length of the Wilson chain. The number of iterations ise determined either by Nmax or, if Tmin>0, by the lowest
  // temperature(=energy) scale still considered, Tmin. In other words, if Tmin>0, the parameter Nmax is recomputed
  // so that T at the Nmax-th iteration is equal or higher than the minimal temperature Tmin. NOTE: step.ndxN runs
  // from 0 to Nmax-1 (including), while the Wilson chain coefficient indexes run from 0 to Nmax (due to the
  // inclusion of the zero-th site of the Wilson chain).
  size_t Nmax = 0; // 0 means non-initialized.

  //! param<double> Tmin {"Tmin", "Lowest scale on the Wilson chain", "1e-4", all}; // S

  param<std::string> chain_file{"chain_file", "Matrix Wilson chain input file", "", all};

  // If tri=cpp, we do the tridiagonalisation in the C++ part of the
  // code. In other cases, we make use of external tools or Mathematica.
  param<std::string> tri{"tri", "Tridiagonalisation approach", "rkpw", all};              // N
  param<std::string> tridiag_method{"tridiag_method", "C++ scalar chain backend (lanczos|rkpw)", "rkpw", all}; // N
  param<size_t> preccpp{"preccpp", "GMP Lanczos bits (automatic minimum 4096; unused by rkpw)", "4096", all}; // N

  // ************************
  // NRG iteration parameters

  param<std::string> diag{"diag", "Eigensolver routine (dsyev|dsyevd|dsyevr|zheev|zheevd|zheevr|cuda|cuda_dsyevd|cuda_zheevd|default)", "default", all}; // N
  param<bool> saveram{"saveram", "Use minimal documented LAPACK workspace sizes", "false", all}; // N
  // If dsyevd or zheevd fail to converge (LAPACK INFO > 0), the block is diagonalised again with dsyev or zheev. This
  // requires a copy of each block during its diagonalisation; diag_fallback=false avoids the copy.
  param<bool> diag_fallback{"diag_fallback", "Retry with dsyev/zheev if dsyevd/zheevd fail to converge", "true", all}; // N
  // With diag=cuda, blocks of dimension below cuda_min_dim are diagonalised on the CPU (dsyevd, zheevd).
  param<size_t> cuda_min_dim{"cuda_min_dim", "Smallest block dimension diagonalised on the GPU", "512", all}; // N
  param<std::string> mult{"mult", "Matrix multiply backend (blas|cuda)", "blas", all}; // N

  // For partial diagonalisation routines (dsyevr, zheevr), diagratio controls the fraction of the eigenspectrum that
  // we compute (at least; more if the truncation requires them, see DiagParams).
  param<double> diagratio{"diagratio", "Ratio of eigenstates computed in partial diagonalisation", "1.0", all}; // N

  // Truncation parameters. If keepenergy>0.0, then the cut-off
  // energy truncation scheme will be used. Parameter 'keep' is then
  // used to cap the maximum number of states. If 'keepmin' is set to
  // a positive value, it will ensure that a chosen minimal number of
  // states is always kept. If only 'keep' is supplied, the energy cutoff
  // is disabled and 'keep' is the number of states, see validate().
  param<size_t> keep{"keep", "Maximum number of states to keep at each step", "10000", all};   // S
  param<double> keepenergy{"keepenergy", "Cut-off energy for truncation", "10.0", all};        // S
  param<size_t> keepmin{"keepmin", "Minimum number of states to keep at each step", "0", all}; // S
  param<std::string> keepall{"keepall", "Keep all states at certain iterations", "", all};

  // Safeguard feature: keep more states in case of a near degeneracy
  // near the truncation cutoff. This prevents to truncate in the
  // middle of a (near-)degenerate cluster of states, leading to
  // unphysical effects. Disabled if set to 0, otherwise keeps states
  // that differ at most by P.safeguard.
  param<double> safeguard{"safeguard", "Additional states to keep in case of a near degeneracy", "1e-5", all}; // N
  param<size_t> safeguardmax{"safeguardmax", "Maximal number of additional states", "200", all};               // N

  // Fix artificial splitting of states due to floating point
  // round-off. Note that the use of this feature with large value of
  // epsilon may be dangerous. (The default conservative value of
  // 1e-15 cures differences in the 2-3 least significant bits.)
  param<double> fixeps{"fixeps", "Threshold value for eigenvalue splitting corrections", "1e-15", all}; // N

  param<bool> floquet{"floquet", "Energies are actually Floquet quasi-energies", "false", all};

  // ******************************************************
  // Physical temperature for finite-temperature quantities. There is no default temperature: zero means that T is not set.
  param<double> T{"T", "Temperature k_B T, in the energy units of the model parameters", "0", all}; // S

  // \bar{\beta}, defines the effective temperature for computing the
  // thermodynamic quantities at iteration N. See Krishna-Murthy,
  // page 1009. The default value is 1.0, which is somewhat large,
  // but it is a safer default compared to 0.46 that requires large
  // truncation cutoff energy to obtain converged results.
  param<double> betabar{"betabar", "Parameter \\bar{\\beta} for thermodynamics", "1.0", all}; // N

  // *************************************************************
  // Parameters controlling the problem and quantities of interest

  //! param<std::string> problem {"problem", "Model considered (templated)", "SIAM", all}; // C

  // List of operators being considered
  param<std::string> ops{"ops", "Operators to be calculated", "", all}; // S

  // Dynamical quantities of interest
  param<std::string> specs{"specs", "Spectral functions (singlet ops) to compute", "", all};           // S
  param<std::string> specd{"specd", "Spectral functions (doublet ops) to compute", "", all};           // S
  param<std::string> spect{"spect", "Spin tensor response pairs to compute", "", all};                 // S
  param<std::string> specq{"specq", "Spectral functions (quadruplet ops) to compute", "", all};        // S
  param<std::string> specot{"specot", "Spectral functions (orbital triplet ops) to compute", "", all}; // S

  // Recalculate each doublet operator only for the transfers of quantum numbers that are present in its seed (QSTZ:
  // orbital transfer; QSZTZ: joint spin and orbital transfer). Other symmetry types ignore it. See doublet_transfer.hpp.
  param<bool> doublet_transfer_mask{"doublet_transfer_mask", "Restrict doublet recalculation to the transfers in their seeds", "false", all}; // N

  // Calculation of the temperature-dependent conductance G(T) &
  // first and second moment of A(w)(-df/dw), which are related to
  // the thermopower and the heat conductance.
  param<std::string> specgt{"specgt", "Conductance curves to compute", "", all};  // S
  param<std::string> speci1t{"speci1t", "I_1 curves to compute", "", all};        // S
  param<std::string> speci2t{"speci2t", "I_2 curves to compute", "", all};        // S
  param<double> gtp{"gtp", "Parameter p for G(T) calculations", "0.7", all}; // N

  // Calculation of the temperature-depenedent susceptibility chi(T)
  param<std::string> specchit{"specchit", "Susceptibilities to compute", "", all};      // S
  param<double> chitp{"chitp", "Parameter p for chi(T) calculations", "1.0", all}; // N

  // If chitp_ratio>0, chitp=chitp_ratio/betabar.
  param<double> chitp_ratio{"chitp_ratio", "Determine p from betabar", "-999", all}; // *

  // **************
  // NRG algorithms

  // Calculate finite-temperature spectral functions using Costi,
  // Hewson, Zlastic approach.
  param<bool> finite{"finite", "Perform Costi-Hewson-Zlatic finite-T calculation", "false", all}; // N

  // Perform DMNRG spectral function calculation. W. Hofstetter,
  // Phys. Rev. Lett. 85, 1508 (2000).
  param<bool> dmnrg{"dmnrg", "Perform DMNRG (density-matrix NRG) calculation", "false", all}; // S

  // Perform complete-Fock-space calculation. R. Peters, T. Pruschke,
  // F. B. Anders, Phys. Rev. B 74, 245114 (2006)
  param<bool> cfs{"cfs", "Perform CFS (complete Fock space) calculation", "false", all}; // S

  // Support for calculating greater and lesser correlation functions
  param<bool> cfsgt{"cfsgt", "CFS greater correlation function", "false", all}; // N
  param<bool> cfsls{"cfsls", "CFS lesser correlation function", "false", all};  // N

  // Perform full-density-matrix NRG calculation. Weichselbaum, J. von Delft, PRL 99 076402 (2007).
  param<bool> fdm{"fdm", "Perform FDM (full-density-matrix) calculation", "false", all}; // S
  param<bool> fdm_sqrt{"fdm_sqrt", "Experimental square-root density contraction for fermionic FDM spectra", "false", all};
  param<double> fdm_cutoff{"fdm_cutoff", "FDM shell-weight cutoff for thermodynamics", "1e-16", all}; // N

  // Support for calculating greater and lesser correlation functions
  param<bool> fdmgt{"fdmgt", "FDM greater correlation function?", "false", all}; // N
  param<bool> fdmls{"fdmls", "FDM lesser correlation function?", "false", all};  // N

  // Calculate the expectation value <O>(T) using the FDM algorithm.
  param<bool> fdmexpv{"fdmexpv", "Calculate expectation values using FDM", "false", all}; // S
  // If fdmexpvn is not supplied, it is the first calculated shell, see validate() and validate_after_data_file().
  param<size_t> fdmexpvn{"fdmexpvn", "Iteration where we evaluate expv", "0", all};       // N

  // Dynamical quantity calculations on the Mastubara axis
  param<bool> finitemats{"finitemats", "T>0 calculation on Matsubara axis", "false", all}; // N
  param<bool> dmnrgmats{"dmnrgmats", "DMNRG calculation on Matsubara axis", "false", all}; // S
  param<bool> fdmmats{"fdmmats", "FDM calculation on Matsubara axis", "false", all};       // S
  param<size_t> mats{"mats", "Number of Matsubara points to collect", "100", all};         // S

  // If dm is set to true, density matrices are computed.
  // Automatically enabled when needed (DMNRG, CFS, FDM).
  param<bool> dm{"dm", "Compute density matrixes?", "false", all}; // N

  // Discarded-weight estimate of the truncation error, A. Weichselbaum, Phys. Rev. B 84, 125130 (2011).
  // Stores the unitary checkpoints but does not by itself start the DM-NRG sweep.
  param<bool> discarded_weight{"discarded_weight", "Compute the discarded weight (truncation-error estimate)", "false", all}; // N
  param<size_t> discarded_weight_n0{"discarded_weight_n0", "Number of later shells traced out for the discarded weight", "6", all}; // N
  param<double> discarded_weight_chi{"discarded_weight_chi", "Fraction of the kept-energy range averaged for the discarded weight", "0.05", all}; // N
  // Entanglement spectra -ln(rho_r) of the reduced density matrices of the discarded-weight sweep, written to
  // entanglement/flow.json(l) in the flow format (lowest entanglement_flow levels per shell; 0 disables).
  param<size_t> entanglement_flow{"entanglement_flow", "Number of entanglement levels per shell written to entanglement/flow.jsonl", "0", all}; // N
  param<bool> impurity_entanglement{"impurity_entanglement", "Ground-state entropy of the bare impurity", "false", all}; // N

  // Time-dependent NRG for a quench H_i -> H_f (docs/docs/tdnrg.md). The run with H_i (tdnrg=initial) keeps its
  // unitaries and full density matrices in its checkpoint directory; the run with H_f (tdnrg=final) reads them from
  // tdnrg_initial and computes O(t) for the singlet operators.
  // With tdnrg=local one calculation prepares A rho A^dagger and evolves with the same Hamiltonian.
  param<std::string> tdnrg{"tdnrg", "Role in a TDNRG quench calculation: initial, final or local", "", all}; // N
  param<std::string> tdnrg_initial{"tdnrg_initial", "Checkpoint directory of the tdnrg=initial run", "", all}; // N
  param<std::string> tdnrg_state{"tdnrg_state", "State before a local TDNRG quench: ground or thermal", "ground", all}; // N
  param<std::string> tdnrg_apply{"tdnrg_apply", "Local operator applied at t=0 in a tdnrg=local run", "", all}; // N
  param<double> tdnrg_tmin{"tdnrg_tmin", "Shortest time of the TDNRG output mesh", "0.1", all}; // N
  param<double> tdnrg_tmax{"tdnrg_tmax", "Longest time of the TDNRG output mesh (0: 100 over the last energy scale)", "0", all}; // N
  param<size_t> tdnrg_ppd{"tdnrg_ppd", "TDNRG output times per decade", "20", all}; // N
  param<size_t> tdnrg_bins{"tdnrg_bins", "TDNRG frequency bins per decade", "1000", all}; // N
  param<bool> tdnrg_work{"tdnrg_work", "Quench work distribution and Loschmidt echo in the final TDNRG run", "false", all}; // N
  // Anders and Schiller, PRB 74, 245113 (2006), Eq. (42): the oscillating terms of shell m are damped by
  // exp(-tdnrg_alpha * omega_m * t), with omega_m the energy scale of the shell. 0: no damping.
  param<double> tdnrg_alpha{"tdnrg_alpha", "TDNRG damping exp(-alpha omega_m t) of the terms of shell m", "0", all}; // N
  // Spectral functions A(omega, t) after the quench, for the correlators of doublet operators listed as in specd
  // (e.g. A_d-A_d), at the reference time t = t2 > 0. Weights binned in omega and in the frequency of the time
  // dependence, tdnrg_spec_bins per decade on both axes; written to tdnrg_spec_<name>.bin.
  param<std::string> tdnrg_spec{"tdnrg_spec", "TDNRG spectral functions after the quench (correlators of doublet operators)", "", all}; // N
  param<size_t> tdnrg_spec_bins{"tdnrg_spec_bins", "TDNRG spectral-function bins per decade", "100", all}; // N

  // Estimate of the truncation error of the shell thermodynamics, written to td_truncation.dat.
  param<bool> td_truncation{"td_truncation", "Estimate the truncation error of the thermodynamics (td)", "false", all}; // N

  // Check density-matrix trace normalization. Enabled by default in debug builds, disabled in release builds.
  param<bool> checkrho{"checkrho", "Check density-matrix trace normalization", default_checkrho, all}; // N

  // **************
  // Frequency mesh
  // If broaden_max is not supplied, the default is multiplied by bandrescale, see validate().
  param<double> broaden_max{"broaden_max", "Broadening mesh maximum frequency", "10", all};             // N
  param<double> broaden_min{"broaden_min", "Broadening mesh minimum frequency", "-99.", all};           // N
  param<double> broaden_min_ratio{"broaden_min_ratio", "Auto-tune broaden_min parameter", "3.0", all};  // N
  param<double> broaden_ratio{"broaden_ratio", "Common ration of the geometric sequence", "1.05", all}; // N

  //! param<double> mesh_max {"mesh_max", "Mesh maximum frequency", "10", all}; // C
  //! param<double> mesh_min {"mesh_min", "Mesh minimum frequency", "1e-4", all}; // C
  //! param<double> mesh_ratio {"mesh_ratio", "Common ratio of the geometric sequence", "1.05", all}; // C

  // Broadening parameters. cf. cond-mat/0607497
  param<double> alpha{"alpha", "Width of logarithmic gaussian", "0.3", all};           // S
  param<double> omega0{"omega0", "Smallest energy scale in the problem", "-1.0", all}; // N
  param<double> omega0_ratio{"omega0_ratio", "omega0 = omega0_ratio x T", "1.0", all}; // N
  //! param<double> gamma {"gamma", "Parameter for Gaussian convolution step", "0.2", all}; // S

  // ******************************************************
  // Parameters for fine-grained control of NRG calculation

  // Number of concurrent threads for matrix diagonalisation
  param<int> diagth{"diagth", "Diagonalisation threads", "1", all}; // N

  // Number of threads for the task-parallel loops over independent subspaces, operators, and spectra (operator
  // recalculation, density matrices, spectral functions). Requires application OpenMP (see tasks.hpp).
  param<size_t> taskth{"taskth", "Threads for task-parallel loops (requires application OpenMP)", "1", all}; // N

  // Interleaved diagonalization
  param<bool> substeps{"substeps", "Interleaved diagonalization", "false", all}; // N

  // For "strategy=all", we recompute for the next iteration the
  // matrix elements corresponding to all eigenpairs computed in the
  // diagonalization step. For "strategy=kept", we only recompute
  // those matrix elements that are actually required in the next
  // iteration, i.e. those that correspond to the eigenpairs that we
  // keep after truncation. Note 1: using "strategy=kept" also
  // affects the calculation of thermodynamic and dynamic quantities
  // (in non-CFS algorithms), since the sum over all combinations of
  // states is correspondingly truncated. However, since due to the
  // gain in efficiency with "strategy=kept" we can increase the
  // number of states taken into account, this can be easily
  // compensated since the contributions are weighted with
  // exponentially decreasing Boltzmann factors. Note 2: the backward
  // (density-matrix) sweep of CFS, FDM and TDNRG calculations always
  // uses all eigenpairs. Any value other than "kept" means "all".
  param<std::string> strategy{"strategy", "Recalculation strategy", "kept", all}; // N

  // It is possible to include more than the zero-th site in the
  // initial Wilson chain. This is controlled by parameter Ninit,
  // which is equal to the last f operator index still retained.
  // Ninit < Nmax.
  param<size_t> Ninit{"Ninit", "Initial Wilson chain ops", "0", all}; // N

  // Output real and imaginary parts of calculated correlators (specs).
  param<bool> reim{"reim", "Output imaginary parts of correlators?", "false", all}; // N
  param<double> clip_tol_imag{"clip_tol_imag", "Relative clipping tolerance for imaginary output", "1e-10", all}; // N

  // Number of eigenstates to save in "annotated.dat" per iteration.
  // Use dumpabs=true together with dumpscaled=false to trace total
  // energies of excitations.
  param<size_t> dumpannotated{"dumpannotated", "Number of eigenvalues to dump", "0", all};                      // N
  param<bool> dumpabs{"dumpabs", "Dump in terms of absolute energies", "false", all};                           // N
  // If dumpscaled=true, which is the default, the energy is expressed in units of omega_N (characteristic energy scale
  // of the N-th step of the NRG iteration).
  // dumpscaled and dumpEscale are unrelated: dumpEscale is applied last and in every case (but defaults to 1).
  param<bool> dumpscaled{"dumpscaled", "Dump using omega_N energy units", "true", all};                         // N
  param<double> dumpEscale{"dumpEscale", "Rescale energy in reporting by some value", "1.0", all};
  param<size_t> dumpprecision{"dumpprecision", "Dump with # digits of precision", "8", all};                    // N
  param<bool> dumpgroups{"dumpgroups", "Dump by grouping degenerate states", "true", all};                      // N
  param<double> grouptol{"grouptol", "Energy tolerance for considering two states as degenerate", "1e-6", all}; // N

  // Number of lowest levels (multiplets) per iteration to save in the machine-readable RG-flow files "flow.json"
  // (metadata) and "flow.jsonl" (one record per iteration), read by the flowviewer tool. 0 disables the output.
  param<size_t> dumpflow{"dumpflow", "Number of levels to dump to flow.jsonl", "0", all}; // N

  // Dump diagonal matrix elements of singlet operators. This is
  // particularly useful in the presence of the gap, where the matrix
  // elements are different in the long-chain limit. "dumpdiagonal"
  // matrix elements are saved for each singlet operator. The output
  // goes to the standard output.
  param<size_t> dumpdiagonal{"dumpdiagonal", "Dump diagonal matrix elements", "0", all}; // N

  // Show diagonal matrix elements, per invariant sector, up to N values in each.
  param<size_t> reportdiagonal{"reportdiagonal", "Report diagonal matrix elements", "0", all}; // N
  param<bool> reportdiagonallast{"reportdiagonallast", "Only in the last iteration", "true", all}; // N

  // ********************
  // Binning & broadening

  param<bool> adaptive_broadening{"adaptive_broadening", "Track z derivatives for adaptive spectral broadening", "false", all};
  param<double> adaptive_dz{"adaptive_dz", "Initializer step for differentiating in z", "0.0001", all};
  param<bool> savebins{"savebins", "Save binned (unbroadened) data", "false", all}; // N
  param<bool> broaden{"broaden", "Enable broadening of spectra", "true", all};      // N

  // Overrides for the binning interval limits
  param<double> emin{"emin", "Lower binning limit", "-1.0", all}; // N
  param<double> emax{"emax", "Upper binning limit", "-1.0", all}; // N

  // Number of bins per energy decade for accumulating spectral data
  param<size_t> bins{"bins", "bins/decade for spectral data", "1000", all}; // N

  // If P.accumulation != 0, the accumulation point of the
  // logarithmic mesh will be shifted away from omega=0. This may be
  // used in superconducting cases to get good spectral resolution
  // near the gap edges (cf. T. Hecht et al, JPCM).
  param<double> accumulation{"accumulation", "Shift of the accumulation points for binning", "0.0", all}; // N

  // If P.linstep != 0 (and P.accumulation != 0), a linear mesh
  // will be used in the interval [-accumulation:accumulation]. This
  // may be used to properly resolve the sub-gap peaks (Shiba bound
  // states or resonances).
  param<double> linstep{"linstep", "Bin width for linear mesh", "0", all}; // N

  // *************
  // Peak trimming

  // DISCARD_TRIM is relative value wrt "interval width" between
  // consecutive "bins". A "bin" is trimmed away if its weight is
  // less than (energy_bin(this)-energy_bin(next))*DISCARD_TRIM. This
  // is consistent with the fact that spectral density is spectral
  // weight per interval.
  param<double> discard_trim{"discard_trim", "Peak clipping at the end of the run", "1e-16", all}; // N

  // DISCARD_IMMEDIATELY is relative value wrt peak energy: we clip
  // if peak's weight is lower than energy*DISCARD_IMMEDIATELY.
  param<double> discard_immediately{"discard_immediately", "Peak clipping on the fly", "1e-16", all}; // N

  // ********
  // Patching

  // Parameter that controls the N/N+n patching schemes in non-FDM algorithms
  param<double> goodE{"goodE", "Energy window parameter for patching", "2.0", all}; // N

  // Do N/N+1 patching, rather than N/N+2 which is the default
  param<bool> NN1{"NN1", "Do N/N+1 patching?", "false", all}; // N

  // In N/N+2 patching we can use the information from even
  // iterations (NN2even=true, which is the default) or from odd
  // iterations (NN2even=false).
  param<bool> NN2even{"NN2even", "Use even iterations in N/N+2 patching", "true", all}; // N

  // NN2avg=true is equivalent to averaging results from a
  // NN2even=true and a NN2even=false calculations.
  param<bool> NN2avg{"NN2avg", "Average over even and odd N/N+2 spectra", "false", all}; // N

  // If NNtanh > 0, tanh window function is used instead of linear
  // (i.e. a smooth heap instead of a triangle).
  param<double> NNtanh{"NNtanh", "a in tanh[a(x-0.5)] window function", "0.0", all}; // N

  // **************************
  // Formatting of output files
  param<int> width_td{"width_td", "Widht of columns in 'td'", "16", all};               // N
  param<int> width_custom{"width_custom", "Width of columns in 'custom'", "16", all};   // N
  param<int> prec_td{"prec_td", "Precision of columns in 'td'", "10", all};             // N
  param<int> prec_custom{"prec_custom", "Precision of columns in 'custom'", "10", all}; // N
  param<int> prec_xy{"prec_xy", "Precision of spectral function output", "10", all};    // N

  // Checkpoint-restart functionality. Attempt to restart calculation
  // by reading the "unitary*" files from a previous calculation.
  // Automatically determines the number of files.
  param<bool> resume{"resume", "Attempt restart?", "false", all}; // N
  std::optional<size_t> laststored;                             // has value if stored data is found
  std::uint64_t checkpoint_param_fingerprint = 0;
  std::uint64_t checkpoint_data_fingerprint = 0;
  std::vector<boost::uuids::uuid> checkpoint_generations; // indexed by N; empty for a nonresumable calculation

  /* Fine-grained control over data logging with the following tokens:
   @ - follow the program flow
   0 - functions calls in recalculations, etc. [high-level]
   1 - Floquet: diagonal matrix elements of the mode-number operator
   2 - Floquet: truncation criterion of each state, energies in units of the shell scale
   3 - Floquet: same, energies in the units of the model parameters
   4 - Floquet: eigenvalues after sorting by the criterion
   i - iteration (subspaces list)
   s - dump ancestor subspaces during Hamiltonian matrix building
   e - dump eigenvalues in function diagonalize_h()
   A - eigensolver diagnostics (routine used, matrix size)
   ( - start of each diagonalization, with the scheduler, task and thread numbers
   # - LAPACK workspace sizes
   t - timing for eigensolver routines
   m - dump Hamiltonian matrix of each subspace [very verbose!]
   f - follow recalc_f() [low-level]
   F - matrix elements in recalc_f() [very verbose!]
   r - follow recalc_general() [low-level]
   R - matrix elements in recalc_general() [very verbose!]
   w - calculation of weights w_n
   M - MPI parallelization details
   ! - debug internal variables
   D - DMNRG calculation details
   Y - DMNRG profiling summary
   Z - report the values of different partition functions
   Useful combinations:
    @0 - high-level calculation flow
    is - debug matrix construction
    eAt - debug diagonalisation
    fr - debug recalculation of irreducible matrix elements <||f||>
   OBSOLETE (no output):
   g - follow calc_generic() [low-level]
   H - details about storing unitary matrices to files
   c - details about spectral function calculation [high-level]
   d - eigenvalue computation [low-level]
   T - spectral peak trimming statistics
   * - merging details
   X - show energy clusters in find_clusters()
   $ - Hamiltonian matrix sorting diagnostics

  */
  param<std::string> logstr{"log", "list of tokens to define what to log", "", all}; // N
  param<bool> logall{"logall", "Log everything", "false", all};              // N

  // Sometimes we want to reduce verbosity and just follow basic iteration flow
  param<bool> silent{"silent", "Produce minimal output", "false", all};

  // Returns true if option 'c' is selected for logging
  auto logletter(const char c) const { return logall ? true : contains(logstr, c); }

  // ********************************************
  // Parameters where overrides are rarely needed

  param<bool> done{"done", "Create DONE file?", "true", all};                         // N
  param<bool> calc0{"calc0", "Perform calculations at 0-th iteration?", "true", all}; // N

  // If only dmnrg is enabled, setting lastall=true will force "keeping" all states in the last step and the density
  // matrix will be initialized with all the states. Note that by default this feature is disabled, which is
  // especially appropriate for T->0 calculations.
  param<bool> lastall{"lastall", "Keep all states in the last iteration for DMNRG", "false", all}; // N

  // If lastalloverride=true, then "lastall" is not set to true automatically for full-Fock-space (CFS and FDM)
  // approaches.
  param<bool> lastalloverride{"lastalloverride", "Override automatic lastall setting", "false", all}; // N

  // ******************************************************************
  // Parameters mostly relevant for low-level debugging and RG analysis

  // Store information about subspaces (total, calculated and kept states).
  param<bool> dumpsubspaces{"dumpsubspaces", "Save detailed subspace info", "false", all}; // N

  // Enable dumps of the matrix elements of <f> channel by channel,
  // subspace pair by subspace pair.
  param<bool> dump_f{"dump_f", "Dump <f> matrix elements", "false", all}; // N

  param<bool> dumpenergies{"dumpenergies", "Dump (all) energies to file [energies.nrg]?", "false", all};  // N
  param<bool> dumpcorr{"dumpcorr", "Dump corrected energies to file [energies.nrg]?", "false", all};  // N - new
  param<bool> dumpcrit{"dumpcrit", "Dump criterion values to file [energies.nrg]?", "false", all};  // N - new
  param<bool> dumpstates{"dumpstates", "Dump (all) energies and vectors to file [states.nrg]?", "false", all};  // N - new

  // applies to the output enabled by dumpenergies, dumpcorr, dumpcrit and dumpstates
  param<bool> dumpenergiesunscaled{"dumpenergiesunscaled", "Dump unscaled energies, i.e. no scaled by SCALE(N)", "false", all};

  param<bool> dumpabsenergies{"dumpabsenergies", "Dump (all) absolute energies to file?", "false", all};  // N - new

  // If set to false, the unitary transformation matrix and density
  // matrix files are kept after the calculation.
  param<bool> removefiles{"removefiles", "Remove temporary data files?", "true", all}; // N

  param<bool> checksumrules{"checksumrules", "Check operator sumrules", "false", all}; // N

  param<bool> absolute{"absolute", "Do NRG without any rescaling", "false", all};

  // Parallelization strategy: default, MPI, OpenMP or serial
  param<std::string> diag_mode{"diag_mode", "Parallelization strategy", "default", all};

  param<bool> h5raw{"h5raw", "Store raw data in an HDF5 file", "false", all};
  param<bool> h5all{"h5all", "Store raw data at all steps", "false", all};
  param<bool> h5last{"h5last", "Store raw data at last step", "true", all};
  param<bool> h5ham{"h5ham", "Store Hamiltonian matrices", "false", all};
  param<bool> h5ops{"h5ops", "Store operator matrices", "false", all};
  param<bool> h5vectors{"h5vectors", "Store eigenvectors", "false", all};
  param<bool> h5U{"h5U", "Store eigenvectors U", "false", all};
  param<bool> h5struct{"h5struct", "Store relations between subspaces", "false", all};

  param<std::string> project{"project", "Parity sector of the thermal ensemble", "", all};

  // **********************************
  // Backwards compatibility parameters
  param<bool> data_has_rescaled_energies{"data_has_rescaled_energies", "Rescaled eigenvalues?", "true", all};

  // **************************************************
  // Internal parameters, not under direct user control

  bool pretty_out;         // If true, produce color output using the {fmt} library.
  bool embedded;           // If true, the code is being called as a library from some application, not stand-alone.
  size_t channels = 0;     // Number of channels
  std::vector<int> sp_groups; // Ordered ranks from the grouped symplectic seed
  double bath_exponent{};  // Density of states |omega|^r of the bath, set by instantiate for band=powerlaw
  size_t coeffactor = 0;   // coefchannels = coeffactor * channels (typically coeffactor=1)
  size_t coefchannels = 0; // Number of coefficient sets (typically coefchannels=channels)
  size_t perchannel = 0;   // f-matrices per channel (typically 1)
  size_t combs = 0;        // dimension of new shell Hilbert space, 4 for single-channel, 16 for two-channel, etc.
  size_t Nlen = 0;         // Nlen=Nmax. Length of wn, wnfactor, ZnD and dm vectors.

  // Spin expressed in terms of the spin multiplicity, 2S+1. For SL & SL 3 symmetry types, P.spin is 1. Default value
  // of 2 is valid for all other symmetry types.
  size_t spin = 2;

  // Sets 'channels', then sets 'combs' and related parameters accordingly, depending on the spin of the conduction
  // band electrons. Called from set_symmetry() in mk_sym.hpp
  void set_channels_and_combs(const int channels_) {
    my_assert(channels_ >= 1);
    channels = channels_;
    // Number of tables of coefficients. It is doubled in the case of spin-polarized conduction bands. The first half
    // corresponds to spin-up, the second half to spin-down. It is quadrupled in the case of full 2x2 matrix structure
    // in the spin space.
    if (pol2x2)
      coeffactor = 4;
    else if (polarized)
      coeffactor = 2;
    else
      coeffactor = 1;
    coefchannels = coeffactor * channels;
    perchannel = NRG::perchannel(symtype.value());
    my_assert(perchannel >= 1);
    const auto *traits       = find_symmetry_traits(symtype.value());
    spin                     = traits ? traits->spins : 2;
    const auto statespersite = intpow(2, spin);
    combs                    = !substeps ? intpow(statespersite, channels) : statespersite;
    if (logletter('!'))
      fmt::print("coefchannels={} perchannel={} combs={}", coefchannels, perchannel, combs);
  }

  bool cfs_flags() const noexcept { return cfs || cfsgt || cfsls; }
  bool parity_projection() const noexcept { return project != "" && project != "trivial"; }
  bool fdm_flags() const noexcept { return fdm || fdmgt || fdmls || fdmmats || fdmexpv; }
  bool dmnrg_flags() const noexcept { return dmnrg || dmnrgmats; }
  bool cfs_or_fdm_flags() const noexcept { return cfs_flags() || fdm_flags(); }
  bool dm_flags() const noexcept { return cfs_flags() || fdm_flags() || dmnrg_flags(); }
  // The first setting that requests a quantity at the temperature T, or an empty string
  [[nodiscard]] std::string setting_that_requires_T() const {
    for (const auto *flag : {&finite, &finitemats, &dmnrg, &dmnrgmats, &cfs, &cfsgt, &cfsls, &fdm, &fdmgt, &fdmls, &fdmmats, &fdmexpv})
      if (*flag) return flag->getkeyword() + "=true";
    if (tdnrg_initial_run()) return "tdnrg=initial";
    if (tdnrg_local_thermal()) return "tdnrg_state=thermal";
    return "";
  }
  bool keep_all_states_in_last_step() const noexcept { return lastall || ((cfs_or_fdm_flags() || !tdnrg.value().empty()) && !lastalloverride); }
  bool need_rho() const noexcept { return cfs_flags() || dmnrg_flags(); }
  bool need_rhoFDM() const noexcept { return fdm_flags() || tdnrg_initial_run() || tdnrg_local_thermal(); }
  [[nodiscard]] bool tdnrg_initial_run() const noexcept { return tdnrg.value() == "initial"; }
  [[nodiscard]] bool tdnrg_final_run() const noexcept { return tdnrg.value() == "final"; }
  [[nodiscard]] bool tdnrg_local_run() const noexcept { return tdnrg.value() == "local"; }
  [[nodiscard]] bool tdnrg_local_thermal() const noexcept { return tdnrg_local_run() && tdnrg_state == "thermal"; }
  [[nodiscard]] bool tdnrg_measure() const noexcept { return tdnrg_final_run() || tdnrg_local_run(); }
  // Unitary checkpoints are written for the DM-NRG sweep, for resumable runs and for the discarded weight.
  bool store_unitaries() const noexcept { return dm || resume || discarded_weight_sweep(); }
  // The backward sweep of the discarded weight also provides the entanglement spectra.
  bool discarded_weight_sweep() const noexcept { return discarded_weight || entanglement_flow > 0; }
  // Pairs of operators for which a dynamical correlation function is requested, and algorithms that calculate it. The
  // quantities with the prefixes gt, i1t, i2t and chit need no algorithm.
  [[nodiscard]] bool spectra_requested() const noexcept {
    return specs != "" || specd != "" || spect != "" || specq != "" || specot != "";
  }
  [[nodiscard]] bool spectral_algorithm_selected() const noexcept {
    return finite || finitemats || dmnrg_flags() || cfs_flags() || fdm || fdmgt || fdmls || fdmmats;
  }
  // Real-frequency spectra written as broadened curves
  [[nodiscard]] bool broadened_spectra_requested() const noexcept {
    return broaden && spectra_requested() && (finite || dmnrg || cfs_flags() || fdm || fdmgt || fdmls);
  }
  [[nodiscard]] bool transport_requested() const noexcept {
    return specgt != "" || speci1t != "" || speci2t != "";
  }
  [[nodiscard]] bool susceptibility_requested() const noexcept { return specchit != ""; }
  // Matrix-multiplication backend; validate() restricts mult to blas or cuda
  [[nodiscard]] MultBackend mult_backend() const noexcept { return mult == "cuda" ? MultBackend::cuda : MultBackend::blas; }
  // Threads for parallel_tasks(); the CUDA recalculation backend is used from one thread
  [[nodiscard]] size_t task_threads() const noexcept { return mult_backend() == MultBackend::cuda ? 1 : std::max<size_t>(1, taskth); }
  bool do_recalc_kept(const RUNTYPE &runtype) const noexcept {   // kept: Recalculate using vectors kept after truncation
    return strategy == "kept" && !((cfs_or_fdm_flags() || tdnrg_measure()) && runtype == RUNTYPE::DMNRG);
  }
  bool do_recalc_all(const RUNTYPE &runtype) const noexcept {    // all: Recalculate using all vectors
    return !do_recalc_kept(runtype);
  }

  [[nodiscard]] double floquet_omega() const {
    if (!floquet_omega_value) throw std::logic_error("Floquet Omega has not been validated");
    return floquet_omega_value.value();
  }
  void set_floquet_mode_bounds(const std::pair<double, double> bounds) {
    if (!std::isfinite(bounds.first) || !std::isfinite(bounds.second) || bounds.first > bounds.second)
      throw std::invalid_argument("Invalid Floquet mode-operator bounds");
    floquet_mode_bounds_value = bounds;
  }
  [[nodiscard]] std::pair<double, double> floquet_mode_bounds() const {
    if (!floquet_mode_bounds_value) throw std::logic_error("Floquet mode-operator bounds have not been validated");
    return floquet_mode_bounds_value.value();
  }

  std::map<std::string, std::string> matrix_chain_length_parameters;
  [[nodiscard]] bool matrix_chain_requested() const { return !chain_file.value().empty(); }
  [[nodiscard]] size_t first_iteration() const {
    return matrix_chain_requested() && substeps ? Ninit.value() * channels : Ninit.value();
  }

  // What is the last iteration completed in the previous NRG runs?
  void initialize_checkpointing(const std::string &param_filename = "param", const std::string &data_filename = "data") {
    init_laststored();
    if (!resume) return;
    checkpoint_param_fingerprint = checkpoint_file_fingerprint(param_filename);
    checkpoint_data_fingerprint = checkpoint_file_fingerprint(data_filename);
    if (!matrix_chain_requested() && tri == "cpp" && tridiag_method == "lanczos" && !preccpp.supplied()) {
      // The same star and param file can yield a different chain after a
      // change of automatic precision. Do not mix the two eigensystems.
      checkpoint_param_fingerprint ^= preccpp.value();
      checkpoint_param_fingerprint *= checkpoint_fingerprint_prime;
    }
    if (matrix_chain_requested()) {
      checkpoint_data_fingerprint ^= checkpoint_file_fingerprint(chain_file.value());
      checkpoint_data_fingerprint *= checkpoint_fingerprint_prime;
    }
    if (adaptive_broadening) {
      checkpoint_data_fingerprint ^= checkpoint_file_fingerprint("dhdz.in");
      checkpoint_data_fingerprint *= checkpoint_fingerprint_prime;
    }
    checkpoint_generations.assign(Nmax, boost::uuids::uuid{});
  }

  void init_laststored() {
    laststored = std::nullopt;
    if (workdir->persistent() && !resume)
      throw std::invalid_argument("An exact persistent workdir requires resume=true");
    if (!resume) return;
    if (!workdir->persistent())
      throw std::invalid_argument("resume=true requires an exact persistent workdir; use --checkpoint-dir DIR");

    bool missing_checkpoint = false;
    for (size_t N = first_iteration(); N < Nmax; N++) {
      const auto fn = workdir->unitaryfn(N);
      if (std::filesystem::exists(std::filesystem::symlink_status(fn))) {
        if (missing_checkpoint)
          throw std::runtime_error(fmt::format("Non-contiguous checkpoint sequence: found {} after a missing iteration", fn));
        laststored = N;
      } else {
        missing_checkpoint = true;
      }
    }
    if (laststored)
      std::cout << "Resuming through iteration " << laststored.value() << '.' << std::endl;
    else
      std::cout << "No checkpoints found; starting a new resumable run." << std::endl;
  }

  [[nodiscard]] bool resume_iteration(const size_t N) const noexcept {
    return resume && laststored && N <= laststored.value();
  }

  [[nodiscard]] bool reused_complete_checkpoint_chain() const noexcept {
    return resume && laststored && laststored.value() + 1 == Nmax;
  }

  [[nodiscard]] boost::uuids::uuid checkpoint_parent(size_t N) const {
    if (N == first_iteration()) return {};
    const auto id = checkpoint_generations.at(N - 1);
    if (id.is_nil()) throw std::logic_error("Missing predecessor generation for unitary checkpoint");
    return id;
  }

  [[nodiscard]] boost::uuids::uuid checkpoint_tip() const {
    if (!resume) return {};
    const auto id = checkpoint_generations.at(Nmax - 1);
    if (id.is_nil()) throw std::logic_error("Missing final unitary checkpoint generation");
    return id;
  }

  [[nodiscard]] bool remove_consumed_files() const noexcept { return removefiles && !resume && !tdnrg_initial_run(); }

  void validate() {
    if (adaptive_broadening) {
      if (savebins.supplied() && !savebins)
        throw std::invalid_argument("adaptive_broadening=true requires savebins=true; omit savebins to use the adaptive default.");
      savebins = true;
      if (!std::isfinite(z.value()) || z <= 0.0 || z > 1.0)
        throw std::invalid_argument("Adaptive broadening requires 0 < z <= 1.");
      if (floquet || accumulation != 0.0)
        throw std::invalid_argument("Adaptive broadening requires a static Hamiltonian and accumulation=0.");
      if (!matrix_chain_requested() && (Ninit != size_t(0) || substeps || polarized || pol2x2 || rungs))
        throw std::invalid_argument("Adaptive broadening with legacy coefficients requires a site-zero seed and normal scalar Wilson chains.");
    }
    floquet_omega_value.reset();
    floquet_mode_bounds_value.reset();
    if (floquet) {
      const auto omega = extra_params.find("Omega");
      if (omega == extra_params.end()) throw std::invalid_argument("Floquet calculations require Omega in the [extra] block.");
      try {
        floquet_omega_value = from_string<double>(strip_whitespace(omega->second));
      } catch (const std::exception &) {
        throw std::invalid_argument(fmt::format("Floquet Omega must be a finite positive number, got [{}].", omega->second));
      }
      if (!std::isfinite(floquet_omega_value.value()) || floquet_omega_value.value() <= 0.0)
        throw std::invalid_argument(fmt::format("Floquet Omega must be a finite positive number, got [{}].", omega->second));
      // The outermost replicas have the lowest quasienergies and are discarded at the first shells. They would dominate
      // the full density matrix.
      if (fdm_flags())
        throw std::invalid_argument("floquet=true does not support fdm, fdmgt, fdmls, fdmmats and fdmexpv. Use cfs or dmnrg for spectra and "
                                    "the averages in customfloquet.");
    }
    const auto require_positive = [](const double value, const std::string_view name) {
      if (!std::isfinite(value) || value <= 0.0)
        throw std::invalid_argument(fmt::format("{} must be finite and greater than 0.", name));
    };
    if (T.supplied() || T != 0.0) require_positive(T, "T");
    if (const auto setting = setting_that_requires_T(); T == 0.0 && !setting.empty())
      throw std::invalid_argument(fmt::format("{} requires the temperature: set T in the [param] section. There is no default value.", setting));
    require_positive(betabar, "betabar");
    if (!broaden_max.supplied() && bandrescale != 1.0) broaden_max = 10.0 * bandrescale;
    if (broadened_spectra_requested()) validate_broadening();
    if (transport_requested()) require_positive(gtp, "gtp");
    if (chitp_ratio > 0.0) chitp = chitp_ratio / betabar;
    if (susceptibility_requested()) require_positive(chitp, "Effective chitp");
    if (spectra_requested() && !spectral_algorithm_selected())
      throw std::invalid_argument("specs, specd, spect, specq and specot require an algorithm: set fdm=true, or another one of finite, dmnrg, cfs, "
                                  "cfsgt, cfsls, fdmgt, fdmls, finitemats, dmnrgmats, fdmmats.");
    // The symplectic seeds of instantiate have unscaled energies in both cases.
    if (absolute && data_has_rescaled_energies && !symtype.value().starts_with("SP2K"))
      throw std::invalid_argument("absolute=true requires data_has_rescaled_energies=false. Set it in param and generate data again.");
    if (!std::isfinite(fdm_cutoff.value()) || fdm_cutoff < 0.0)
      throw std::invalid_argument("fdm_cutoff must be finite and non-negative.");
    if (fdm_sqrt) {
      if (!(fdm || fdmgt || fdmls || fdmmats)) throw std::invalid_argument("fdm_sqrt requires an FDM spectrum.");
      // Independent element-wise cuts can destroy positivity of the joint spectral measure.
      if (!discard_immediately.supplied()) discard_immediately = 0.0;
      if (!discard_trim.supplied()) discard_trim = 0.0;
    }
    // Without the linear bins there are no bins between zero and accumulation, and the weight of bound states is misplaced.
    if (accumulation > 0.0 && !(linstep > 0.0))
      throw std::invalid_argument(fmt::format("accumulation={} requires linstep>0, the width of the linear bins between zero and accumulation.",
                                              accumulation.value()));
    if (!std::isfinite(clip_tol_imag.value()) || clip_tol_imag < 0.0)
      throw std::invalid_argument("clip_tol_imag must be finite and non-negative.");
    if (keep.supplied() && !keepenergy.supplied()) keepenergy = -1.0;
    if (!fdmexpvn.supplied()) fdmexpvn = Ninit.value();
    if (keep <= 1) throw std::invalid_argument(fmt::format("keep={} is too small; keep must be at least 2.", keep.value()));
    if (keepenergy > 0.0 && keepmin > keep)
      throw std::invalid_argument(fmt::format("keepmin={} must not exceed keep={} if keepenergy is used.", keepmin.value(), keep.value()));
    if (strategy != "kept" && strategy != "all")
      throw std::invalid_argument(fmt::format("Unknown strategy={}; expected kept or all, without quotes or a comment.", strategy.value()));
    if (keepall != "" && keepall != "even" && keepall != "odd")
      for (const auto &token : split(keepall, ',')) {
        const auto number = trim_parameter_text(token);
        if (number.empty() || !std::all_of(number.begin(), number.end(), [](const unsigned char c) { return std::isdigit(c); }))
          throw std::invalid_argument(fmt::format("Invalid keepall={}; expected even, odd or a comma-separated list of iterations such as 0,2,5.",
                                                  keepall.value()));
      }
    if (dm_flags() || !tdnrg.value().empty()) dm = true;
    if (tdnrg_work && tdnrg.value().empty()) throw std::invalid_argument("tdnrg_work requires a TDNRG calculation (tdnrg=final).");
    if (!tdnrg_local_run() && (tdnrg_apply.supplied() || tdnrg_state.supplied()))
      throw std::invalid_argument("tdnrg_apply and tdnrg_state require tdnrg=local.");
    if (!tdnrg.value().empty()) {
      if (!tdnrg_initial_run() && !tdnrg_measure())
        throw std::invalid_argument("tdnrg must be initial, final or local.");
      if (tdnrg_final_run() && tdnrg_initial.value().empty())
        throw std::invalid_argument("tdnrg=final requires tdnrg_initial, the checkpoint directory of the initial run.");
      if (tdnrg_local_run()) {
        if (tdnrg_apply.value().empty()) throw std::invalid_argument("tdnrg=local requires tdnrg_apply.");
        if (tdnrg_state != "ground" && tdnrg_state != "thermal") throw std::invalid_argument("tdnrg_state must be ground or thermal.");
        if (tdnrg_state == "ground" && (!std::isfinite(grouptol.value()) || grouptol < 0))
          throw std::invalid_argument("tdnrg_state=ground requires finite non-negative grouptol.");
        if (!tdnrg_initial.value().empty() || tdnrg_work)
          throw std::invalid_argument("tdnrg=local cannot use tdnrg_initial or tdnrg_work.");
      }
      if (lastalloverride) throw std::invalid_argument("tdnrg requires all states at the last shell (lastalloverride=false).");
      if (project != "" || floquet || substeps)
        throw std::invalid_argument("tdnrg does not support project, floquet or substeps.");
      if (diag == "dsyevr"s || diag == "zheevr"s)
        throw std::invalid_argument("tdnrg requires complete diagonalization (not dsyevr or zheevr).");
      if (!(std::isfinite(tdnrg_tmin.value()) && tdnrg_tmin > 0.0) || !(std::isfinite(tdnrg_tmax.value()) && tdnrg_tmax >= 0.0) ||
          tdnrg_ppd < 1 || tdnrg_bins < 10 || tdnrg_spec_bins < 10 || tdnrg_spec_bins > 1000000 || !(std::isfinite(tdnrg_alpha.value()) && tdnrg_alpha >= 0.0))
        throw std::invalid_argument("tdnrg_tmin must be positive, tdnrg_tmax non-negative, tdnrg_ppd >= 1, tdnrg_bins >= 10, "
                                    "10 <= tdnrg_spec_bins <= 1e6, tdnrg_alpha non-negative.");
    }
    if (discarded_weight_sweep() && discarded_weight_n0 < 1)
      throw std::invalid_argument("discarded_weight_n0 must be at least 1.");
    if (discarded_weight_sweep() && !(discarded_weight_chi > 0.0 && discarded_weight_chi < 1.0))
      throw std::invalid_argument("discarded_weight_chi must lie in (0, 1).");
    if (discarded_weight_sweep() && (!std::isfinite(grouptol.value()) || grouptol < 0))
      throw std::invalid_argument("discarded_weight and entanglement_flow require finite non-negative grouptol.");
    if (impurity_entanglement) {
      if (symtype != "QS" && symtype != "QSZ" && symtype != "SPSU2" && symtype != "SPU1")
        throw std::invalid_argument("impurity_entanglement requires QS, QSZ, SPSU2 or SPU1.");
      if (floquet || project != "") throw std::invalid_argument("impurity_entanglement does not support floquet or project.");
      if (!std::isfinite(grouptol.value()) || grouptol < 0)
        throw std::invalid_argument("impurity_entanglement requires finite non-negative grouptol.");
    }
    if (!std::isfinite(Lambda.value()) || Lambda <= 1.0)
      throw std::invalid_argument("Lambda must be finite and greater than 1.");
    if (tridiag_method != "lanczos"s && tridiag_method != "rkpw"s)
      throw std::invalid_argument("Unknown tridiag_method: " + tridiag_method.value() + "; expected lanczos or rkpw.");
    if (!matrix_chain_requested() && tri == "cpp" && tridiag_method == "lanczos" && preccpp <= 10)
      throw std::invalid_argument("preccpp must be greater than 10 for tridiag_method=lanczos.");
    if (diag == "dsyevr"s || diag == "zheevr"s) {
      if (!std::isfinite(diagratio.value()) || diagratio <= 0.0 || diagratio > 1.0)
        throw std::invalid_argument("diagratio must be finite and in (0, 1] for partial diagonalisation.");
      if (cfs_or_fdm_flags() && diagratio != 1.0) throw std::invalid_argument("CFS/FDM is not compatible with partial diagonalisation.");
      if (floquet && diagratio != 1.0) throw std::invalid_argument("Floquet is not compatible with partial diagonalisation.");
    }
    mult = to_lower(std::string(mult));
    if (mult != "blas"s && mult != "cuda"s) throw std::invalid_argument(fmt::format("Unsupported mult backend: {}", mult.value()));
    if (dumpabs && dumpscaled) throw std::invalid_argument("dumpabs=true requires dumpscaled=false.");
    // Take the first character (for backward compatibility)
    discretization = std::string(discretization, 0, 1);
    if (discretization != "Y"s && discretization != "C"s && discretization != "Z"s)
      throw std::invalid_argument(fmt::format("Unsupported discretization scheme: {}", discretization.value()));
  }

  // The parameters of the broadening kernel
  void validate_broadening() const {
    if (!std::isfinite(alpha.value()) || alpha <= 0.0)
      throw std::invalid_argument("alpha must be finite and greater than 0.");
    if (!std::isfinite(get_omega0()) || get_omega0() <= 0.0)
      throw std::invalid_argument("Effective omega0 must be finite and greater than 0.");
    if (!std::isfinite(broaden_ratio.value()) || broaden_ratio <= 1.0)
      throw std::invalid_argument("broaden_ratio must be finite and greater than 1.");
    if (!std::isfinite(broaden_max.value()) || broaden_max <= 0.0)
      throw std::invalid_argument("broaden_max must be finite and greater than 0.");
  }

  // The lower limit of the frequency mesh of the broadened spectra can depend on Nmax, which is known after the data file has been read.
  void validate_broadening_mesh() const {
    if (!std::isfinite(get_broaden_min()) || get_broaden_min() <= 0.0)
      throw std::invalid_argument("Effective broaden_min must be finite and greater than 0.");
    if (get_broaden_min() >= broaden_max)
      throw std::invalid_argument("Effective broaden_min must be smaller than broaden_max.");
  }

  // This validation step must be called after the data file has been read and parsed
  void validate_after_data_file() {
    if (Nmax == 0) throw std::invalid_argument("Nmax must be greater than 0.");
    if (Nmax <= first_iteration()) throw std::invalid_argument("Nmax must be greater than Ninit.");
    if (broadened_spectra_requested()) validate_broadening_mesh();
    // The iteration index counts substeps, while the seed contains Ninit sites of every channel. Only the interface of
    // the matrix chains converts between the two.
    if (substeps && channels > 1 && Ninit.value() > 0 && !matrix_chain_requested())
      throw std::invalid_argument("substeps=true with several channels requires Ninit=0 for scalar Wilson chains. Generate data with Ninit=0.");
    if (!fdmexpvn.supplied()) fdmexpvn = first_iteration(); // for substeps it depends on the number of channels in data
    if (fdmexpv && (fdmexpvn < first_iteration() || fdmexpvn >= Nmax))
      std::cout << "WARNING: fdmexpvn=" << fdmexpvn << " is outside the calculated shells " << first_iteration() << " to " << Nmax - 1
                << "; customfdm will contain no values." << std::endl;
    warn_chain_length();
  }

  // The states with excitation energies of the order of T must be present in the last shell for the algorithms that use
  // a single shell, and in any of the shells for the full density matrix.
  void warn_chain_length() const {
    if (!(spectra_requested() && spectral_algorithm_selected()) && !fdmexpv) return;
    const double ratio = last_step_scale() / T;
    if (ratio > 5.0)
      std::cout << fmt::format("WARNING: the chain is too short for T={}: the scale of the last shell is {:.3g} T. "
                               "Generate data with a larger Nmax, or with Tmin_ratio instead of Nmax.\n", T.value(), ratio);
    if (ratio < 0.2 && (finite || finitemats || need_rho()))
      std::cout << fmt::format("WARNING: the chain is too long for the algorithms finite, dmnrg and cfs at T={}: the scale of the last shell is {:.3g} T. "
                               "Generate data with a smaller Nmax, or with Tmin_ratio=1 instead of Nmax.\n", T.value(), ratio);
  }

  // Call f(keyword, value, supplied) for every user-configurable parameter, in keyword order.
  template <typename F> void for_each_param(F &&f) const {
    std::vector<const parambase *> v(all.begin(), all.end());
    std::sort(v.begin(), v.end(), [](auto a, auto b) { return a->getkeyword() < b->getkeyword(); });
    for (const auto *i : v) f(i->getkeyword(), i->value_str(), i->is_supplied());
  }

  void dump(std::ostream &F = std::cout) {
    all.sort([](auto a, auto b) { return a->getkeyword() < b->getkeyword(); });
    F << std::setprecision(std::numeric_limits<double>::max_digits10); // ensure no precision is lost
    for (const auto &i : all) i->dump(F);
  }

   void h5save(H5Easy::File &file) const {
     for (const auto &i : all) i->h5save(file, "params");
     h5_dump_scalar(file, "params/Nmax", Nmax);
     h5_dump_scalar(file, "params/channels", channels);
     if (is_grouped_symplectic(symtype.value())) H5Easy::dump(file, "params/sp_groups", sp_groups);
     h5_dump_scalar(file, "params/coeffactor", coeffactor);
     h5_dump_scalar(file, "params/coefchannels", coefchannels);
     h5_dump_scalar(file, "params/perchannel", perchannel);
     h5_dump_scalar(file, "params/combs", combs);
     h5_dump_scalar(file, "params/Nlen", Nlen);
     h5_dump_scalar(file, "params/spin", spin);
   }

  explicit Params(const std::string &filename, const std::string &block,
         std::unique_ptr<Workdir> workdir_,
         const bool embedded_,
         const bool quiet = false )
     : workdir(std::move(workdir_)), embedded(embedded_)
  {
    pretty_out = !is_stdout_redirected();
    if (filename != "") {
      auto parsed_params = parser(filename, block);
      if (const auto path = parsed_params.find("chain_file"); path != parsed_params.end() && !path->second.empty()) {
        for (const auto &key : {"Nmax", "Tmin", "Tmin_ratio", "T", "Lambda", "z", "bandrescale", "discretization"})
          if (const auto entry = parsed_params.find(key); entry != parsed_params.end())
            matrix_chain_length_parameters.emplace(*entry);
        for (const auto &key : {"Nmax", "Tmin", "Tmin_ratio"}) parsed_params.erase(key);
      }
      for (const auto &i : all) {
        const std::string keyword = i->getkeyword();
        if (parsed_params.count(keyword) == 1) {
          i->set_str(parsed_params[keyword]);
          parsed_params.erase(keyword);
        }
      }
      if (!matrix_chain_requested() && tri == "cpp") {
        // Initializer-only corrections are not encoded in the exported star.
        // Inspect the raw settings too, so old data cannot silently lose them.
        static const std::regex literal_zero(R"([+-]?(0+(\.0*)?|\.0+)([eE][+-]?[0-9]+)?)");
        // nrginit applies globalh to the polarized chains of the superconducting symmetry types
        const auto *traits = find_symmetry_traits(symtype.value());
        const bool globalh_active = polarized && traits && traits->polarized && traits->pairing;
        for (const auto &key : {"gap"s, "globalh"s}) {
          if (key == "globalh" && !globalh_active) continue;
          if (const auto it = parsed_params.find(key); it != parsed_params.end() && !std::regex_match(it->second, literal_zero))
            throw std::invalid_argument("tri=cpp does not carry all-site onsite corrections: " + key
                                        + " must be omitted or a literal numeric zero. Use full initializer reconstruction and regenerate data.");
        }
      }
      if (parsed_params.size()) {
        std::cout << "Unused settings: " << std::endl;
        for (const auto &[key, value] : parsed_params)
          std::cout << " " << key << "=" << value << std::endl;
        std::cout << std::endl;
      }
      if (filename != "") {
        auto F = safe_open_for_reading(filename);
        if (find_block(F, "extra")) {
          extra_params = parse_block(F);
          std::cout << "Extra params:" << std::endl;
          for (const auto &[key, value] : extra_params)
            std::cout << " " << key << "=" << value << std::endl;
          std::cout << std::endl;
        }
      }
    }
    validate();
    if (!quiet) dump();
  }
  explicit Params() : workdir(std::make_unique<Workdir>()), embedded(true) {
    pretty_out = !is_stdout_redirected();
  } // defaulted version (for testing purposes)
  Params(const Params &) = delete;
  Params(Params &&) = delete;
  Params &operator=(const Params &) = delete;
  Params &operator=(Params &&) = delete;

  // The factor that multiplies the eigenvalues of the length-N Wilson chain Hamiltonian in order to obtain the
  // energies on the original scale. Also named the "reduced bandwidth".
  // TO DO: use polymorphism instead of if statements.
  auto SCALE(const int N) const noexcept {
    double scale = 0.0;
    if (discretization == "Y"s)
      // Yoshida,Whitaker,Oliveira PRB 41 9403 Eq. (39)
      scale = 0.5 * (1. + 1. / Lambda); // NOLINT
    if (std::string(discretization) == "C"s || std::string(discretization) == "Z"s)
      // Campo, Oliveira PRB 72 104432, Eq. (46) [+ Lanczos]
      scale = (1.0 - 1. / Lambda) / std::log(Lambda); // NOLINT
    if (!substeps)
      scale *= std::pow(Lambda, -(N - 1) / 2. + 1 - z); // NOLINT
    else
      scale *= std::pow(Lambda, -N / (2. * double(channels)) + 3 / 2. - z); // NOLINT
    scale = scale * bandrescale; // RESCALE   // XXX: is this the appropriate place for rescaling? compatible with P.absolute==true?
    return scale;
  }

  // The factor A_Lambda that corrects the coupling to the bath in the discretization of Yoshida, Whitaker and Oliveira:
  // the discretized band has a density of states lower by 1/A_Lambda. An exchange coupling (two bath operators) is
  // multiplied by A_Lambda and a hopping (one bath operator) by its square root. The other schemes need no correction.
  // Flat band: Krishna-murthy, Wilkins, Wilson, PRB 21, 1003 (1980). For |omega|^r, the shells [x/Lambda,x] with
  // weight W x^(1+r) and mean energy E x give the average density E^-(1+r) W |omega|^r/log(Lambda).
  double discretization_correction() const noexcept {
    if (discretization != "Y"s) return 1.0;
    if (bath_exponent == 0.0) return (0.5 + 1.0 / (Lambda - 1.0)) * std::log(Lambda);
    const double p = 1.0 + bath_exponent;
    const double log_lambda = std::log(Lambda);
    const double weight = -std::expm1(-p * log_lambda) / p;
    const double energy = -std::expm1(-(p + 1.0) * log_lambda) / (p + 1.0) / weight;
    return log_lambda * std::pow(energy, p) / weight;
  }

  // Energy scale at the last NRG iteration. Used in binning and broadening code.
  double last_step_scale() const noexcept { return SCALE(Nmax); }

  double nrg_step_scale_factor() const noexcept { // rescale factor in the RG transformation (matrix construction)
    return absolute ? 1 : (!substeps ? std::sqrt(Lambda) : std::pow(Lambda, 0.5/double(channels))); // NOLINT
  }

  // Here we set the lowest frequency at which we will evaluate the spectral density. If the value is not predefined
  // in the parameters file, use the smallest scale from the calculation multiplied by P.broaden_min_ratio, but at most
  // T/10, so that the mesh covers the thermal region, unless broaden_min_ratio is supplied.
  double get_broaden_min() const noexcept {
    if (broaden_min > 0.0) return broaden_min;
    const auto lowest = broaden_min_ratio * last_step_scale();
    return broaden_min_ratio.supplied() ? lowest : std::min(lowest, T / 10.0);
  }

  // Crossover scale of the broadening kernel
  double get_omega0() const noexcept { return omega0 < 0.0 ? omega0_ratio * T : omega0; }

  // Ratio of the physical scales of consecutive shells in a patching sequence.
  double getEfactor() const noexcept {
    return std::pow(Lambda, (NN1 ? 0.5 : 1.0) / (substeps ? double(channels) : 1.0));
  }

  // Energy window for the patching procedure [FT and DMNRG algorithms].
  // to get all spectral contributions.
  double getE0()   const noexcept { return goodE; }
  double getEmin() const noexcept { return getE0(); }
  double getEx()   const noexcept { return getE0() * getEfactor(); }   // The "peak" energy of the "window function" in the patching procedure.
  double getEmax() const noexcept { return getE0() * std::pow(getEfactor(),2); }

  auto Nall() const { return boost::irange(first_iteration(), size_t(Nlen)); }
};

// Parameters of the diagonalisation of one NRG step. A partial diagonalisation (dsyevr, zheevr with diagratio < 1) is
// done in two passes. The first computes the eigenvalues only (values_only), from which the truncation determines
// the number of states it requires in each subspace, extended for ground-space diagnostics (min_states). The second
// computes, in each subspace, the fraction diagratio of the eigenpairs, or min_states if that is larger.
class DiagParams {
 public:
   std::string diag{};
   double diagratio{};
   bool saveram{};
   bool diag_fallback{true};
   bool logall{};
   std::string logstr{};
   bool values_only{};
   std::map<Invar, size_t> min_states{};
   size_t cuda_min_dim{};

   DiagParams() {}
   explicit DiagParams(const Params &P, const double diagratio_ = -1) :
     diag(P.diag), diagratio(diagratio_ > 0 ? diagratio_ : P.diagratio),
     saveram(P.saveram), diag_fallback(P.diag_fallback), logall(P.logall), logstr(P.logstr), cuda_min_dim(P.cuda_min_dim) {}
   bool logletter(char c) const { return logall ? true : logstr.find(c) != std::string::npos; }
   [[nodiscard]] bool partial() const { return (diag == "dsyevr" || diag == "zheevr") && diagratio < 1.0; }
   [[nodiscard]] size_t minimum(const Invar &I) const {
     const auto it = min_states.find(I);
     return it == min_states.end() ? 0 : it->second;
   }

 private:
   friend class boost::serialization::access;
   template <class Archive> void serialize(Archive &ar, [[maybe_unused]] const unsigned int version) {
      ar &diag;
      ar &diagratio;
      ar &saveram;
      ar &diag_fallback;
      ar &logall;
      ar &logstr;
      ar &values_only;
      ar &min_states;
      ar &cuda_min_dim;
   }
};

} // namespace

#endif
