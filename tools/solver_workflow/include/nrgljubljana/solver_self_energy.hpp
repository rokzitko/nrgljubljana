#ifndef NRGLJUBLJANA_SOLVER_SELF_ENERGY_HPP
#define NRGLJUBLJANA_SOLVER_SELF_ENERGY_HPP

#include <nrgljubljana/solver_fdm.hpp>
#include <optional>
#include <string_view>

namespace NRG::Workflow {

enum class Estimator { fg, fg_right, ifg, ifg_im, ifg_crossover };
enum class ProcessingOrder { discrete_per_z, discrete_averaged, continuous_per_z, continuous_averaged };
Estimator estimator(std::string_view);
ProcessingOrder processing_order(std::string_view);

struct SelfEnergyOptions {
  Estimator method = Estimator::ifg;
  ProcessingOrder order = ProcessingOrder::continuous_averaged;
  NRG::Numerics::BroadeningOptions broadening{.alpha = 0., .temperature = 0., .omega0_ratio = 1.,
    .kernel = NRG::Numerics::BroadeningKernel::hybrid_peak_frequency, .final_gaussian_gamma = {}, .final_derfd_gamma = {}};
  double crossover = 0.01, width = 3.;
  // Scalar compatibility option: clip damping before the final KK, if any.
  std::optional<double> clip;
  bool piecewise_thermal = false; // collect_fdm thermal convolution
};

struct SpectralPole {
  double energy;
  FdmMatrix weight; // row-major complex residue, no factor of pi
};

struct CorrelatorSpectrum {
  unsigned orbitals;
  FdmMatrix hartree;
  std::vector<SpectralPole> poles; // 2n x 2n, operator order (d_1,...,d_n,q_1,...,q_n)
};

struct PoleExpansion {
  FdmMatrix constant; // n x n; for FG determined from input moments
  std::vector<SpectralPole> poles;
  FdmMatrix evaluate(std::complex<double> frequency) const;
};

struct SpectralDiagnostics {
  double max_nonhermiticity = 0., min_eigenvalue = 0., negative_mass = 0.;
  FdmMatrix moment;
};

struct SelfEnergyResult {
  FdmMatrix values; // [frequency, row, column], raw retarded Sigma including static term
  std::vector<PoleExpansion> expansions; // one per twist, or one for pooled inputs; empty for continuous orders
};

// Real spin-symmetric solver output. In-memory spectra can have complex residues.
CorrelatorSpectrum read_fdm_spectrum(const std::string &directory, const FdmOperators &);
SpectralDiagnostics diagnose_spectrum(const CorrelatorSpectrum &);
// Direct rational evaluation, including signed inputs. No broadening or KK.
FdmMatrix evaluate_self_energy(const CorrelatorSpectrum &, std::complex<double> frequency, Estimator = Estimator::ifg);
PoleExpansion discrete_self_energy(const CorrelatorSpectrum &, Estimator = Estimator::ifg, std::size_t jobs = 1);
// Already reconstructed retarded correlators on one mesh (one twist or average).
FdmMatrix estimate_self_energy(const FdmResult &, const SelfEnergyOptions &);
// Equally weighted twists; an empty mesh requests just the discrete expansions.
SelfEnergyResult calculate_self_energy(const std::vector<CorrelatorSpectrum> &, const std::vector<double> &omega,
                                      const SelfEnergyOptions &);

} // namespace NRG::Workflow
#endif
