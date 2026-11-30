#include <gtest/gtest.h>

#include "params.hpp"
#include "spectrum_file.hpp"
#include "z_stencil.hpp"
#include "../../../tools/broaden/adaptive.hpp"

namespace {
using namespace NRG;

TEST(AdaptiveBroadening, DefaultsAndStencil) {
  Params ordinary;
  ordinary.validate();
  EXPECT_FALSE(ordinary.savebins);
  Params adaptive;
  adaptive.adaptive_broadening = true;
  adaptive.validate();
  EXPECT_TRUE(adaptive.savebins);
  adaptive.savebins.set_str("false");
  EXPECT_THROW(adaptive.validate(), std::invalid_argument);

  for (const double z : {0.00005, 0.4, 1.0}) {
    const auto f = [](double x) { return -0.7 + 1.7 * x + 0.39 * x * x; };
    const auto stencil = ZStencil::choose(z, 0.0001);
    EXPECT_NEAR(stencil.derivative(f(z), f(stencil.first), f(stencil.second)), 1.7 + 0.78 * z, 1e-10);
  }
}

TEST(AdaptiveBroadening, SpectrumRoundTripAndVariableKernels) {
  Workdir work;
  const auto path = work.get() + "/spec.h5";
  SpectrumFile::Spectrum input;
  input.name = "spec_FDM_dens_A-A";
  input.run = SpectrumFile::Run{0.5, 2.0, 0.01, 1.0};
  input.adaptive = input.imaginary = true;
  input.bins = {0.2, 0.8, -0.15, -0.2, -0.4, 0.5};
  input.sensitivities.bins = {0.2, 0.2, 0.7, -0.25, 0.2, 0.6, 0.1, 0.1, -0.2, 0.3, -0.4, 0.5};
  input.sensitivities.elastic = {0.5, -0.75};
  SpectrumFile::write(path, input);
  auto payload = SpectrumFile::read(path, true);
  ASSERT_EQ(payload.name, input.name);
  ASSERT_EQ(payload.sensitivities.bins, input.sensitivities.bins);
  ASSERT_EQ(payload.bins, input.bins);
  ASSERT_EQ(SpectrumFile::ordinary_columns(path, 2, 1), (std::vector<double>{0.2, 0.8, -0.2, -0.4}));

  Broaden::AdaptiveSpectrum spectrum;
  spectrum.add(payload, path, 2);
  payload.run->z = 1.0;
  spectrum.add(payload, path, 2);
  std::vector<double> frequencies, weights;
  spectrum.prepare(1.0, 0.01, 0.0, 20.0, true, true, frequencies, weights);
  ASSERT_EQ(frequencies, (std::vector<double>{-0.2, 0.0, 0.2}));
  EXPECT_DOUBLE_EQ(spectrum.elastic_weight(), -0.75);
  const std::vector<double> mesh{-0.2, 0.0, 0.17, 0.2, 0.25};
  const auto values = spectrum.evaluate(mesh, 1);
  EXPECT_EQ(values, spectrum.evaluate(mesh, 3));
  EXPECT_DOUBLE_EQ(values[1], 0.0);
  EXPECT_NEAR(values.front(), 0.5 * Broadening::log_gaussian(-0.2, -0.2, 0.15), 1e-13);
  for (size_t i = 2; i < mesh.size(); ++i)
    EXPECT_NEAR(values[i], -0.25 * Broadening::log_gaussian(mesh[i], 0.2, 0.1) +
                          0.1 * Broadening::log_gaussian(mesh[i], 0.2, 0.3), 1e-13);

  Broaden::AdaptiveSpectrum duplicate;
  duplicate.add(payload, path, 1);
  duplicate.add(payload, path, 1);
  EXPECT_THROW(duplicate.prepare(1.0, 0.01, 0.0, 20.0, true, true, frequencies, weights), std::invalid_argument);
}

TEST(AdaptiveBroadening, OrdinaryHdf5SpectrumRoundTrip) {
  Workdir work;
  const auto path = work.get() + "/ordinary.h5";
  SpectrumFile::Spectrum input;
  input.name = "spec_FDM_dens_A-A";
  input.bins = {0.2, 0.8, -0.2, -0.4};
  SpectrumFile::write(path, input);

  const auto payload = SpectrumFile::read(path, true);
  EXPECT_FALSE(payload.adaptive);
  EXPECT_EQ(payload.bins, input.bins);
  EXPECT_TRUE(payload.sensitivities.bins.empty());
}

TEST(AdaptiveBroadening, ElasticConvolutionPreservesSign) {
  SpectrumFile::Spectrum input;
  input.adaptive = true;
  input.run = SpectrumFile::Run{0.5, 2.0, 0.01, 1.0};
  input.sensitivities.elastic = {-2.0, 0.0};
  Broaden::AdaptiveSpectrum spectrum;
  spectrum.add(input, "elastic", 1);
  std::vector<double> frequencies, weights;
  spectrum.prepare(1.0, 0.01, 0.0, 1.0, true, true, frequencies, weights);
  const std::vector<double> mesh{-0.005, 0.0, 0.005};
  const auto result = spectrum.convolve(mesh, 0.005, false, 2);
  EXPECT_EQ(result[0], result[2]);
  EXPECT_DOUBLE_EQ(result[1], -100.0);
}

TEST(AdaptiveBroadening, LinearPassIncludesVeryLowNonzeroFrequencies) {
  SpectrumFile::Spectrum input;
  input.adaptive = true;
  input.run = SpectrumFile::Run{1.0, 2.0, 0.01, 1.0};
  input.sensitivities.bins = {1e-12, 0.08, 1.25};
  Broaden::AdaptiveSpectrum spectrum;
  spectrum.add(input, "single peak", 1);
  std::vector<double> frequencies, weights;
  spectrum.prepare(1.0, 0.01, 0.0, 1.0, true, true, frequencies, weights);

  const double sigma = 0.005;
  for (bool gaussian : {false, true}) {
    const auto result = spectrum.convolve({0.0}, sigma, gaussian, 1);
    const auto kernel = gaussian ? Broaden::Core::gaussian_kernel : Broaden::Core::derfd_kernel;
    EXPECT_NEAR(result.front(), 1.25 * kernel(0.0, 0.0, sigma), 0.003);
    EXPECT_EQ(result, spectrum.convolve({0.0}, sigma, gaussian, 3));
  }
}

} // namespace
