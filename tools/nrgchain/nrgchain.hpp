#ifndef _nrgchain_nrgchain_hpp_
#define _nrgchain_nrgchain_hpp_

#include <complex>
#include <filesystem>
#include <map>
#include <string>
#include <vector>

namespace NRG::Tools::NrgChain {

struct WilsonChannel {
  double theta{};
  std::vector<double> xi;
  std::vector<double> zeta;
};

struct WilsonData {
  std::vector<WilsonChannel> channels;
};

struct StarData {
  // Normalized star energies are ep and -em. Ungapped asymode can supply either sign on a branch.
  std::vector<double> ep;
  std::vector<double> em;
  std::vector<double> u0p;
  std::vector<double> u0m;
};

enum class TableMode {
  Calculate,
  SaveOnly,
  LoadAndTridiagonalize,
};

enum class FlatBandDiscretization { Z, C, Y };

// flat_band_center is the band-center shift in units of the half bandwidth.
WilsonData calculate_from_params(const std::map<std::string, std::string> &param_values,
                                 TableMode mode = TableMode::Calculate,
                                 const std::filesystem::path &output_dir = ".", StarData *star = nullptr,
                                 FlatBandDiscretization flat_band = FlatBandDiscretization::Z, double flat_band_center = 0.0);
// The initializer's asymode contract uses solpath, xmax, and the integrated hybridization weight.
// The returned chain coefficients and star energies are in units of the half bandwidth.
// Channel 1 uses the unsuffixed files; later channels append their one-based number.
WilsonData calculate_asymode_from_params(const std::map<std::string, std::string> &param_values,
                                        const std::filesystem::path &output_dir, StarData *star = nullptr,
                                        std::size_t channel = 1);
// Read the normalized real coefficients for band=manual, tri=manual.
std::vector<double> load_manual_table(const std::filesystem::path &path, std::size_t count);
std::vector<std::complex<double>> load_manual_complex_table(const std::filesystem::path &path, std::size_t count);
WilsonData load_manual_chain(const std::filesystem::path &directory, std::size_t channels, unsigned nmax);
// Tridiagonalize a normalized star supplied by the initializer.
WilsonChannel tridiagonalize_star(const std::map<std::string, std::string> &param_values,
                                  const std::filesystem::path &output_dir, const StarData &star, double theta);
WilsonData calculate_from_file(const std::string &param_filename = "param",
                               TableMode mode = TableMode::Calculate,
                               const std::filesystem::path &output_dir = ".");

} // namespace NRG::Tools::NrgChain

#endif
