// Calculation of NRG chain coefficients
// Rok Zitko, rok.zitko@ijs.si

#include <exception>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <cmath>
#include <cstdlib>
#include <cassert>
#include <cfloat>
#include <utility>
#include <vector>
#include <string>
#include <map>
#include <optional>
#include <algorithm>
#include <ctime>
#include <limits>
#include <iterator>
#include <ostream>
#include <sstream>
#include <stdexcept>

#include <gmp.h>

#include <star-to-chain.hpp>
#include <lanczos.hpp>

#include "../common/bath_settings.hpp"
#include "../common/tabulated_density.hpp"

#ifndef NRGCHAIN_NO_MAIN
#include <common/version.hpp>

#include "../common/diagnostics.hpp"
#endif

using namespace std;

#include "lambda.h"
#include "linint.h"
#include "io.h"
#include "parser.h"
#include "load.h"
#include "nrgchain.hpp"
#include "../common/log_mesh.hpp"
#include "../common/mesh_header.hpp"
#include "../common/star_length.hpp"

using NRG::Tools::NrgChain::FlatBandDiscretization;

LAMBDA Lambda;              // discretization parameter
double z;                   // twist parameter
double xmax;                // higher boundary of the x=j+z interval, where the ODE
                            // was solved numerically
unsigned int mMAX;          // the number of coefficients computed (max index)
unsigned int Nmax;          // the length of the Wilson chain (max index)
double bandrescale = 1.0;   // band rescaling factor
bool rescalexi     = false; // rescale coefficients xi

unsigned int preccpp; // precision for GMP
string tridiag_method = "rkpw";

Vec vecrho_pos, vecrho_neg; // rho, for positive and negative energies
NRG::Tools::TabulatedDensity rho_pos, rho_neg;
NRG::Tools::LogMesh<LinInt> mesh_pos, mesh_neg;
LinInt f_pos, f_neg;
string f_pos_file, f_neg_file; // empty for a flat band

using Table = vector<double>;

Table result_xi, result_zeta;
double result_theta = 0.0;

// Input to the tridiagonalisation.
Table de_pos, de_neg, du_pos, du_neg;

bool adapt; // If adapt=false --> g(x)=1.
bool hardgap = false;
double boundary = 0.0; // In normalized band units, as in adapt.
bool finite_gap() { return hardgap && boundary > 0.0; }
NRG::Tools::InterpolationMethod density_interpolation = NRG::Tools::InterpolationMethod::linear;

string band; // If band="flat", we use an analytical expression for f,
             // otherwise we load "FSOL.dat" and "FSOLNEG.dat"

bool nrgchain_tables_save; // If nrg_tables_save=true, coefficient tables are
                           // written to files.
bool nrgchain_tables_load; // If nrg_tables_load=true, coefficient tables are
                           // read from files.
bool nrgchain_tridiag;     // If nrgchain_tridiag=true, tridiagonalisation is
                           // performed.
filesystem::path nrgchain_output_dir = ".";

string output_path(const string &filename) { return (nrgchain_output_dir / filename).string(); }

void close_output_checked(ofstream &output, const string &filename) {
  output.close();
  if (!output) throw runtime_error("Error writing " + filename + ".");
}

// eps(x) = D g(x) Lambda^(2-x) for x>2.
// This is only an auxiliary quantity which defines the discretization
// mesh.
double eps_pos(double x) {
  return mesh_pos.eps(x);
}

double eps_neg(double x) {
  return mesh_neg.eps(x);
}

// Analytical expression for Epsilon(x) in the case of a flat band.
// Cf. PRB 79, 085106 (2009), Eqs. (25) & (36).
inline double Eps_flat(double x) {
  assert(x >= 1.0);
  const int j    = floor(x);
  const double z_ = x - j;

  if (j == 1) {
    return (1.0 - Lambda.power(-z_)) / Lambda.logL() + 1.0 - z_;
  } else {
    return (1.0 - Lambda.power(-1.0)) / Lambda.logL() * Lambda.power(2.0 - j - z_);
  }
}

// Eps(x) = D f(x) Lambda^(2-x)
// This are the "representative energies" of the grid.
inline double Eps_pos(double x, const double f_limit) {
  if (band == "flat") return hardgap ? mesh_pos.rescale(Eps_flat(x)) : Eps_flat(x);

  assert(x >= 1.0);
  const double f = f_pos(min(x, f_limit));
  return finite_gap() ? f : f * Lambda.power(2.0 - x);
}

inline double Eps_neg(double x, const double f_limit) {
  if (band == "flat") return hardgap ? mesh_neg.rescale(Eps_flat(x)) : Eps_flat(x);

  assert(x >= 1.0);
  const double f = f_neg(min(x, f_limit));
  return finite_gap() ? f : f * Lambda.power(2.0 - x);
}

void about(ostream &F = cout) {
  F << "# Calculation of NRG coefficients" << endl;
}

constexpr auto usage_text = "Usage: nrgchain [options] [s|l] [parameter_file]";

void usage(ostream &F = cout) {
  F << usage_text << endl;
  F << " -h, --help -- show help" << endl;
  F << " -v -- show resolved configuration and verbose diagnostics on stderr" << endl;
  F << " -vv -- increase verbosity further" << endl;
  F << " -V, --version -- show project version and exit" << endl;
  F << " s -- calculate and save tables without tridiagonalising" << endl;
  F << " l -- load tables and tridiagonalise" << endl;
}

struct CommandLineOptions {
  string param_filename = "param";
  NRG::Tools::NrgChain::TableMode mode = NRG::Tools::NrgChain::TableMode::Calculate;
  int verbosity = 0;
};

#ifndef NRGCHAIN_NO_MAIN
int command_line_verbosity = 0;
string command_line_param_filename = "param";
#endif

CommandLineOptions cmd_line(int argc, char *argv[]) {
  CommandLineOptions options;
  bool mode_set  = false;
  bool param_set = false;

  for (int i = 1; i < argc; i++) {
    const string arg = argv[i];
    if (arg == "-h" || arg == "--help") {
      usage();
      exit(EXIT_SUCCESS);
    }
    if (arg.size() >= 2 && arg[0] == '-' && all_of(arg.begin() + 1, arg.end(), [](const char ch) { return ch == 'v'; })) {
      options.verbosity += static_cast<int>(arg.size() - 1);
      continue;
    }
    if (arg == "s" || arg == "l") {
      if (mode_set) throw invalid_argument("Mode specified more than once.\n" + string(usage_text));
      options.mode = arg == "s" ? NRG::Tools::NrgChain::TableMode::SaveOnly
                                : NRG::Tools::NrgChain::TableMode::LoadAndTridiagonalize;
      mode_set = true;
      continue;
    }
    if (!arg.empty() && arg[0] == '-') throw invalid_argument("Unknown option: " + arg + "\n" + usage_text);
    if (param_set) throw invalid_argument("Unexpected argument: " + arg + "\n" + usage_text);
    options.param_filename = arg;
    param_set              = true;
  }

  return options;
}

void set_parameters() {
  cout << setprecision(PREC);

  Lambda = LAMBDA(P("Lambda", 2.0));
  if (!(Lambda > 1.0)) throw std::invalid_argument("Lambda must be greater than 1.");

  z = P("z", 1.0);
  if (!(0 < z && z <= 1.0)) throw std::invalid_argument("z must satisfy 0 < z <= 1.");

  adapt = Pbool("adapt", false); // Enable adaptable g(x)? Default is false!!
  hardgap = Pbool("hardgap", false);
  NRG::Tools::require_gap_edge(hardgap, params.contains("boundary"));
  boundary = P("boundary", 0.0);
  if (hardgap && !(boundary >= 0.0 && boundary < 1.0))
    throw invalid_argument("boundary must be in [0,1) when hardgap=true.");
  for (auto *mesh : {&mesh_pos, &mesh_neg}) {
    mesh->Lambda = Lambda;
    mesh->adapt = adapt;
    mesh->hardgap = hardgap;
    mesh->boundary = boundary;
  }

  bandrescale = P("bandrescale", 1.0);
  if (!(std::isfinite(bandrescale) && bandrescale > 0.0))
    throw std::invalid_argument("bandrescale must be positive and finite.");
  density_interpolation = NRG::Tools::parse_density_interpolation_method(
    Pstr("density_interpolation", "linear"));
  rescalexi   = Pbool("rescalexi", false);

  xmax = P("xmax", 30); // Interval [1..xmax]
  if (!(std::isfinite(xmax) && xmax >= 1.0))
    throw std::invalid_argument("xmax must be finite and greater than or equal to 1.");

  const auto nmax_value = Pint("Nmax", 0); // Maximal site index in the Wilson chain
  if (nmax_value < 0) throw std::invalid_argument("Nmax must be nonnegative.");
  Nmax = static_cast<unsigned int>(nmax_value);

  if (Nmax > static_cast<unsigned int>(std::numeric_limits<int>::max() / 2))
    throw std::invalid_argument("Nmax is too large to derive mMAX.");
  // Maximal index of coefficients (e,f). Nmax=0 without mMAX is an error.
  const auto mmax_value = Pint("mMAX", Nmax == 0 ? 0 : static_cast<int>(NRG::Tools::default_star_length(Nmax, finite_gap())));
  if (mmax_value <= 0) throw std::invalid_argument("mMAX must be greater than 0.");
  mMAX = static_cast<unsigned int>(mmax_value);

  tridiag_method = Pstr("tridiag_method", "rkpw");
  if (tridiag_method != "lanczos" && tridiag_method != "rkpw")
    throw std::invalid_argument("Unknown tridiag_method: " + tridiag_method + "; expected lanczos or rkpw.");
  const auto precision_value = params.contains("preccpp") ? Pint("preccpp", 0)
    : tridiag_method == "lanczos" ? static_cast<int>(NRG::lanczos_precision(Lambda, Nmax)) : 0;
  if (precision_value < 0) throw std::invalid_argument("preccpp must be nonnegative.");
  if (tridiag_method == "lanczos" && precision_value <= 10)
    throw std::invalid_argument("preccpp must be greater than 10 for tridiag_method=lanczos.");
  preccpp = static_cast<unsigned int>(precision_value);

  band = Pstr("band", ""); // Required for the calculation of the tables, see run_calculation()

  nrgchain_tables_save = Pbool("nrgchain_tables_save", false);
  nrgchain_tables_load = Pbool("nrgchain_tables_load", false);
  // Keep the historical misspelling as a fallback for existing parameter files.
  nrgchain_tridiag = params.contains("nrgchain_tridiag") ? Pbool("nrgchain_tridiag", true)
                                                          : Pbool("nrgchains_tridiag", true);
  if (nrgchain_tridiag && !finite_gap()) NRG::Tools::check_star_length(Lambda, Nmax, mMAX);

  cout << "# Lambda=" << Lambda;
  cout << " bandrescale=" << bandrescale;
  cout << " z=" << z << endl;
  cout << "# xmax=" << xmax;
  cout << " mMAX=" << mMAX;
  cout << " Nmax=" << Nmax << endl;
  if (!band.empty()) cout << "# band=" << band << endl;
}

void add_zero_point (Vec &vecrho)
{
     double x0 = vecrho.front().first;
     double y0 = vecrho.front().second;
     const double SMALL = 1e-99;
     if (x0 > SMALL)
          vecrho.push_back(make_pair(SMALL, y0));
     sort(begin(vecrho), end(vecrho));
}

void load_rho(const string &rhofn) {
  vecrho_pos         = load_rho(rhofn, POS);
  rescalevecxy(vecrho_pos, 1.0 / bandrescale, bandrescale);
  add_zero_point(vecrho_pos);

  vecrho_neg = load_rho(rhofn, NEG);
  rescalevecxy(vecrho_neg, 1.0 / bandrescale, bandrescale);
  add_zero_point(vecrho_neg);
}

void init_rho() {
  rho_pos = NRG::Tools::TabulatedDensity(vecrho_pos, density_interpolation);
  rho_neg = NRG::Tools::TabulatedDensity(vecrho_neg, density_interpolation);
}

// Compare the parameters of the mesh in the first line of a table of adapt with the present ones.
void check_mesh_header(const string &filename) {
  const NRG::Tools::MeshHeader header{double(Lambda), bandrescale, adapt, finite_gap() ? boundary : 0.0};
  if (!header.check(filename))
    cout << "# " << filename << " has no line with the parameters of the mesh; make sure that it was calculated with Lambda=" << Lambda << endl;
}

void load_g() {
  const string gfn_pos = "GSOL.dat";
  Vec vecg_pos         = load_g(gfn_pos);
  check_mesh_header(gfn_pos);
  mesh_pos.g           = LinInt(vecg_pos);

  const string gfn_neg = "GSOLNEG.dat";
  Vec vecg_neg         = load_g(gfn_neg);
  check_mesh_header(gfn_neg);
  mesh_neg.g           = LinInt(vecg_neg);
}

void load_f(const filesystem::path &directory, const bool initializer_asymode, const string &suffix) {
  const auto load = [&](const string &name) {
    const auto filename = (directory / (name + suffix)).string();
    Vec values = load_g(filename); // same file layout as g
    check_mesh_header(filename);
    if (initializer_asymode && !finite_gap() &&
        adjacent_find(values.begin(), values.end(), [](const auto &a, const auto &b) { return a.first >= b.first; }) != values.end())
      throw runtime_error(filename + ": representative-energy table requires increasing abscissas.");
    if (finite_gap()) {
      if (values.size() < 2) throw runtime_error(filename + ": at least two hard-gap table points required.");
      for (size_t i = 0; i < values.size(); ++i) {
        if (!(std::isfinite(values[i].first) && std::isfinite(values[i].second) && values[i].second > 0.0)
            || (i && !(values[i - 1].first < values[i].first)))
          throw runtime_error(filename + ": hard-gap table requires increasing abscissas and positive finite coefficients.");
      }
      const auto first = z + 1.0;
      const auto last = z + static_cast<double>(mMAX) + 1.0;
      if (values.front().first > first || values.back().first < last)
        throw runtime_error(filename + ": does not cover all hard-gap representative queries; extend the table or reduce mMAX.");
      // Interpolate physical representative energies within the supplied table.
      // Interpolating the exponentially growing f creates gap-sized errors;
      // holding its last value beyond the table incorrectly tends to zero.
      for (auto &[x, value] : values) {
        value *= Lambda.power(2.0 - x);
        if (!(std::isfinite(value) && value > 0.0))
          throw runtime_error(filename + ": nonrepresentable hard-gap representative energy.");
      }
    }
    return LinInt(values);
  };
  f_pos = load("FSOL.dat");
  f_neg = load("FSOLNEG.dat");
  f_pos_file = (directory / ("FSOL.dat" + suffix)).string();
  f_neg_file = (directory / ("FSOLNEG.dat" + suffix)).string();
}

// The factor that multiplies eigenvalues of the Wilson chain Hamiltonian
// in order to obtain the eigenvalues of the true Hamiltonian (at scale D).
double SCALE(int N) { return (1.0 - 1. / Lambda) / log(Lambda) * pow(Lambda, -(N - 1.0) / 2.0 + 1.0 - z); }

inline double sqr(double x) { return x * x; }

double flat_interval_energy(const FlatBandDiscretization scheme, const unsigned int shell, const double lower, const double upper) {
  if (scheme == FlatBandDiscretization::Y) return 0.5 * (lower + upper);
  // Campo--Oliveira: the logarithmic mean of the shell edges.
  const auto log_ratio = (shell == 0 ? z : 1.0) * Lambda.logL();
  return log_ratio > 0.0 ? upper * (-std::expm1(-log_ratio) / log_ratio) : upper;
}

void tables(const FlatBandDiscretization flat_band, const double flat_band_center, const bool initializer_asymode) {
  if (finite_gap() && !(eps_pos(z + mMAX + 2) > boundary && eps_neg(z + mMAX + 2) > boundary))
    throw runtime_error("Hard-gap cutoff collapsed onto the gap edge; reduce mMAX.");
  const bool ungapped_asymode = initializer_asymode && !finite_gap();

  // For a shifted flat band the positive and negative branches have
  // different widths. The logarithmic mesh is formed within each branch.
  const double width_pos = 1.0 + flat_band_center;
  const double width_neg = 1.0 - flat_band_center;
  const double root_width_pos = sqrt(width_pos);
  const double root_width_neg = sqrt(width_neg);
  const double int_pos1 = width_pos * rho_pos.integral(0.0, 1.0);
  const double int_neg1 = width_neg * rho_neg.integral(0.0, 1.0);
  const double theta1   = int_pos1 + int_neg1;
  cout << "# int_pos1=" << int_pos1 << " int_neg1=" << int_neg1 << " theta1=" << theta1 << endl;
  const double int_pos2 = width_pos * rho_pos.integral(eps_pos(z + mMAX + 2), eps_pos(z + 1));
  const double int_neg2 = width_neg * rho_neg.integral(eps_neg(z + mMAX + 2), eps_neg(z + 1));
  double theta2 = int_pos2 + int_neg2;
  double root_theta = sqrt(theta2);
  if (theta2 < numeric_limits<double>::min()) {
    // Combine retained branch weights before their final rounding. A common
    // root scale also protects a very weak branch from intermediate underflow.
    const auto base_root = sqrt(numeric_limits<double>::min());
    root_theta = hypot(root_width_pos * rho_pos.normalized_amplitude(eps_pos(z + mMAX + 2), eps_pos(z + 1), base_root),
                       root_width_neg * rho_neg.normalized_amplitude(eps_neg(z + mMAX + 2), eps_neg(z + 1), base_root)) * base_root;
    theta2 = root_theta * root_theta;
  }
  cout << "# int_pos2=" << int_pos2 << " int_neg2=" << int_neg2 << " theta2=" << theta2 << endl;

  // For consistency with df_pos & df_neg, we use set 2
  const double theta = theta2;
  if (!(std::isfinite(theta) && theta > 0.0))
    throw runtime_error("Hybridisation weight theta must be positive and finite.");
  result_theta = ungapped_asymode ? theta1 : theta;
  if (!(std::isfinite(result_theta) && result_theta > 0.0))
    throw runtime_error("Integrated hybridisation weight must be positive and finite.");
  // Ungapped asymode continues the coefficient at xmax-1 with the logarithmic decay.
  const auto f_limit = ungapped_asymode ? xmax - 1.0 : numeric_limits<double>::infinity();
  // Energies are measured from the Fermi level on each branch. The error of the ODE method of adapt grows as Lambda^x
  // and can change the sign of f(x).
  const auto check_energy = [f_limit](const double energy, const double x, const string &file) {
    if (std::isfinite(energy) && energy > 0.0) return;
    ostringstream message;
    message << "Representative energies must be positive and finite";
    if (!file.empty())
      message << ": " << file << " gives E=" << energy << " at x=" << min(x, f_limit) << ". Calculate the tables with adapt --integral";
    throw runtime_error(message.str() + ".");
  };
  
  Table du0_neg(mMAX + 1), du0_pos(mMAX + 1);

  de_pos.resize(mMAX + 1);
  de_neg.resize(mMAX + 1);

  for (unsigned int m = 0; m <= mMAX; m++) {
    const auto lp = eps_pos(z + m + 2), up = eps_pos(z + m + 1);
    const auto lm = eps_neg(z + m + 2), um = eps_neg(z + m + 1);
    if (finite_gap() && !(boundary < lp && lp < up && up <= 1.0 && boundary < lm && lm < um && um <= 1.0))
      throw runtime_error("Hard-gap interval collapsed or unordered at m=" + to_string(m) + "; reduce mMAX.");
    du0_pos[m] = root_width_pos * rho_pos.normalized_amplitude(lp, up, root_theta);
    du0_neg[m] = root_width_neg * rho_neg.normalized_amplitude(lm, um, root_theta);

    if (flat_band == FlatBandDiscretization::Z) {
      de_pos[m] = width_pos * Eps_pos(z + m + 1, f_limit);
      de_neg[m] = width_neg * Eps_neg(z + m + 1, f_limit);
    } else {
      de_pos[m] = de_neg[m] = flat_interval_energy(flat_band, m, lp, up);
    }
    check_energy(de_pos[m], z + m + 1, f_pos_file);
    check_energy(de_neg[m], z + m + 1, f_neg_file);
    if (finite_gap()) {
      const auto inside = [](const double energy, const double lower, const double upper, const double amplitude) {
        return amplitude > 0.0 ? lower < energy && energy < upper : lower <= energy && energy <= upper;
      };
      if (!inside(de_pos[m], lp, up, du0_pos[m]) || !inside(de_neg[m], lm, um, du0_neg[m]))
        throw runtime_error("Representative energy outside its hard-gap shell at m=" + to_string(m)
                            + "; refine/regenerate FSOL tables or reduce mMAX.");
    }
  }

  double checksum = 0.0;
  for (unsigned int m = 0; m <= mMAX; m++) checksum += sqr(du0_pos[m]) + sqr(du0_neg[m]);
  if (!(std::isfinite(checksum) && checksum > 0.0))
    throw runtime_error("Wilson-state normalization is not positive and finite.");

  cout << "# 1-checksum=" << 1 - checksum << endl;

  // A large deviation probably indicates a serious problem!
  const double CHECKSUM_LIMIT = 1e-10;
  if (std::abs(1 - checksum) > CHECKSUM_LIMIT) {
    throw runtime_error("Checksum test failed.");
  }

  du_pos.resize(mMAX + 1);
  du_neg.resize(mMAX + 1);

  for (unsigned int m = 0; m <= mMAX; m++) {
    du_pos[m] = du0_pos[m] / sqrt(checksum);
    du_neg[m] = du0_neg[m] / sqrt(checksum);
  }

  for (unsigned int m = 0; m <= mMAX; m++) {
    cout << "# " << m << " " << du_pos[m] << " " << du_neg[m] << " " << de_pos[m] << " " << de_neg[m] << endl;
  }
  // Publish only after the entire star has passed numerical validation.
  ofstream THETA;
  const auto theta_filename = output_path("theta.dat");
  safe_open(THETA, theta_filename);
  THETA << setprecision(18) << result_theta << endl;
  close_output_checked(THETA, theta_filename);
}

void save_tables() {
  save(output_path("de_pos.dat"), de_pos);
  save(output_path("de_neg.dat"), de_neg);
  save(output_path("du_pos.dat"), du_pos);
  save(output_path("du_neg.dat"), du_neg);
}

void validate_star_tables() {
  const auto expected_size = static_cast<std::size_t>(mMAX) + 1;
  if (de_pos.size() != expected_size || de_neg.size() != expected_size || du_pos.size() != expected_size
      || du_neg.size() != expected_size)
    throw runtime_error("Loaded Wilson tables must each contain mMAX+1 values.");

  double checksum = 0.0;
  for (std::size_t index = 0; index < expected_size; ++index) {
    if (!(std::isfinite(de_pos[index]) && de_pos[index] > 0.0 && std::isfinite(de_neg[index])
          && de_neg[index] > 0.0))
      throw runtime_error("Loaded representative energies must be positive and finite.");
    if (finite_gap() && !(de_pos[index] >= boundary && de_pos[index] <= 1.0
                          && de_neg[index] >= boundary && de_neg[index] <= 1.0))
      throw runtime_error("Loaded representative energy violates the declared hard-gap band.");
    if (!(std::isfinite(du_pos[index]) && du_pos[index] >= 0.0 && std::isfinite(du_neg[index])
          && du_neg[index] >= 0.0))
      throw runtime_error("Loaded Wilson amplitudes must be nonnegative and finite.");
    checksum += sqr(du_pos[index]) + sqr(du_neg[index]);
  }
  constexpr double checksum_limit = 1e-10;
  if (!std::isfinite(checksum) || std::abs(1.0 - checksum) > checksum_limit)
    throw runtime_error("Loaded Wilson-table normalization failed.");
}

void load_tables() {
  load("de_pos.dat", de_pos);
  load("de_neg.dat", de_neg);
  load("du_pos.dat", du_pos);
  load("du_neg.dat", du_neg);

  Table theta_values;
  load("theta.dat", theta_values);
  if (theta_values.size() != 1 || !(std::isfinite(theta_values.front()) && theta_values.front() > 0.0))
    throw runtime_error("theta.dat must contain one positive finite value.");
  result_theta = theta_values.front();
  validate_star_tables();
}

class my_mpf {
  private:
  mpf_t val{};

  public:
  my_mpf() { mpf_init(val); }
  // Copy constructor is mendatory!
  my_mpf(const my_mpf &x) {
    mpf_init(val);
    mpf_set(val, x.val);
  }
  ~my_mpf() { mpf_clear(val); }
  inline operator mpf_t &() { return val; }
};

using vmpf = std::vector<my_mpf>;

// Fix normalization of u_{n,m}, v_{n,m} to 1. IMPORTANT: pass by
// reference!
void fix_norm(vmpf &up, vmpf &um, unsigned int mMAX_, size_t n = 0) {
  // Constants
  my_mpf mpZERO, mpONE;
  mpf_set_str(mpONE, "1.e0", 10);

  my_mpf sum, temp, tempsq;

  mpf_set(sum, mpZERO);
  for (unsigned int m = 0; m <= mMAX_; m++) {
    mpf_mul(tempsq, up[m], up[m]);
    mpf_add(sum, sum, tempsq);
    mpf_mul(tempsq, um[m], um[m]);
    mpf_add(sum, sum, tempsq);
  }
  if (mpf_cmp_d(sum, 0.) <= 0) NRG::lanczos_error(n, "zero vector norm");
  mpf_sqrt(temp, sum);

  for (unsigned int m = 0; m <= mMAX_; m++) {
    mpf_div(up[m], up[m], temp);
    mpf_div(um[m], um[m], temp);
  }
}

#define HIGHPREC(val) setw(30) << setprecision(16) << (val) << setprecision(PREC)

// Triagonalisation by iteration.
//
// INPUT: tables du_pos, du_neg, de_pos, de_neg
// OUTPUT: written to files "xi.dat" and "zeta.dat"

void tridiag(const double coefficient_scale) {
  if (tridiag_method == "rkpw") {
    vector<NRG::StarPoint> star;
    star.reserve(2 * (static_cast<size_t>(mMAX) + 1));
    // Preserve shell order, alternating signs from high to low shell energy.
    for (size_t m = 0; m <= mMAX; ++m) {
      star.push_back({de_pos[m], du_pos[m]});
      star.push_back({-de_neg[m], du_neg[m]});
    }
    const auto chain = NRG::scalar_star_to_chain(star, static_cast<size_t>(Nmax) + 1);
    result_xi = chain.xi;
    result_zeta = chain.zeta;
    for (size_t n = 0; n < result_xi.size(); ++n) {
      const auto hopping_scale = rescalexi ? SCALE(static_cast<int>(n + 1)) : 1.0;
      if (!std::isfinite(hopping_scale) || hopping_scale <= 0.0)
        throw runtime_error("rkpw: hopping rescaling factor must be positive and finite.");
      result_xi[n] = (chain.xi[n] / hopping_scale) * coefficient_scale;
      result_zeta[n] = chain.zeta[n] * coefficient_scale;
      if (!std::isfinite(result_xi[n]) || !std::isfinite(result_zeta[n])
          || (chain.xi[n] != 0.0 && result_xi[n] == 0.0) || (chain.zeta[n] != 0.0 && result_zeta[n] == 0.0))
        throw runtime_error("rkpw: scaled coefficient is nonfinite or underflowed.");
    }

    // Do not truncate coefficient files until the finite-star calculation succeeds.
    ofstream XI, ZETA;
    const auto xi_filename = output_path("xi.dat");
    const auto zeta_filename = output_path("zeta.dat");
    safe_open(XI, xi_filename);
    safe_open(ZETA, zeta_filename);
    cout << "Using scalar RKPW tridiagonalisation (preccpp unused)." << endl;
    for (size_t n = 0; n < result_xi.size(); ++n) {
      XI << result_xi[n] << endl;
      ZETA << result_zeta[n] << endl;
      cout << "  xi(" << n << ")=" << HIGHPREC(chain.xi[n]) << " --> " << HIGHPREC(result_xi[n]) << endl;
      cout << "zeta(" << n << ")=" << HIGHPREC(chain.zeta[n]) << endl;
    }
    close_output_checked(XI, xi_filename);
    close_output_checked(ZETA, zeta_filename);
    return;
  }

  ofstream XI, ZETA;
  const auto xi_filename = output_path("xi.dat");
  const auto zeta_filename = output_path("zeta.dat");
  result_xi.clear();
  result_zeta.clear();

  mpf_set_default_prec(preccpp);
  cout << "Using precision of " << preccpp << " bits." << endl;
  NRG::LanczosChecks checks;

  // Constants
  my_mpf mpZERO;

  // Temporary MP variables
  my_mpf temp, tempsq, sum;

  my_mpf mpxi;   // xi
  my_mpf xi2;    // xi^2
  my_mpf mpzeta; // zeta

  my_mpf xi_prev, xi2_prev; // values in previous iteration

  vmpf up(mMAX + 1);
  vmpf up_prev(mMAX + 1);
  vmpf up_prev2(mMAX + 1);
  vmpf um(mMAX + 1);
  vmpf um_prev(mMAX + 1);
  vmpf um_prev2(mMAX + 1);
  vmpf ep1(mMAX + 1);
  vmpf em1(mMAX + 1);
  vmpf ep2(mMAX + 1);
  vmpf em2(mMAX + 1);
  for (unsigned int m = 0; m <= mMAX; m++) {
    if (!isfinite(du_pos[m]) || !isfinite(du_neg[m]) || !isfinite(de_pos[m]) || !isfinite(de_neg[m]))
      throw invalid_argument("Lanczos: nonfinite star coefficient.");
    mpf_set_d(up_prev[m], du_pos[m]);
    mpf_set_d(um_prev[m], du_neg[m]);
    mpf_set_d(ep1[m], de_pos[m]);
    mpf_set_d(em1[m], de_neg[m]);
    mpf_mul(ep2[m], ep1[m], ep1[m]);
    mpf_mul(em2[m], em1[m], em1[m]);
  }

  fix_norm(up_prev, um_prev, mMAX);
  checks.add(up_prev, um_prev);

  for (unsigned int n = 0; n <= Nmax; n++) {
    // Calculate zeta_n, xi2_n and xi_n
    mpf_set(mpzeta, mpZERO);
    mpf_set(xi2, mpZERO);
    for (unsigned int m = 0; m <= mMAX; m++) {
      // up_prev = u^+_{n,m}
      mpf_mul(tempsq, up_prev[m], up_prev[m]);
      mpf_mul(temp, tempsq, ep2[m]);
      mpf_add(xi2, xi2, temp);
      mpf_mul(temp, tempsq, ep1[m]);
      mpf_add(mpzeta, mpzeta, temp);

      // um_prev = u^-_{n,m}
      mpf_mul(tempsq, um_prev[m], um_prev[m]);
      mpf_mul(temp, tempsq, em2[m]);
      mpf_add(xi2, xi2, temp);
      mpf_mul(temp, tempsq, em1[m]);
      mpf_sub(mpzeta, mpzeta, temp);
    }

    // subtract xi^2_{n-1}
    mpf_sub(xi2, xi2, xi2_prev);

    // subtract zeta^2_n
    mpf_mul(tempsq, mpzeta, mpzeta);
    mpf_sub(xi2, xi2, tempsq);

    if (mpf_cmp_d(xi2, 0.) <= 0) NRG::lanczos_error(n, "non-positive squared hopping");

    mpf_sqrt(mpxi, xi2);

    // compute u_{n+1,m}, v_{n+1,m}
    for (unsigned int m = 0; m <= mMAX; m++) {
      // zeta=zeta_n
      mpf_sub(temp, ep1[m], mpzeta);
      // up_prev[m]=u_{n,m}
      mpf_mul(up[m], temp, up_prev[m]);

      // xi_prev=xi_{n-1}, up_prev2=u_{n-1,m}
      mpf_mul(temp, xi_prev, up_prev2[m]);
      mpf_sub(up[m], up[m], temp);

      // xi=xi_n
      mpf_div(up[m], up[m], mpxi);

      mpf_neg(temp, em1[m]);
      mpf_sub(temp, temp, mpzeta);
      mpf_mul(um[m], temp, um_prev[m]);
      mpf_mul(temp, xi_prev, um_prev2[m]);
      mpf_sub(um[m], um[m], temp);
      mpf_div(um[m], um[m], mpxi);
    }

    fix_norm(up, um, mMAX, n);
    checks.add(up, um);

    // Recalculate xi, xi2
    mpf_set(sum, mpZERO);
    for (unsigned int m = 0; m <= mMAX; m++) {
      mpf_mul(temp, up[m], up_prev[m]);
      mpf_mul(temp, temp, ep1[m]);
      mpf_add(sum, sum, temp);
      mpf_mul(temp, um[m], um_prev[m]);
      mpf_mul(temp, temp, em1[m]);
      mpf_sub(sum, sum, temp);
    }
    mpf_set(mpxi, sum);
    mpf_mul(xi2, mpxi, mpxi);

    // Save results
    double dxi       = mpf_get_d(mpxi);
    double dzeta     = mpf_get_d(mpzeta);
    double coef_xi   = dxi / (rescalexi == true ? SCALE(n + 1) : 1.0);
    double coef_zeta = dzeta; // NEVER RESCALED!!!
    
    coef_xi = coef_xi * coefficient_scale; // by analogy with initial.m
    coef_zeta = coef_zeta * coefficient_scale;

    NRG::check_lanczos_coefficients(n, dxi, dzeta, coef_xi, coef_zeta);
    result_xi.push_back(coef_xi);
    result_zeta.push_back(coef_zeta);

    cout << "  xi(" << n << ")=" << HIGHPREC(dxi) << " --> " << HIGHPREC(coef_xi) << endl;
    cout << "zeta(" << n << ")=" << HIGHPREC(dzeta) << endl;

    // Store results from previous iteration
    mpf_set(xi_prev, mpxi);
    mpf_set(xi2_prev, xi2);

    for (unsigned int m = 0; m <= mMAX; m++) {
      mpf_set(um_prev2[m], um_prev[m]);
      mpf_set(up_prev2[m], up_prev[m]);
      mpf_set(um_prev[m], um[m]);
      mpf_set(up_prev[m], up[m]);
    }
  }
  safe_open(XI, xi_filename);
  safe_open(ZETA, zeta_filename);
  for (const auto x : result_xi) XI << x << '\n';
  for (const auto x : result_zeta) ZETA << x << '\n';
  close_output_checked(XI, xi_filename);
  close_output_checked(ZETA, zeta_filename);
}

void calc_tables(const FlatBandDiscretization flat_band, const double flat_band_center, const optional<size_t> asymode_channel) {
  const bool initializer_asymode = asymode_channel.has_value();
  if (band != "flat") {
    const auto suffix = initializer_asymode && *asymode_channel > 1 ? to_string(*asymode_channel) : string{};
    load_rho(Pstr("dos", "Delta.dat") + suffix);
    if (adapt) { load_g(); }
    const auto directory = initializer_asymode ? filesystem::path(Pstr("solpath", "..")) : filesystem::path{};
    load_f(directory, initializer_asymode, suffix);
  } else {
    // Flat band
    const double mindbl = numeric_limits<double>::min();
    Vec v;
    v.push_back(make_pair(mindbl, 0.5));
    if (density_interpolation == NRG::Tools::InterpolationMethod::steffen)
      v.push_back(make_pair(0.5, 0.5));
    v.push_back(make_pair(1.0, 0.5));
    vecrho_pos = v;
    vecrho_neg = v;
  }

  init_rho();

  tables(flat_band, flat_band_center, initializer_asymode);

  if (nrgchain_tables_save) { save_tables(); }
}

void reset_calculation_state() {
  params.clear();
  Lambda = LAMBDA();
  z = 0.0;
  xmax = 0.0;
  mMAX = 0;
  Nmax = 0;
  bandrescale = 1.0;
  rescalexi = false;
  preccpp = 0;
  tridiag_method = "rkpw";
  vecrho_pos.clear();
  vecrho_neg.clear();
  rho_pos = NRG::Tools::TabulatedDensity();
  rho_neg = NRG::Tools::TabulatedDensity();
  mesh_pos = NRG::Tools::LogMesh<LinInt>();
  mesh_neg = NRG::Tools::LogMesh<LinInt>();
  f_pos = LinInt();
  f_neg = LinInt();
  f_pos_file.clear();
  f_neg_file.clear();
  de_pos.clear();
  de_neg.clear();
  du_pos.clear();
  du_neg.clear();
  adapt = false;
  hardgap = false;
  boundary = 0.0;
  density_interpolation = NRG::Tools::InterpolationMethod::linear;
  band.clear();
  nrgchain_tables_save = false;
  nrgchain_tables_load = false;
  nrgchain_tridiag = true;
  result_xi.clear();
  result_zeta.clear();
  result_theta = 0.0;
  nrgchain_output_dir = ".";
}

namespace NRG::Tools::NrgChain {

namespace {

void apply_mode(const TableMode mode) {
  if (mode == TableMode::SaveOnly) {
    nrgchain_tables_load = false;
    nrgchain_tables_save = true;
    nrgchain_tridiag = false;
  }
  if (mode == TableMode::LoadAndTridiagonalize) {
    nrgchain_tables_load = true;
    nrgchain_tables_save = false;
    nrgchain_tridiag = true;
  }
}

#ifndef NRGCHAIN_NO_MAIN
const char *mode_name(const TableMode mode) {
  switch (mode) {
    case TableMode::Calculate: return "parameter-file";
    case TableMode::SaveOnly: return "save-only";
    case TableMode::LoadAndTridiagonalize: return "load-and-tridiagonalize";
  }
  return "unknown";
}

void report_configuration(const TableMode mode) {
  if (command_line_verbosity == 0) return;
  NRG::Tools::ConfigurationReport report("nrgchain");
  report.value("verbosity", command_line_verbosity);
  report.value("parameter_file", command_line_param_filename);
  report.value("output_directory", nrgchain_output_dir);
  report.value("mode", mode_name(mode));
  report.value("Lambda", Lambda);
  report.value("z", z);
  report.value("xmax", xmax);
  report.value("Nmax", Nmax);
  if (params.contains("mMAX"))
    report.value("mMAX", mMAX);
  else
    report.resolved("mMAX", mMAX, NRG::Tools::default_star_length_rule(finite_gap()));
  if (nrgchain_tables_load) report.resolved("band", "inactive", "tables_load=true");
  else report.value("band", band);
  report.value("bandrescale", bandrescale);
  report.value("adapt", adapt);
  report.value("hardgap", hardgap);
  if (hardgap) report.value("boundary", boundary);
  else report.resolved("boundary", "inactive", "hardgap=false");
  if (finite_gap() && !nrgchain_tables_load && band != "flat") report.value("representative_interpolation", "energy-linear, no extrapolation");
  report.value("rescalexi", rescalexi);
  report.value("tridiag_method", tridiag_method);
  if (tridiag_method == "lanczos")
    report.value("gmp_precision", preccpp);
  else
    report.resolved("gmp_precision", "inactive", "tridiag_method=rkpw; preccpp unused");
  report.value("output_precision", PREC);
  const auto density_method = NRG::Tools::interpolation_method_name(density_interpolation);
  if (nrgchain_tables_load) {
    report.resolved("density_source", "inactive", "tables_load=true");
    report.resolved("density_interpolation", "inactive", "tables_load=true");
    report.resolved("density_integration", "inactive", "tables_load=true");
    report.resolved("dos", "inactive", "tables_load=true");
    report.resolved("g_positive", "inactive", "tables_load=true");
    report.resolved("g_negative", "inactive", "tables_load=true");
    report.resolved("f_positive", "inactive", "tables_load=true");
    report.resolved("f_negative", "inactive", "tables_load=true");
  } else if (band == "flat") {
    report.value("density_source", "flat");
    report.resolved("density_interpolation", density_method, "flat density is interpolation-independent");
    report.value("density_integration", "exact interpolant primitive");
    report.resolved("dos", "inactive", "flat band");
    report.resolved("g_positive", "inactive", "flat band");
    report.resolved("g_negative", "inactive", "flat band");
    report.resolved("f_positive", "inactive", "flat band");
    report.resolved("f_negative", "inactive", "flat band");
  } else {
    report.value("density_source", "file");
    if (params.contains("density_interpolation"))
      report.value("density_interpolation", density_method);
    else
      report.resolved("density_interpolation", density_method, "parameter default");
    report.value("density_integration", "exact interpolant primitive");
    report.value("dos", Pstr("dos", "Delta.dat"));
    if (adapt) {
      report.value("g_positive", "GSOL.dat");
      report.value("g_negative", "GSOLNEG.dat");
    } else {
      report.resolved("g_positive", "inactive", "adapt=false");
      report.resolved("g_negative", "inactive", "adapt=false");
    }
    report.value("f_positive", "FSOL.dat");
    report.value("f_negative", "FSOLNEG.dat");
  }
  if (mode == TableMode::Calculate) {
    report.value("tables_save", nrgchain_tables_save);
    report.value("tables_load", nrgchain_tables_load);
    report.value("tridiagonalize", nrgchain_tridiag);
  } else {
    report.resolved("tables_save", nrgchain_tables_save, "command mode override");
    report.resolved("tables_load", nrgchain_tables_load, "command mode override");
    report.resolved("tridiagonalize", nrgchain_tridiag, "command mode override");
  }

  if (nrgchain_tables_load)
    report.value("theta_input", "theta.dat");
  else
    report.value("theta_output", output_path("theta.dat"));

  if (nrgchain_tridiag) {
    report.value("xi_output", output_path("xi.dat"));
    report.value("zeta_output", output_path("zeta.dat"));
  } else {
    report.resolved("xi_output", "inactive", "tridiagonalize=false");
    report.resolved("zeta_output", "inactive", "tridiagonalize=false");
  }

  const auto report_table = [&report](const string &key, const string &filename) {
    if (nrgchain_tables_load)
      report.value(key + "_input", filename);
    else if (nrgchain_tables_save)
      report.value(key + "_output", output_path(filename));
    else
      report.resolved(key, "not persisted", "tables_save=false");
  };
  report_table("de_positive_table", "de_pos.dat");
  report_table("de_negative_table", "de_neg.dat");
  report_table("du_positive_table", "du_pos.dat");
  report_table("du_negative_table", "du_neg.dat");
  report.write(cerr);
}
#endif

WilsonData make_result() {
  WilsonData data;
  data.channels.push_back(WilsonChannel{result_theta, result_xi, result_zeta});
  return data;
}

WilsonData run_calculation(const TableMode mode, const filesystem::path &output_dir, const FlatBandDiscretization flat_band,
                           const double flat_band_center, const optional<size_t> asymode_channel = nullopt) {
  nrgchain_output_dir = output_dir;
  set_parameters();
  apply_mode(mode);
  if (nrgchain_tables_load && nrgchain_tables_save)
    throw invalid_argument("nrgchain_tables_load and nrgchain_tables_save cannot both be true.");
  if (!nrgchain_tables_load) {
    NRG::Tools::require_band(params);
    NRG::Tools::refuse_dos_with_flat_band(params);
    if (band != "flat" && band != "adapt" && band != "asymode" && band != "manual")
      throw invalid_argument("band=" + band + " is not available in nrgchain. Set band=flat, or band=asymode for a tabulated hybridization function.");
  }
  if (!nrgchain_tables_load && adapt && (finite_gap() || band == "flat"))
    throw invalid_argument("Scalar hard-gap and analytic flat-band generation require adapt=false.");
  if (flat_band != FlatBandDiscretization::Z && (band != "flat" || finite_gap() || nrgchain_tables_load))
    throw invalid_argument("Y and C require directly generated ungapped flat-band tables.");
  if (flat_band == FlatBandDiscretization::Y && rescalexi)
    throw invalid_argument("Y requires unrescaled Wilson coefficients.");
  if (!std::isfinite(flat_band_center) || std::abs(flat_band_center) >= 1.0)
    throw invalid_argument("The flat-band center must be finite and in (-1, 1).");
  if (flat_band_center != 0.0 && (band != "flat" || hardgap || nrgchain_tables_load || flat_band != FlatBandDiscretization::Z))
    throw invalid_argument("A shifted flat band requires directly generated ungapped Z tables.");
#ifndef NRGCHAIN_NO_MAIN
  report_configuration(mode);
#endif

  if (nrgchain_tables_load) {
    load_tables();
  } else {
    calc_tables(flat_band, flat_band_center, asymode_channel);
  }

  if (nrgchain_tridiag) tridiag(asymode_channel ? 1.0 : bandrescale);

  return make_result();
}

WilsonData calculate_from_parameters(const std::map<std::string, std::string> &param_values, const TableMode mode,
                                     const filesystem::path &output_dir, StarData *star, const FlatBandDiscretization flat_band,
                                     const double flat_band_center, const optional<size_t> asymode_channel) {
  reset_calculation_state();
  params = param_values;
  if (asymode_channel) params.insert_or_assign("band", "asymode");
  auto wilson = run_calculation(mode, output_dir, flat_band, flat_band_center, asymode_channel);
  if (star) *star = {std::move(de_pos), std::move(de_neg), std::move(du_pos), std::move(du_neg)};
  return wilson;
}

} // namespace

WilsonData calculate_from_params(const std::map<std::string, std::string> &param_values, const TableMode mode,
                                 const filesystem::path &output_dir, StarData *star, const FlatBandDiscretization flat_band,
                                 const double flat_band_center) {
  return calculate_from_parameters(param_values, mode, output_dir, star, flat_band, flat_band_center, nullopt);
}

WilsonData calculate_asymode_from_params(const std::map<std::string, std::string> &param_values,
                                        const filesystem::path &output_dir, StarData *star, const size_t channel) {
  return calculate_from_parameters(param_values, TableMode::Calculate, output_dir, star, FlatBandDiscretization::Z, 0.0, channel);
}

std::vector<double> load_manual_table(const filesystem::path &path, const std::size_t count) {
  std::ifstream input(path);
  const auto filename = path.string();
  if (!input) throw std::runtime_error("Can't open manual Wilson table " + filename);
  std::vector<double> values;
  values.reserve(count);
  for (std::string line; values.size() < count && std::getline(input, line);) {
    if (const auto comment = line.find('#'); comment != std::string::npos) line.resize(comment);
    std::istringstream row(line);
    std::string value, extra;
    if (!(row >> value)) continue;
    if (row >> extra)
      throw std::runtime_error(filename + " requires one coefficient per line, without an index column: " + line);
    values.push_back(parse_parameter_double(value, filename));
  }
  if (values.size() < count)
    throw std::runtime_error(filename + " requires at least " + std::to_string(count) + " coefficients");
  return values;
}

std::vector<std::complex<double>> load_manual_complex_table(const filesystem::path &path, const std::size_t count) {
  std::ifstream input(path);
  const auto filename = path.string();
  if (!input) throw std::runtime_error("Can't open manual Wilson table " + filename);
  std::vector<std::complex<double>> values;
  values.reserve(count);
  for (std::string line; values.size() < count && std::getline(input, line);) {
    if (const auto comment = line.find('#'); comment != std::string::npos) line.resize(comment);
    std::istringstream row(line);
    std::string real, imag, extra;
    if (!(row >> real)) continue;
    row >> imag;
    if (row >> extra) throw std::runtime_error(filename + " requires one real or two complex columns");
    values.emplace_back(parse_parameter_double(real, filename), imag.empty() ? 0.0 : parse_parameter_double(imag, filename));
  }
  if (values.size() < count)
    throw std::runtime_error(filename + " requires at least " + std::to_string(count) + " coefficients");
  return values;
}

WilsonData load_manual_chain(const filesystem::path &directory, const std::size_t channels, const unsigned nmax) {
  WilsonData result;
  result.channels.reserve(channels);
  for (std::size_t ch = 0; ch < channels; ++ch) {
    const auto suffix = channels == 1 ? std::string(".dat") : std::to_string(ch + 1) + ".dat";
    const auto theta_file = directory / ("theta" + suffix);
    const auto theta = load_manual_table(theta_file, 1).front();
    if (theta < 0.0) throw std::invalid_argument(theta_file.string() + " requires a nonnegative hybridization weight");
    const auto count = static_cast<std::size_t>(nmax) + 1;
    result.channels.push_back({theta, load_manual_table(directory / ("xi" + suffix), count),
                               load_manual_table(directory / ("zeta" + suffix), count)});
  }
  return result;
}

WilsonChannel tridiagonalize_star(const std::map<std::string, std::string> &param_values,
                                  const std::filesystem::path &output_dir, const StarData &star, const double theta) {
  reset_calculation_state();
  params = param_values;
  nrgchain_output_dir = output_dir;
  set_parameters();
  if (!(std::isfinite(theta) && theta > 0.0))
    throw std::invalid_argument("Integrated hybridization weight must be positive and finite.");
  de_pos = star.ep;
  de_neg = star.em;
  du_pos = star.u0p;
  du_neg = star.u0m;
  validate_star_tables();
  tridiag(bandrescale);
  return {theta, std::move(result_xi), std::move(result_zeta)};
}

WilsonData calculate_from_file(const std::string &param_filename, const TableMode mode,
                               const filesystem::path &output_dir) {
  reset_calculation_state();
  parser(param_filename);
  return run_calculation(mode, output_dir, FlatBandDiscretization::Z, 0.0);
}

} // namespace NRG::Tools::NrgChain

#ifndef NRGCHAIN_NO_MAIN
int main(int argc, char *argv[]) {
  if (NRG::Tools::report_version_if_requested(argc, argv, "nrgchain")) return EXIT_SUCCESS;
  try {
    clock_t start_clock = clock();

    about();
    const auto options = cmd_line(argc, argv);
    command_line_verbosity = options.verbosity;
    command_line_param_filename = options.param_filename;
    NRG::Tools::NrgChain::calculate_from_file(options.param_filename, options.mode);

    clock_t end_clock = clock();
    cout << "# Elapsed " << double(end_clock - start_clock) / CLOCKS_PER_SEC << " s" << endl;
  } catch (const std::exception &e) {
    cerr << "nrgchain: error: " << e.what() << endl;
    return EXIT_FAILURE;
  } catch (...) {
    cerr << "nrgchain: error: unknown exception" << endl;
    return EXIT_FAILURE;
  }
}
#endif
