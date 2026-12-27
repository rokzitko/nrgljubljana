// bw - Adaptive broadening of spectral functions obtained using NRG.

// Approach from A. Freyn, S. Florens, PRB 79, 121102(R) (2009).

// CHANGE LOG
// 24.9.2009 - bmin - minimal b(w)
//           - dynamic mesh
// 28.9.2009 - option 'one'
// 12.1.2010 - missing header added
// 14.6.2010 - rescale 'avg' by q in calc_b()
// 22.10.2010 - removed some overzealous assertion checks

#include <exception>
#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <ios>
#include <istream>
#include <ostream>
#include <cmath>
#include <cstdlib>
#include <cassert>
#include <cfloat>
#include <utility>
#include <vector>
#include <map>
#include <string>
#include <algorithm>
#include <stdexcept>

#include <unistd.h>
#include <getopt.h>

#include <common/version.hpp>

#include "../common/diagnostics.hpp"
#include "../common/mesh_range.hpp"
#include "spectrum_file.hpp"

using namespace std;

bool verbose            = false; // output verbosity level
bool veryverbose        = false; // horribly detailed output
double broaden_min      = 1e-7;  // parameters defining the frequency mesh
double broaden_max      = 2.0;
bool max_given          = false;
double broaden_ratio    = 1.01;
int nr_iter             = 10;    // number of iterations to perform
double trim             = -999;  // the lowest (abs) frequency for output
bool enforce_positivity = false; // Enforce A(w) to be positive
double b0;                       // initial broadening parameter, b_0
double bmin     = -999;          // the smallest b(omega) allowed
double q        = 1.0;           // regularization parameter
bool savemore   = false;         // save intermediate results for A(w) and b(w)
bool saveall    = false;         // save all quantities (integrated DOS, etc.)
double dyn_mesh = -999;          // if > 0, the mesh is dynamically refined
bool one        = false;         // For Nz=1, no subdir.
bool bmin_was_sentinel = false;
bool trim_was_sentinel = false;

string name;      // filename of binary files containing the raw data
int Nz;           // Number of spectra (1..Nz)
vector<vector<double>> buffers; // binary data buffers
vector<int> sizes;              // sizes of buffers

typedef map<double, double> mapdd;
using vec = vector<double>;

mapdd spec;           // Spectrum
unsigned int nr_spec; // Number of raw spectrum points
vec vfreq, vspec;     // Same info as spectrum, but in vector<double> form
mapdd intspec;        // Integrated spectrum

vec b; // Broadening coefficients (associated with data points!)

vec mesh; // Frequency mesh

vec a;                // Spectral function [current approximation]
vec inta, intb, intc; // Integrated spectral functions

void usage(ostream &F = cout) { 
  F << "Usage: bw [-h] [-v|-vv] [-psSo] [-m min] [-M max] [-r ratio] [-n nr_iter] [-t trim] [-q q]\n"
       "          [-x bmin] [-d dyn_mesh] <name> <b0> <Nz>\n";
  F << "  -h, --help      show this help\n";
  F << "  -v              print resolved configuration and enable verbose diagnostics\n";
  F << "  -vv             enable very verbose diagnostics\n";
  F << "  -V, --version   print version and exit\n";
  F << "  -m min, -M max  limits of the frequency mesh (default: 1e-7, 2;\n";
  F << "                  the upper limit is higher if the spectrum extends beyond 1)\n";
  F << "  -r ratio        ratio of consecutive mesh frequencies (default: 1.01)\n";
  F << "  -n nr_iter      number of self-consistency iterations (default: 10)\n";
  F << "  -t trim         smallest |omega| in the output (default: 10*min)\n";
  F << "  -p              replace negative values of the spectral function by zero\n";
  F << "  -q q            regularization parameter of the width b(omega) (default: 1)\n";
  F << "  -x bmin         smallest width b(omega) (default: ratio-1)\n";
  F << "  -d dyn_mesh     refine the mesh dynamically for this error ratio (default: fixed mesh)\n";
  F << "  -s              save the spectral function and the width from every iteration\n";
  F << "  -S              save all intermediate quantities\n";
  F << "  -o              for Nz=1, read <name> directly instead of 1/<name>\n";
}

void cmd_line(int argc, char *argv[]) {
  static const option long_options[] = {
    {"help", no_argument, nullptr, 'h'},
    {nullptr, 0, nullptr, 0}
  };
  int c;
  while ((c = getopt_long(argc, argv, "hvm:M:r:n:t:pq:sSx:d:o", long_options, nullptr)) != -1) {
    switch (c) {
      case 'h':
        usage();
        exit(EXIT_SUCCESS);

      case 'v':
        if (verbose) veryverbose = true;
        verbose = true;
        break;

      case 'm':
        broaden_min = atof(optarg);
        break;

      case 'M':
        broaden_max = atof(optarg);
        max_given = true;
        break;

      case 'r':
        broaden_ratio = atof(optarg);
        break;

      case 'n':
        nr_iter = atoi(optarg);
        break;

      case 't':
        trim = atof(optarg);
        break;

      case 'p':
        enforce_positivity = true;
        break;

      case 'q':
        q = atof(optarg);
        break;

      case 's': savemore = true; break;

      case 'S': saveall = true; break;

      case 'x':
        bmin = atof(optarg);
        break;

      case 'd':
        dyn_mesh = atof(optarg);
        break;

      case 'o': one = true; break;

      default: abort();
    }
  }

  int remaining = argc - optind; // arguments left

  if (remaining != 3) {
    usage();
    exit(1);
  }
  name = string(argv[optind]);   // Name of spectral density files
  b0   = atof(argv[optind + 1]); // Parameter b0 (asymptotic broadening)
  if (!(b0 > 0.0)) throw std::invalid_argument("b0 must be greater than 0.");
  Nz = atoi(argv[optind + 2]); // Number of z-values
  if (!(Nz >= 1)) throw std::invalid_argument("Nz must be greater than or equal to 1.");

  cout << "Processing: " << name << endl;
  cout << "b0=" << b0 << " Nz=" << Nz << endl;
}

string tostring(int i) {
  ostringstream S;
  S << i;
  return S.str();
}

// Load a file containing binary representation of raw spectral density.
// The grid is not assumed to be uniform.
void load(int i) {
  // i-th z-value defines the name of the directory where the results of
  // the NRG calculation are contained.
  string filename;
  if (one && Nz == 1) {
    filename = name;
  } else {
    filename = tostring(i) + "/" + name;
  }
  if (NRG::SpectrumFile::is_hdf5_path(filename)) {
    buffers[i] = NRG::SpectrumFile::ordinary_columns(filename, 2, 1);
    if (!std::in_range<int>(buffers[i].size())) throw std::length_error("Spectrum is too large: " + filename);
    sizes[i] = static_cast<int>(buffers[i].size()) / 2;
    return;
  }
  ifstream f(filename.c_str(), ios::in | ios::binary);
  if (!f.good() || f.eof() || !f.is_open()) {
    cerr << "Error opening file " << filename << endl;
    exit(1);
  }
  if (verbose) { cerr << "Reading " << filename << endl; }

  // Determine the number of records
  f.seekg(0, ios::beg);
  const ios::pos_type begin_pos = f.tellg();
  f.seekg(0, ios::end);
  const ios::pos_type end_pos = f.tellg();
  const long len              = end_pos - begin_pos;
  if (len % (2 * sizeof(double)) != 0) throw std::runtime_error("Input binary file has incomplete data pairs.");
  const int nr = len / (2 * sizeof(double)); // number of pairs of double
  if (verbose) { cerr << "len=" << len << " nr=" << nr << " data points" << endl; }

  // Allocate the read buffer. The data will be kept in memory for the
  // duration of the calculation!
  auto buffer = vector<double>(2 * nr);
  f.seekg(0, ios::beg); // Return to the beginning of the file.
  f.read((char *)buffer.data(), len);
  if (f.fail()) {
    cerr << "Error reading " << filename << endl;
    exit(1);
  }
  f.close();

  // Keep record of the the buffer and its size.
  buffers[i] = std::move(buffer);
  sizes[i]   = nr;

  if (verbose) {
    // Check normalization to 1.
    double sum = 0.0;
    for (int j = 0; j < nr; j++) sum += buffers[i][2 * j + 1];
    cerr << "Weight=" << sum << endl;
  }
}

// Load all the input data.
void read_files() {
  buffers.resize(Nz + 1);
  sizes.resize(Nz + 1);

  for (int i = 1; i <= Nz; i++) { load(i); }
}

// Combine data from all NRG runs (z-averaging).
void merge() {
  // Sum weight corresponding to equal frequencies.  Map of
  // (frequency,weight) pairs is used for this purpose.
  for (int i = 1; i <= Nz; i++) {
    for (int l = 0; l < sizes[i]; l++) {
      double &freq      = buffers[i][2 * l];
      double &value     = buffers[i][2 * l + 1];
      auto I = spec.find(freq);
      if (I == spec.end()) {
        spec[freq] = value;
      } else {
        I->second += value;
      }
    }
  }

  nr_spec = spec.size();
  if (verbose) { cerr << nr_spec << " unique frequencies." << endl; }

  // Normalize weight by 1/Nz, determine total weight, and store the
  // (frequency,weight) data in the form of linear vectors for faster
  // access in the ensuing calculations.
  double sum = 0.0;
  for (auto & I : spec) {
    const double weight = (I.second /= Nz); // Normalize weight on the fly
    const double freq   = I.first;
    vfreq.push_back(freq);
    vspec.push_back(weight);
    sum += weight;
  }
  if (verbose) { cerr << "Total weight=" << sum << endl; }
  assert(vfreq.size() == nr_spec && vspec.size() == nr_spec);
}

// Calculate integrated spectral function of (a) defined on the mesh (mesh)
// and store the results in a vector (inta). Trapezoid rule is used to
// perform the integration.
void integrate_a(const vec &a_, const vec &mesh_, vec &inta_) {
  assert(a_.size() == mesh_.size());

  double sum   = 0.0;
  const int nr = a_.size();
  inta_.resize(nr);
  inta_[0] = 0.0;

  for (int i = 1; i < nr; i++) {
    assert(mesh_[i] > mesh_[i - 1]);
    sum += (a_[i] + a_[i - 1]) * (mesh_[i] - mesh_[i - 1]) / 2.0; // Trapezoid rule
    inta_[i] = sum;                                            // Integrated spectrum up to current freq
  }

  if (verbose) { cerr << "Total weight=" << sum << endl; }
}

// inta = \int [-infty, omega]
// intb = \int [0, omega]
// intc = \int [+infty, omega]
void combinations(const vec &mesh_, const vec &inta_, vec &intb_, vec &intc_) {
  const int nr = mesh_.size();
  intb_.resize(nr);
  intc_.resize(nr);

  // Determine the value at omega=0
  double omega0 = -1;
  for (int i = 1; i < nr; i++) {
    if (mesh_[i - 1] < 0.0 && mesh_[i] > 0.0) {
      omega0 = (inta_[i - 1] + inta_[i]) / 2.0;
      break;
    }
  }

  // The value at +infty
  const double omegainf = inta_[nr - 1];

  for (int i = 0; i < nr; i++) {
    intb_[i] = inta_[i] - omega0;
    intc_[i] = omegainf - inta_[i];
  }
}

// Create a mesh on which the output spectral function will be computed.
void make_mesh(vec &mesh_) {
  if (!std::isfinite(broaden_ratio) || broaden_ratio <= 1.0)
    throw std::invalid_argument("broaden_ratio must be finite and greater than 1.");
  if (!std::isfinite(broaden_max) || broaden_max <= 0.0)
    throw std::invalid_argument("broaden_max must be finite and greater than 0.");
  if (!std::isfinite(broaden_min) || broaden_min <= 0.0)
    throw std::invalid_argument("broaden_min must be finite and greater than 0.");
  if (broaden_min >= broaden_max)
    throw std::invalid_argument("broaden_min must be smaller than broaden_max.");

  const auto advance = [](const double current) {
    const double next = current * broaden_ratio;
    if (!std::isfinite(next) || !(next > current))
      throw std::runtime_error("Frequency mesh generation failed to make progress.");
    return next;
  };

  double z = broaden_min;
  for (; z < broaden_max; z = advance(z)) {
    mesh_.push_back(z);
    mesh_.push_back(-z);
  }

  // One more point to ensure that the point 'broaden_max' is part of the
  // full frequency interval.
  z = advance(z);
  mesh_.push_back(z);
  mesh_.push_back(-z);

  if (verbose) { cerr << "Maximal frequency=" << z << endl; }

  sort(mesh_.begin(), mesh_.end());
}

// Create an initial approximation for the frequency dependent broadening
// function b(omega).
void initial_b(vec &b_) {
  b_.resize(nr_spec);
  for (unsigned int i = 0; i < nr_spec; i++) { b_[i] = b0; }
}

// The modified log-Gaussian broadening function.
// E is the output energy, omega the energy of a delta-peak contribution.
// Normalization issue: since alpha is associated with a particular
// delta peak, the broadened function is still normalized to one since
// alpha is a constant [for that particular contribution].
double bfnc(double E, double alpha, double omega) {
  const double div = alpha * std::abs(E) * sqrt(M_PI);

  const double gamma = alpha / 4.0;
  const double ln    = log(E / omega);

  const double eksponent = -pow(ln / alpha - gamma, 2);

  const double res = exp(eksponent) / div;

  return res;
}

void refine_mesh(vec &mesh_, const vec &a_) {
  assert(mesh_.size() == a_.size());
  assert(mesh_.size() >= 6); // minimal meaningful mesh size

  const int nr = mesh_.size();

  vec newmesh;

  // Negative part of the spectrum
  newmesh.push_back(mesh_[0]);
  double newpt1 = -sqrt(mesh_[0] * mesh_[1]);
  if (mesh_[0] < newpt1 && newpt1 < mesh_[1]) newmesh.push_back(newpt1); // always refine here, if still possible!
  newmesh.push_back(mesh_[1]);
  for (int i = 2; i < nr && mesh_[i] < 0.0; i++) {
    const double deriv       = (a_[i - 2] - a_[i - 1]) / (mesh_[i - 2] - mesh_[i - 1]);
    const double y_predicted = a_[i - 1] + deriv * (mesh_[i] - mesh_[i - 1]);
    const double y           = a_[i];
    const double error_ratio = std::abs((y - y_predicted) / y);
    if (error_ratio > dyn_mesh) {
      // add one additional mesh point!
      // geometric average!
      double newpt = -sqrt(mesh_[i] * mesh_[i - 1]);
      // Only add a point if it is actually distinct from its
      // neighbours. This check is necessary in the presence of
      // singularities.
      if (mesh_[i - 1] < newpt && newpt < mesh_[i]) newmesh.push_back(newpt);
    }
    newmesh.push_back(mesh_[i]);
  }

  // Positive part of the spectrum
  newmesh.push_back(mesh_[nr - 1]);
  double newpt2 = sqrt(mesh_[nr - 1] * mesh_[nr - 2]);
  if (mesh_[nr - 2] < newpt2 && newpt2 < mesh_[nr - 1]) newmesh.push_back(newpt2); // always refine here!
  newmesh.push_back(mesh_[nr - 2]);
  for (int i = (nr - 1) - 2; i > 0 && mesh_[i] > 0.0; i--) {
    const double deriv       = (a_[i + 2] - a_[i + 1]) / (mesh_[i + 2] - mesh_[i + 1]);
    const double y_predicted = a_[i + 1] + deriv * (mesh_[i] - mesh_[i + 1]);
    const double y           = a_[i];
    const double error_ratio = std::abs((y - y_predicted) / y);
    if (error_ratio > dyn_mesh) {
      double newpt = +sqrt(mesh_[i] * mesh_[i + 1]);
      if (mesh_[i] < newpt && newpt < mesh_[i + 1]) newmesh.push_back(newpt);
    }
    newmesh.push_back(mesh_[i]);
  }

  sort(newmesh.begin(), newmesh.end());

  // Trick: avoid copying!
  mesh_.swap(newmesh);
}

// Note: vector 'a' is resized to match the length of vector 'mesh'. The
// mesh can thus dynamically change from iteration to iteration.
void broaden(const vec &mesh_, vec &a_, const vec &b_) {
  const int nr_mesh = mesh_.size();

  if (verbose) { cerr << "Broadening. nr_mesh=" << nr_mesh << endl; }

  a_.resize(nr_mesh);

  for (int i = 0; i < nr_mesh; i++) {
    const double &outputfreq = mesh_[i];
    a_[i]                     = 0.0;
    for (unsigned int j = 0; j < nr_spec; j++) {
      const double &omega = vfreq[j];
      bool sameSign       = (outputfreq < 0.0) == (omega < 0.0);
      if (sameSign) { a_[i] += vspec[j] * bfnc(outputfreq, b_[j], omega); }
    }

    // Enforce positivity
    if (a_[i] < 0.0 && enforce_positivity) {
      if (veryverbose) { cerr << "Warning: a(" << outputfreq << ")=" << a_[i] << endl; }
      a_[i] = 1e-16;
    }
  }
}

// Save a map of (double,double) pairs to a file.
void save(const string filename0, const mapdd &m, int iter = 0, double trim_ = 0.0) {
  const string filename = filename0 + (iter > 0 ? tostring(iter) : "") + ".dat";

  if (verbose) { cerr << "Saving " << filename << endl; }

  ofstream F(filename.c_str());
  if (!F) {
    cerr << "Failed to open " << filename << " for writing." << endl;
    exit(1);
  }

  for (auto I : m) {
    if (trim_ != 0.0 && std::abs(I.first) < trim_) { continue; }
    F << I.first << " " << I.second << endl;
  }
}

// Save pairs taken respectively from (mesh) and (data).
void save(const string filename0, const vec &mesh_, const vec &data, int iter = 0, double trim_ = 0.0) {
  const string filename = filename0 + (iter > 0 ? tostring(iter) : "") + ".dat";
  if (verbose) { cerr << "Saving " << filename << endl; }

  ofstream F(filename.c_str());
  if (!F) {
    cerr << "Failed to open " << filename << " for writing." << endl;
    exit(1);
  }

  assert(mesh_.size() == data.size());
  int nr = mesh_.size();
  for (int i = 0; i < nr; i++) {
    const double x = mesh_[i];
    const double y = data[i];
    if (trim_ != 0.0 && std::abs(x) < trim_) { continue; }
    if (std::isfinite(data[i])) {
      F << x << " " << y << endl;
    } else {
      if (veryverbose) { cerr << "Warning: " << i << " not finite." << endl; }
    }
  }
}

// Eq. (7) in the paper of Freyn & Florens
void calc_b(const vec &logd1, const vec &logd2, vec &bb) {
  const unsigned int n = logd1.size();
  bb.resize(n);

  for (unsigned int i = 0; i < n; i++) {
    const double part1 = 1.0 / (q + std::abs(logd1[i]));
    const double part2 = 1.0 / (q + std::abs(logd2[i]));
    const double avg   = q * (part1 + part2) / 2.0;
    bb[i]              = b0 * avg;
  }
}

// Calculate a logarithmic derivative of (inta).
// We take dlog f/dlog omega = Delta (log f)/Delta (log omega)
// = (log f_1-log f_0)/(log omega_1-log omega_0)
// = log(f_1/f_0) / log(omega_1/omega_0).
void calc_deriv(const vec &inta_, vec &deriv) {
  if (verbose) { cerr << "Calculating a logarithmic derivative." << endl; }

  int nr = inta_.size();
  deriv.resize(nr);
  deriv[0] = 0.0;

  for (int i = 1; i < nr; i++) {
    const double &w0 = mesh[i - 1];
    const double &w1 = mesh[i];
    const double &f0 = inta_[i - 1];
    const double &f1 = inta_[i];
    assert(w1 > w0);
    const double log1 = log(f1 / f0);
    if (!std::isfinite(log1)) {
      if (veryverbose) { cerr << "Warning: log1 not finite at w0=" << w0 << endl; }
    }

    const double log2 = log(std::abs(w1 / w0));
    assert(std::isfinite(log2));

    const double d = log1 / log2;

    if (std::isfinite(d)) {
      deriv[i] = d;
    } else {
      deriv[i] = 0.0;
    }
  }
}

typedef pair<double, double> Pair;
using Vec = vector<Pair>;

// Linear interpolation class
class LinInt {
  protected:
  Vec vec;               // tabulated data
  int len{};               // length of vec
  int index{};             // index of the interval where last x was found
  double x0{}, x1{};         // last x was in [x0:x1]
  double f0{}, f1{};         // f(x0), f(x1)
  double deriv{};          // (f1-f0)/(x1-x0)
  double xmin{}, xmax{};     // lowest and highest x contained in vec
  double fxmin{}, fxmax{};   // f(xmin), f(xmax)

  public:
  LinInt()= default;
  LinInt(Vec &in_vec) : vec(in_vec) {
    len              = vec.size();
    index            = -1;
    xmin             = vec.front().first;
    fxmin            = vec.front().second;
    xmax             = vec.back().first;
    fxmax            = vec.back().second;
  };
  void findindex(double x);
  double operator()(double x);
};

// Serach for the interval so that x is contained in [x0:x1].
void LinInt::findindex(double x) {
  if (index == -1) {
    // When interpolation class object is constructed, index is
    // initialized to -1. We have no prior knowledge, thus we search in
    // the full interval.
    for (int i = 0; i < len - 1; i++) {
      x0 = vec[i].first;
      x1 = vec[i + 1].first;
      if (x0 <= x && x <= x1) {
        index = i;
        break;
      }
    }
  } else {
    if (x >= x1) {
      for (int i = index + 1; i < len - 1; i++) {
        x0 = vec[i].first;
        x1 = vec[i + 1].first;
        if (x0 <= x && x <= x1) {
          index = i;
          break;
        }
      }
    } else {
      for (int i = index - 1; i >= 0; i--) {
        x0 = vec[i].first;
        x1 = vec[i + 1].first;
        if (x0 <= x && x <= x1) {
          index = i;
          break;
        }
      }
    }
  }

  if (!(0 <= index && index < len && x0 <= x && x <= x1)) {
    cerr << "findindex() error."
         << " x=" << x << " x0=" << x0 << " x1=" << x1 << " index=" << index << " len=" << len << endl;
    exit(1);
  }

  f0             = vec[index].second;     // f(x0)
  f1             = vec[index + 1].second; // f(x1)
  double Delta_y = f1 - f0;
  double Delta_x = x1 - x0;
  deriv          = Delta_y / Delta_x;
}

// Return y(x) using linear interpolation between the tabulated values.
double LinInt::operator()(double x) {
  // Extrapolate if necessary
  if (x <= xmin) { return fxmin; }
  if (x >= xmax) { return fxmax; }

  if (index == -1 || !(x0 <= x && x < x1)) {
    findindex(x);
  }

  double dx = x - x0;
  return f0 + deriv * dx;
}

void recalc_b(const vec &mesh_, const vec &bpos, const vec &bneg, vec &b_) {
  if (verbose) { cerr << "Recalculating b(omega)" << endl; }

  const unsigned int sizepos = bpos.size();
  Vec Vecbpos(sizepos);
  for (unsigned int i = 0; i < sizepos; i++) {
    Vecbpos[i].first  = mesh_[i];
    Vecbpos[i].second = bpos[i];
  }
  LinInt fpos(Vecbpos);

  const unsigned int sizeneg = bneg.size();
  Vec Vecbneg(sizeneg);
  for (unsigned int i = 0; i < sizeneg; i++) {
    Vecbneg[i].first  = mesh_[i];
    Vecbneg[i].second = bneg[i];
  }
  LinInt fneg(Vecbneg);

  for (unsigned int i = 0; i < nr_spec; i++) {
    const double new_b = (vfreq[i] < 0.0 ? fneg(vfreq[i]) : fpos(vfreq[i]));
    assert(new_b > 0.0);
    b_[i] = (new_b > bmin ? new_b : bmin);
  }
}

// Set default values which depend on the chosen values of other
// parameters.
void defaults() {
  bmin_was_sentinel = bmin < 0.0;
  trim_was_sentinel = trim < 0.0;
  if (dyn_mesh > 0.0) {
    // Dynamic mesh
    if (bmin < 0.0) { bmin = 0.0; }
  } else {
    // Fixed mesh
    if (bmin < 0.0) { bmin = broaden_ratio - 1.0; }
    assert(bmin <= b0);
  }

  if (trim < 0.0) { trim = broaden_min * 10; }
}

void report_configuration() {
  NRG::Tools::ConfigurationReport report("bw");
  report.value("verbosity", veryverbose ? 2 : 1);
  report.value("input_name", name);
  report.value("Nz", Nz);
  report.value("one_file_mode", one);
  report.value("input_layout", one && Nz == 1 ? "direct" : "numbered_subdirectories");
  report.value("input_mode", "native_binary_pairs");
  report.value("kernel", "modified_log_gaussian");
  report.value("b0", b0);
  if (bmin_was_sentinel) {
    report.resolved("bmin", bmin, dyn_mesh > 0.0 ? "dynamic-mesh default" : "broaden_ratio-1");
  } else {
    report.value("bmin", bmin);
  }
  report.value("regularization_q", q);
  report.value("iterations", nr_iter);
  report.value("broaden_min", broaden_min);
  if (max_given) {
    report.value("broaden_max", broaden_max);
  } else {
    report.resolved("broaden_max", broaden_max, "2, extended to twice the highest frequency of the spectrum");
  }
  report.value("broaden_ratio", broaden_ratio);
  report.value("mesh_mode", dyn_mesh > 0.0 ? "dynamic" : "fixed");
  if (dyn_mesh <= 0.0) {
    report.resolved("dynamic_mesh_threshold", "disabled",
                    dyn_mesh < 0.0 ? "negative sentinel" : "non-positive setting");
  } else {
    report.value("dynamic_mesh_threshold", dyn_mesh);
  }
  const auto [mesh_min, mesh_max] = minmax_element(mesh.begin(), mesh.end());
  report.resolved("mesh_points", mesh.size(), "generated frequency mesh");
  report.resolved("mesh_min", *mesh_min, "generated frequency mesh");
  report.resolved("mesh_max", *mesh_max, "generated frequency mesh");
  if (trim_was_sentinel) {
    report.resolved("trim", trim, "10*broaden_min");
  } else {
    report.value("trim", trim);
  }
  report.value("enforce_positivity", enforce_positivity);
  report.value("save_intermediate", savemore);
  report.value("save_all", saveall);
  report.value("integration", "trapezoidal");
  report.value("derivative", "logarithmic_finite_difference");
  report.value("b_interpolation", "linear");
  report.value("spectrum_output_pattern", "a<iteration>.dat");
  report.value("b_output_pattern", savemore ? "b<iteration>.dat" : "disabled");
  report.write(cerr);
}

int main(int argc, char *argv[]) {
  if (NRG::Tools::report_version_if_requested(argc, argv, "bw")) return EXIT_SUCCESS;
  try {
    cout << "bw - Adaptive broadening tool" << endl;
    cout << setprecision(16);
    cerr << setprecision(16);

    cmd_line(argc, argv);
    defaults();
    read_files();
    merge();

    if (!max_given) broaden_max = NRG::Tools::extended_mesh_limit(broaden_max, broaden_ratio, vfreq, vspec);
    make_mesh(mesh);
    if (verbose) report_configuration();
    initial_b(b);

    if (savemore) { save("b", vfreq, b, 0, trim); }

    for (int iter = 1; iter <= nr_iter; iter++) {
      broaden(mesh, a, b);

      if (savemore || iter == nr_iter) { save("a", mesh, a, iter, trim); }

      integrate_a(a, mesh, inta);
      if (saveall) { save("inta", mesh, inta, iter); }

      // inta = \int [-infty, omega]
      // intb = \int [0, omega]
      // intc = \int [+infty, omega]
      combinations(mesh, inta, intb, intc);
      if (saveall) {
        save("intb", mesh, intb, iter);
        save("intc", mesh, intc, iter);
      }

      vec deriva, derivb, derivc;

      calc_deriv(inta, deriva);
      calc_deriv(intb, derivb);
      calc_deriv(intc, derivc);

      if (saveall) {
        save("deriva", mesh, deriva, iter);
        save("derivb", mesh, derivb, iter);
        save("derivc", mesh, derivc, iter);
      }

      vec bpos;
      calc_b(derivb, derivc, bpos);

      vec bneg;
      calc_b(deriva, derivb, bneg);

      recalc_b(mesh, bpos, bneg, b);

      if (saveall) {
        save("bpos", mesh, bpos, iter);
        save("bneg", mesh, bneg, iter);
      }
      if (savemore) { save("b", vfreq, b, iter, trim); }

      if (dyn_mesh > 0.0) { refine_mesh(mesh, a); }
    }
  } catch (const std::exception &e) {
    cerr << "bw: error: " << e.what() << endl;
    return EXIT_FAILURE;
  } catch (...) {
    cerr << "bw: error: unknown exception" << endl;
    return EXIT_FAILURE;
  }
}
