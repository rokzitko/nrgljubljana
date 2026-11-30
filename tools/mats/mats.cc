// mats - evaluation of Green's functions at Matsubara frequencies
// Ljubljana code Rok Zitko, rok.zitko@ijs.si

// CHANGE LOG
// 16.11.2012 - first version based on the 'broaden' tool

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
#include <complex>
#include <stdexcept>

#include <unistd.h>
#include <getopt.h>

#include <common/version.hpp>

#include "../common/diagnostics.hpp"
#include "spectrum_file.hpp"

using namespace std;

int verbosity     = 0;
double T;                 // temperature parameter
bool one          = false; // For Nz=1, no subdir.
char particle_stat = 'f';  // f)ermionic, b)osonic

// Multi-column support
int nrcol = 1; // Number of columns
int col   = 1; // Which y column are we interested in?

string name;      // filename of binary files containing the raw data
string output = "spec.dat"; // output filename
int Nz;           // Number of spectra (1..Nz)
int nrmats;       // Number of Matsubara points
vector<vector<double>> buffers; // binary data buffers
vector<int> sizes;              // sizes of buffers

// Use high precision.
const int SAVE_PREC = 18;
const int COUT_PREC = 18;

using cmpl = complex<double>;
typedef map<double, cmpl> mapdc;
typedef map<double, double> mapdd;
using vec = vector<double>;
using cvec = vector<cmpl>;

mapdd spec;           // Spectrum
unsigned int nr_spec; // Number of raw spectrum points
vec vfreq, vspec;     // Same info as spectrum, but in vector<double> form
mapdd intspec;        // Integrated spectrum

cvec mesh; // Frequency mesh
cvec G;    // Green's function

void usage(ostream &F = cout) {
  F << "Usage: mats [options] <name> <Nz> <T> <nrmats>" << endl;
  F << endl;
  F << "Optional parameters:" << endl;
  F << " -h, --help -- show help" << endl;
  F << " -v -- show resolved configuration and verbose diagnostics on stderr" << endl;
  F << " -vv -- increase verbosity further" << endl;
  F << " -V, --version -- show project version and exit" << endl;
  F << " -o -- read <name> directly for Nz=1" << endl;
  F << " -b -- use bosonic Matsubara frequencies (fermionic by default)" << endl;
  F << " -O <file> -- output filename (spec.dat by default)" << endl;
  F << " -2 -- use the 2nd column for weight values (complex spectra)" << endl;
  F << " -3 -- use the 3rd column for weight values (complex spectra)" << endl;
}

void cmd_line(int argc, char *argv[]) {
  const option long_options[] = {
    {"help", no_argument, nullptr, 'h'},
    {nullptr, 0, nullptr, 0},
  };
  int c;
  while ((c = getopt_long(argc, argv, "hvo23bO:", long_options, nullptr)) != -1) {
    switch (c) {
      case 'h':
        usage();
        exit(EXIT_SUCCESS);
      case 'v': ++verbosity; break;
      case 'o': one = true; break;
      case 'b': particle_stat = 'b'; break;
      case 'O': output = optarg; break;
      case '2':
        nrcol = 2;
        col   = 1;
        break;
      case '3':
        nrcol = 2;
        col   = 2;
        break;
      default: abort();
    }
  }
  int remaining = argc - optind; // arguments left
  if (remaining != 4) {
    usage();
    exit(1);
  }
  name = string(argv[optind]);   // Name of spectral density files
  Nz   = atoi(argv[optind + 1]); // Number of z-values
  if (!(Nz >= 1)) throw std::invalid_argument("Nz must be greater than or equal to 1.");
  T = atof(argv[optind + 2]); // Temperature
  if (!(T > 0.0)) throw std::invalid_argument("T must be greater than 0.");
  nrmats = atoi(argv[optind + 3]); // Number of Matsubara points
  if (!(nrmats >= 1)) throw std::invalid_argument("nrmats must be greater than or equal to 1.");
  if (verbosity > 0) {
    NRG::Tools::ConfigurationReport report("mats");
    report.value("verbosity", verbosity);
    report.value("input", name);
    report.value("input_layout", one && Nz == 1 ? "single-file" : "numbered-directories");
    report.value("input_format", "native-binary");
    report.value("output", output);
    report.value("Nz", Nz);
    report.value("temperature", T);
    report.value("matsubara_points", nrmats);
    report.value("statistics", particle_stat == 'f' ? "fermionic" : "bosonic");
    const auto first_frequency = particle_stat == 'f' ? M_PI * T : 0.0;
    const auto last_index = static_cast<double>(nrmats - 1);
    const auto last_frequency = particle_stat == 'f' ? (2.0 * last_index + 1.0) * M_PI * T
                                                     : 2.0 * last_index * M_PI * T;
    report.resolved("matsubara_first_frequency", first_frequency, "statistics, temperature, and first index");
    report.resolved("matsubara_last_frequency", last_frequency, "statistics, temperature, and point count");
    report.value("input_columns", 1 + nrcol);
    report.value("weight_column", col + 1);
    report.value("averaging", "equal-weight-1/Nz");
    report.value("output_format", "text-frequency-real-imaginary");
    report.value("output_precision", SAVE_PREC);
    report.write(cerr);
  }
  cout << "Processing: " << name << endl;
  cout << "Nz=" << Nz << " T=" << T << " nrmats=" << nrmats << endl;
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
  if (one && Nz == 1)
    filename = name;
  else
    filename = tostring(i) + "/" + name;
  if (NRG::SpectrumFile::is_hdf5_path(filename)) {
    buffers[i] = NRG::SpectrumFile::ordinary_columns(filename, 1 + nrcol, col);
    if (!std::in_range<int>(buffers[i].size())) throw std::length_error("Spectrum is too large: " + filename);
    sizes[i] = static_cast<int>(buffers[i].size()) / (1 + nrcol);
    return;
  }
  ifstream f(filename.c_str(), ios::in | ios::binary);
  if (!f.good() || f.eof() || !f.is_open()) {
    cerr << "Error opening file " << filename << endl;
    exit(1);
  }
  if (verbosity > 0) cerr << "Reading " << filename << endl;
  const int rows = 1 + nrcol; // number of elements in a line
  // Determine the number of records
  f.seekg(0, ios::beg);
  const ios::pos_type begin_pos = f.tellg();
  f.seekg(0, ios::end);
  const ios::pos_type end_pos = f.tellg();
  const long len              = end_pos - begin_pos;
  if (len % (rows * sizeof(double)) != 0) throw std::runtime_error("Input binary file has incomplete row data.");
  const int nr = len / (rows * sizeof(double)); // number of lines
  if (verbosity > 0) cerr << "len=" << len << " nr=" << nr << " data points" << endl;
  // Allocate the read buffer. The data will be kept in memory for the
  // duration of the calculation!
  auto buffer = vector<double>(rows * nr);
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
  if (verbosity > 0) {
    // Check normalization.
    double sum = 0.0;
    for (int j = 0; j < nr; j++) sum += buffers[i][rows * j + col];
    cerr << "Weight=" << sum << endl;
  }
}

// Load all the input data.
void read_files() {
  buffers.resize(Nz + 1);
  sizes.resize(Nz + 1);
  for (int i = 1; i <= Nz; i++) load(i);
}

// Combine data from all NRG runs (z-averaging).
void merge() {
  const int rows = 1 + nrcol; // number of elements in a line
  // Sum weight corresponding to equal frequencies.  Map of
  // (frequency,weight) pairs is used for this purpose.
  for (int i = 1; i <= Nz; i++) {
    for (int l = 0; l < sizes[i]; l++) {
      double &freq      = buffers[i][rows * l];
      double &value     = buffers[i][rows * l + col];
      auto I = spec.find(freq);
      if (I == spec.end())
        spec[freq] = value;
      else
        I->second += value;
    }
  }
  nr_spec = spec.size();
  if (verbosity > 0) cerr << nr_spec << " unique frequencies." << endl;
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
  if (verbosity > 0) cerr << "Total weight=" << sum << endl;
  assert(vfreq.size() == nr_spec && vspec.size() == nr_spec);
}

// Matsubara frequency (WITHOUT the imaginary unit)
// Starting from n=0
double omegan(int n) {
  if (particle_stat == 'f') return T * M_PI * (2 * n + 1);
  if (particle_stat == 'b') return T * M_PI * (2 * n);
  cerr << "oops. particle_stat=" << particle_stat << endl;
  exit(1);
}

// Matsubara frequencuy (WITH the i factor)
cmpl iomegan(int n) { return omegan(n) * cmpl(0, 1); }

// Create a mesh on which the output Green's function will be computed.
void make_mesh(cvec &mesh_) {
  for (int i = 0; i < nrmats; i++) mesh_.push_back(iomegan(i));
}

void compute(const cvec &mesh_, cvec &G_) {
  const int nr_mesh = mesh_.size();
  if (verbosity > 0) cerr << "Computing. nr_mesh=" << nr_mesh << endl;
  G_.resize(nr_mesh);
  for (int i = 0; i < nr_mesh; i++) {
    const cmpl &z = mesh_[i];
    G_[i]          = 0.0;
    for (unsigned int j = 0; j < nr_spec; j++) G_[i] += vspec[j] / (z - vfreq[j]);
  }
}

// Save a map of (double,double) pairs to a file.
void save(const string filename, const cvec &x, const cvec &y) {
  if (verbosity > 0) cerr << "Saving " << filename << endl;
  ofstream F(filename.c_str());
  if (!F) {
    cerr << "Failed to open " << filename << " for writing." << endl;
    exit(1);
  }
  F << setprecision(SAVE_PREC);
  assert(x.size() == y.size());
  unsigned int nr = x.size();
  for (unsigned int i = 0; i < nr; i++) {
    assert(x[i].real() == 0.0);
    F << x[i].imag() << " " << y[i].real() << " " << y[i].imag() << endl;
  }
}

int main(int argc, char *argv[]) {
  if (NRG::Tools::report_version_if_requested(argc, argv, "mats")) return EXIT_SUCCESS;
  try {
    cout << "mats - thermal Green's function evaluation tool" << endl;
    cout << setprecision(COUT_PREC);
    cerr << setprecision(COUT_PREC);
    cmd_line(argc, argv);
    read_files();
    merge();
    make_mesh(mesh);
    compute(mesh, G);
    save(output, mesh, G);
  } catch (const std::exception &e) {
    cerr << "mats: error: " << e.what() << endl;
    return EXIT_FAILURE;
  } catch (...) {
    cerr << "mats: error: unknown exception" << endl;
    return EXIT_FAILURE;
  }
}
