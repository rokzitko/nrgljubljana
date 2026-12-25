// specmoments - Compute spectral moments from raw spectal data
// Ljubljana code, Rok Zitko, rok.zitko@ijs.si

// CHANGE LOG
// 25.8.2015 - first version

#include <cstddef>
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

#include <unistd.h>
#include <getopt.h>

#include <common/version.hpp>

#include "../common/diagnostics.hpp"
#include "spectrum_file.hpp"

using namespace std;

int verbosity     = 0;
bool one          = false;   // For Nz=1, no subdirs.
double filterlow  = 0.0;     // filter all input data points with |omega|<filterlow
double filterhigh = DBL_MAX; // filter all input data points with |omega|>filterhigh
bool posonly      = false;   // keep only positive omega
bool negonly      = false;   // keep only negative omega
bool central      = false;   // central or raw moments?

// Multi-column support
int nrcol = 1; // Number of columns
int col   = 1; // Which y column are we interested in?

string name;
int Nz;

const int COUT_PREC = 16;

void about(ostream &F = cout) {
  F << "specmoments - spectral moment calculation tool" << endl;
}

void usage(ostream &F = cout) {
  F << "Usage: specmoments <name> <Nz>\n";
  F << endl;
  F << "Optional parameters:" << endl;
  F << " -h, --help -- show help (when used as sole cmd line switch)" << endl;
  F << " -v -- show resolved configuration and verbose diagnostics on stderr" << endl;
  F << " -vv -- increase verbosity further" << endl;
  F << " -V, --version -- show project version and exit" << endl;
  F << " -o -- for Nz=1, read <name> directly instead of 1/<name>" << endl;
  F << " -l -- filter out low-frequency raw data" << endl;
  F << " -h -- filter out high-frequency raw data" << endl;
  F << " -p -- positive frequencies only" << endl;
  F << " -n -- negative frequencies only" << endl;
  F << " -c -- central moments" << endl;
  F << endl;
  F << "Output: <mom0> <mom1> <mom2> <mom3> <mom4>" << endl;
}

void cmd_line(int argc, char *argv[]) {
  if (argc == 2 && (string(argv[1]) == "-h" || string(argv[1]) == "--help")) {
    usage();
    exit(EXIT_SUCCESS);
  }
  int c;
  while ((c = getopt(argc, argv, "vol:h:pnc")) != -1) {
    switch (c) {
      case 'v':
        ++verbosity;
        break;
      case 'o': one = true; break;
      case 'l':
        filterlow = atof(optarg);
        break;
      case 'h':
        filterhigh = atof(optarg);
        break;
      case 'p':
        posonly = true;
        break;
      case 'n':
        negonly = true;
        break;
      case 'c': central = true; break;
      default: abort();
    }
  }
  int remaining = argc - optind;
  if (remaining != 2) {
    about(verbosity > 0 ? cerr : cout);
    usage();
    exit(1);
  }
  name = string(argv[optind]);
  Nz   = atoi(argv[optind + 1]);
  assert(Nz >= 1);
  if (verbosity > 0) {
    about(cerr);
    NRG::Tools::ConfigurationReport report("specmoments");
    report.value("verbosity", verbosity);
    report.value("input", name);
    report.value("input_layout", one && Nz == 1 ? "single-file" : "numbered-directories");
    report.value("input_format", "native-binary");
    report.value("Nz", Nz);
    report.value("input_columns", 1 + nrcol);
    report.value("weight_column", col + 1);
    report.value("filter_low", filterlow);
    report.value("filter_high", filterhigh);
    report.value("positive_only", posonly);
    report.value("negative_only", negonly);
    report.value("moment_mode", central ? "central" : "raw");
    report.value("averaging", "equal-weight-1/Nz");
    report.value("output", "stdout");
    report.value("output_values", 5);
    report.value("output_precision", COUT_PREC);
    report.write(cerr);
    cerr << "Processing: " << name << " Nz=" << Nz << endl;
  }
}

vector<vector<double>> buffers; // binary data buffers
vector<int> sizes;              // sizes of buffers

typedef map<double, double> mapdd;
using vec = vector<double>;

mapdd spec;           // Spectrum
unsigned int nr_spec; // Number of raw spectrum points
vec vfreq, vspec;     // Same info as spectrum, but in vector<double> form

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
  if (begin_pos == ios::pos_type(-1) || end_pos == ios::pos_type(-1) || end_pos < begin_pos) {
    cerr << "Error determining size of file " << filename << endl;
    exit(1);
  }
  const auto file_len = end_pos - begin_pos;
  if (!std::in_range<size_t>(file_len) || !std::in_range<streamsize>(file_len)) {
    cerr << "Input binary file " << filename << " is too large." << endl;
    exit(1);
  }
  const auto len = static_cast<size_t>(file_len);
  const auto row_count = static_cast<size_t>(rows);
  if (len % sizeof(double) != 0 || (len / sizeof(double)) % row_count != 0) {
    cerr << "Input binary file " << filename << " has incomplete row data." << endl;
    exit(1);
  }
  const auto element_count = len / sizeof(double);
  if (!std::in_range<int>(element_count) || element_count > vector<double>().max_size()) {
    cerr << "Input binary file " << filename << " is too large." << endl;
    exit(1);
  }
  const auto nr = static_cast<int>(element_count / row_count); // number of lines
  if (verbosity > 0) cerr << "len=" << len << " nr=" << nr << " data points" << endl;
  // Allocate the read buffer. The data will be kept in memory for the
  // duration of the calculation!
  auto buffer = std::vector<double>(element_count);
  f.seekg(0, ios::beg); // Return to the beginning of the file.
  f.read(reinterpret_cast<char *>(buffer.data()), static_cast<streamsize>(file_len));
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
      if (I == spec.end()) {
        spec[freq] = value;
      } else {
        I->second += value;
      }
    }
  }
  nr_spec = spec.size();
  if (verbosity > 0) { cerr << nr_spec << " unique frequencies." << endl; }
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
  if (verbosity > 0) { cerr << "Total weight=" << sum << endl; }
  assert(vfreq.size() == nr_spec && vspec.size() == nr_spec);
}

void filter() {
  for (unsigned int j = 0; j < nr_spec; j++) {
    if (std::abs(vfreq[j]) < filterlow) vspec[j] = 0.0;
    if (std::abs(vfreq[j]) > filterhigh) vspec[j] = 0.0;
    if (vfreq[j] < 0.0 && posonly) vspec[j] = 0.0;
    if (vfreq[j] > 0.0 && negonly) vspec[j] = 0.0;
  }
}

// Moments about 0
void moments() {
  double mom0 = 0.0, mom1 = 0.0, mom2 = 0.0, mom3 = 0.0, mom4 = 0.0;
  for (unsigned int j = 0; j < nr_spec; j++) {
    mom0 += vspec[j];
    mom1 += vspec[j] * vfreq[j];
    mom2 += vspec[j] * pow(vfreq[j], 2);
    mom3 += vspec[j] * pow(vfreq[j], 3);
    mom4 += vspec[j] * pow(vfreq[j], 4);
  }
  // Important: no normalization!
  if (verbosity > 0) {
    cerr << endl;
    cerr << "0. raw moment = " << mom0 << endl;
    cerr << "1. raw moment = " << mom1 << endl;
    cerr << "2. raw moment = " << mom2 << endl;
    cerr << "3. raw moment = " << mom3 << endl;
    cerr << "4. raw moment = " << mom4 << endl;
  }
  cout << mom0 << " " << mom1 << " " << mom2 << " " << mom3 << " " << mom4;
  cout << endl;
}

// Moments about the mean
void central_moments() {
  double mom0 = 0.0, mom1 = 0.0, mom2 = 0.0, mom3 = 0.0, mom4 = 0.0;
  for (unsigned int j = 0; j < nr_spec; j++) {
    mom0 += vspec[j];
    mom1 += vspec[j] * vfreq[j];
    mom2 += vspec[j] * pow(vfreq[j], 2);
    mom3 += vspec[j] * pow(vfreq[j], 3);
    mom4 += vspec[j] * pow(vfreq[j], 4);
  }
  if (verbosity > 0) {
    cerr << endl;
    cerr << "0. raw moment = " << mom0 << endl;
    cerr << "1. raw moment = " << mom1 << endl;
    cerr << "2. raw moment = " << mom2 << endl;
    cerr << "3. raw moment = " << mom3 << endl;
    cerr << "4. raw moment = " << mom4 << endl;
  }
  const double weight = mom0;
  if (weight == 0.0) {
    cerr << "Error: total spectral weight is zero." << endl;
    exit(1);
  }
  const double mean   = mom1 / weight;
  double cmom2 = 0.0, cmom3 = 0.0, cmom4 = 0.0;
  for (unsigned int j = 0; j < nr_spec; j++) {
    cmom2 += vspec[j] * pow(vfreq[j] - mean, 2);
    cmom3 += vspec[j] * pow(vfreq[j] - mean, 3);
    cmom4 += vspec[j] * pow(vfreq[j] - mean, 4);
  }
  // Normalize by total weight
  cmom2 /= weight;
  cmom3 /= weight;
  cmom4 /= weight;
  const double sigma    = sqrt(cmom2); // std. deviation
  const double skewness = sigma == 0.0 ? 0.0 : cmom3 / pow(sigma, 3);
  const double kurtosis = sigma == 0.0 ? 0.0 : cmom4 / pow(sigma, 4) - 3.0;
  if (verbosity > 0) {
    cerr << endl;
    cerr << "0. moment (weight) = " << mom0 << endl;
    cerr << "1. moment          = " << mom1 << endl;
    cerr << endl;
    cerr << "2. central moment  = " << cmom2 << endl;
    cerr << "3. central moment  = " << cmom3 << endl;
    cerr << "4. central moment  = " << cmom4 << endl;
    cerr << endl;
    cerr << "mean               = " << mean << endl;
    cerr << "sigma (std dev)    = " << sigma << endl;
    cerr << "skewness           = " << skewness << endl;
    cerr << "kurtosis           = " << kurtosis << endl;
  }
  cout << mom0 << " " << mom1 << " " << cmom2 << " " << cmom3 << " " << cmom4;
  cout << endl;
}

int main(int argc, char *argv[]) {
  if (NRG::Tools::report_version_if_requested(argc, argv, "specmoments")) return EXIT_SUCCESS;
  cmd_line(argc, argv);
  cout << setprecision(COUT_PREC);
  cerr << setprecision(COUT_PREC);
  read_files();
  merge();
  filter();
  if (central)
    central_moments();
  else
    moments();
}
