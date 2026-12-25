// intavg - Averaging with interpolation
// Part of "NRG Ljubljana", Rok Zitko, rok.zitko@ijs.si

// CHANGE LOG
// 25.8.2009 - first version
// 12.1.2010 - missing header added

#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <ios>
#include <istream>
#include <ostream>
#include <cmath>
#include <cstdlib>
#include <cerrno>
#include <climits>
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
#include "../common/tabulated.hpp"

using namespace std;

int verbosity = 0;
string name;              // filename of binary files containing the raw data
int Nz;                   // Number of spectra (1..Nz)

typedef pair<double, double> Pair;
using Vec = vector<Pair>;
using dvec = vector<double>;

vector<Vec> input; // input data
dvec mesh;         // output mesh

void usage(ostream &F = cout) {
  F << "Usage: intavg [options] <name> <Nz>\n"
    << "  -h, --help     show this help\n"
    << "  -v             show resolved configuration on standard error\n"
    << "  -vv            increase verbosity further\n"
    << "  -V, --version  show project version\n";
}

void cmd_line(int argc, char *argv[]) {
  static const option long_options[] = {
    {"help", no_argument, nullptr, 'h'},
    {nullptr, 0, nullptr, 0},
  };
  int c;
  while ((c = getopt_long(argc, argv, "hv", long_options, nullptr)) != -1) {
    switch (c) {
      case 'h':
        usage();
        exit(EXIT_SUCCESS);

      case 'v': ++verbosity; break;

      default: abort();
    }
  }

  int remaining = argc - optind; // arguments left

  if (remaining != 2) {
    usage();
    exit(1);
  }
  name = string(argv[optind]);   // Name of spectral density files
  // Number of z-values
  char *end = nullptr;
  errno = 0;
  const auto count = strtol(argv[optind + 1], &end, 10);
  if (end == argv[optind + 1] || *end != '\0' || errno != 0 || count < 1 || count > INT_MAX) {
    cerr << "intavg: Nz must be a positive integer: " << argv[optind + 1] << endl;
    exit(1);
  }
  Nz = static_cast<int>(count);
}

string tostring(int i) {
  ostringstream S;
  S << i;
  return S.str();
}

Vec load(int i) {
  // i-th z-value defines the name of the directory where the results of
  // the NRG calculation are contained.
  const string filename = tostring(i) + "/" + name;

  ifstream f(filename.c_str());
  if (!f.good() || f.eof() || !f.is_open()) {
    cerr << "Error opening file " << filename << endl;
    exit(1);
  }
  if (verbosity >= 1) { cerr << "Reading " << filename << endl; }

  Vec data;
  try {
    data = NRG::Tools::read_strict_pairs(f, filename);
  } catch (const std::exception &error) {
    cerr << "intavg: " << error.what() << endl;
    exit(1);
  }
  // The interpolation needs increasing abscissas. A point may be repeated, but it must have a single value.
  sort(data.begin(), data.end());
  data.erase(unique(data.begin(), data.end()), data.end());
  const auto conflict = adjacent_find(data.begin(), data.end(), [](const Pair &a, const Pair &b) { return a.first == b.first; });
  if (conflict != data.end()) {
    cerr << "intavg: " << filename << " has several values at x=" << setprecision(16) << conflict->first << endl;
    exit(1);
  }

  if (data.size() < 2) {
    cerr << "At least two data points required in file " << filename << endl;
    exit(1);
  }

  return data;
}

// Load all the input data.
void read_files() {
  for (int i = 1; i <= Nz; i++) {
    Vec v = load(i);
    input.push_back(v);
  }
}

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

const double EPS = 1e-6;

inline bool eq_approx(double a, double b) { return a == b || std::abs((a - b) / a) < EPS; }

dvec merge_meshes() {
  dvec mesh_;

  for (int i = 0; i < Nz; i++) {
    const int len = input[i].size();
    for (int j = 0; j < len; j++) { mesh_.push_back(input[i][j].first); }
  }

  sort(mesh_.begin(), mesh_.end());
  auto new_end = unique(mesh_.begin(), mesh_.end(), eq_approx);
  mesh_.erase(new_end, mesh_.end());
  return mesh_;
}

vector<LinInt> f; // interpolation objects

void report_configuration() {
  if (verbosity == 0) return;
  NRG::Tools::ConfigurationReport report("intavg");
  report.value("verbosity", verbosity);
  report.value("mode", "interpolated-average");
  report.value("input.name", name);
  report.value("input.spectra", Nz);
  report.resolved("input.pattern", "1.." + tostring(Nz) + "/" + name, "spectrum count and name");
  report.value("interpolation", "linear");
  report.value("extrapolation", "constant-endpoint");
  report.value("mesh.relative_merge_tolerance", EPS);
  report.value("output.precision", 16);
  report.resolved("mesh.points", mesh.size(), "merged input meshes");
  report.resolved("mesh.lower_bound", mesh.front(), "merged input meshes");
  report.resolved("mesh.upper_bound", mesh.back(), "merged input meshes");
  report.value("output.file", name);
  report.write(cerr);
}

void interpolate() {
  for (int i = 0; i < Nz; i++) { f.emplace_back(input[i]); }
}

Vec avg() {
  Vec result;

  const int len = mesh.size();
  for (int j = 0; j < len; j++) {
    const double x = mesh[j];
    double sum     = 0.0;
    for (int i = 0; i < Nz; i++) { sum += f[i](x); }
    const double avg = sum / Nz;
    result.push_back(make_pair(x, avg));
  }

  return result;
}

void save(const Vec &result, string filename) {
  ofstream f_(filename.c_str());
  if (!f_) {
    cerr << "Failed opening " << filename << endl;
    exit(1);
  }
  f_ << setprecision(16);

  const int len = result.size();
  for (int j = 0; j < len; j++) { f_ << result[j].first << " " << result[j].second << endl; }
  f_.close();
  if (!f_) {
    cerr << "Error writing " << filename << endl;
    exit(1);
  }
}

int main(int argc, char *argv[]) {
  if (NRG::Tools::report_version_if_requested(argc, argv, "intavg")) return EXIT_SUCCESS;
  cout << "intavg - Averaging tool" << endl;
  cout << setprecision(16);

  cmd_line(argc, argv);
  read_files();
  mesh = merge_meshes();
  report_configuration();
  interpolate();
  Vec result = avg();
  save(result, name);
  return EXIT_SUCCESS;
}
