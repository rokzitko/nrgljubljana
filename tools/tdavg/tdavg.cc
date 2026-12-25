// tdavg - Averaging with interpolation for thermodynamics
// Part of "NRG Ljubljana", Rok Zitko, rok.zitko@ijs.si

#define PROGRAM "tdavg"
#define DESCRIPTION "thermodynamics averaging tool"
#define USAGE "[options] [input] [reference]"

#include <cctype>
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
#include <cstring>
#include <sys/stat.h>

#include <unistd.h>
#include <getopt.h>

#include <common/version.hpp>

#include "../common/diagnostics.hpp"
#include "../common/provenance.hpp"

using namespace std;

int verbosity = 0;

string name;     // input file
string ref_name; // reference file (to be subtracted element by element)
bool input_defaulted = false;
bool reference_explicit = false;
bool reference_default_found = false;

bool copycomments      = false;
string lastcommentline = "";
bool write_json        = false; // -j: write the provenance record <output>.json
bool write_errors      = false; // -e: write the spread over the blocks (z values)
string input_header, reference_header; // last comment line before the first block (column names)

using dvec = vector<double>;

typedef pair<double, dvec> Line;
using multiVec = vector<Line>;

typedef pair<double, double> dpair;
using Vec = vector<dpair>;

using DataType = vector<multiVec>;
DataType input;     // input data
DataType reference; // reference data (to be subtracted element by element)
dvec mesh;          // output mesh

unsigned int Nz;          // number of data sets (twist parameters z)
unsigned int columns = 0; // number of columns (excluding the first column!)

const int OUTPUT_PRECISION = 16;

void usage(ostream &F = cout) {
  F << "Usage: " << PROGRAM << " " << USAGE << endl;
  F << " -h, --help -- show help" << endl;
  F << " -v -- show resolved configuration and verbose diagnostics on stderr" << endl;
  F << " -vv -- include detailed input diagnostics" << endl;
  F << " -V, --version -- show project version and exit" << endl;
  F << " -c -- copy the last input comment to the output" << endl;
  F << " -j, --json -- also write a provenance record (td-avg.json, or <input>.avg.json)" << endl;
  F << " -e, --errors -- also write the spread over the blocks: td-avg-std.dat (standard deviation over z) and" << endl;
  F << "                 td-avg-split.dat (|mean of odd blocks - mean of even blocks|/2, an error estimate of the" << endl;
  F << "                 average; blocks must be in the order z=1/Nz,2/Nz,...,1 and Nz must be even)" << endl;
}

// Check for the existance of a regular file.
bool file_exists(string filename) {
  struct stat s{};
  int result = stat(filename.c_str(), &s);
  if (result == 0 && S_ISREG(s.st_mode)) return true;
  return false;
}

void cmd_line(int argc, char *argv[]) {
  const option long_options[] = {
    {"help", no_argument, nullptr, 'h'},
    {"json", no_argument, nullptr, 'j'},
    {"errors", no_argument, nullptr, 'e'},
    {nullptr, 0, nullptr, 0},
  };
  int c;
  while ((c = getopt_long(argc, argv, "hvcje", long_options, nullptr)) != -1) {
    switch (c) {
      case 'h':
        usage();
        exit(EXIT_SUCCESS);
      case 'v': ++verbosity; break;
      case 'c': copycomments = true; break;
      case 'j': write_json = true; break;
      case 'e': write_errors = true; break;
      default: abort();
    }
  }
  int remaining = argc - optind; // arguments left
  if (remaining > 2) {
    usage();
    exit(1);
  }
  if (remaining >= 1) {
    name = string(argv[optind]); // Input filename
  } else {
    name = string("td.dat");
    input_defaulted = true;
  }
  if (remaining >= 2) {
    ref_name = string(argv[optind+1]); // Reference filename
    reference_explicit = true;
  } else {
    const string ref_name_default = "td-ref.dat";
    if (file_exists("td-ref.dat")) {
      ref_name = ref_name_default;
      reference_default_found = true;
    } else {
      ref_name = string("");
    }
  }
}

// Split a string containing double floating point number into a vector.
// All empty spaces are stripped.
dvec split(const string &s) {
  dvec elements;
  string::const_iterator i = s.begin();
  // Skip to first non-space
  while (i != s.end() && std::isspace(static_cast<unsigned char>(*i))) i++;
  while (i != s.end()) {
    string substring;
    while (i != s.end() && !std::isspace(static_cast<unsigned char>(*i))) {
      substring += *i;
      i++;
    }
    elements.push_back(atof(substring.c_str()));
    // Skip to next non-space
    while (i != s.end() && std::isspace(static_cast<unsigned char>(*i))) i++;
  }
  return elements;
}

ostream &operator<<(ostream &os, const dvec &v) {
  for (double i : v) { os << i << " "; }
  return os;
}

ostream &operator<<(ostream &os, const Vec &v) {
  for (const auto & i : v) { os << i.first << " " << i.second << endl; }
  return os;
}

DataType load(const string &filename, string *header = nullptr) {
  ifstream f(filename.c_str());
  if (!f.good() || f.eof() || !f.is_open()) {
    cerr << "Error opening file " << filename << endl;
    exit(1);
  }
  cout << "Reading " << filename << endl;
  DataType result;
  // skip comment lines and locate the first data block
  while (f.good() && f.peek() == '#') {
    string line;
    getline(f, line);
    if (verbosity >= 2) cerr << "##" << line << endl;
    if (copycomments) lastcommentline = line;
    if (header) *header = line;
  }
  do {
    multiVec data; // contains data for one block
    while (f.good() && f.peek() != '#') {
      string line;
      getline(f, line);
      if (verbosity >= 2) cerr << line << endl;
      if (f.fail()) break;
      dvec elements = split(line);
      if (elements.size() == 0) {
        cerr << "Error parsing line: " << line << endl;
        exit(1);
      }
      if (columns == 0) {
        columns = elements.size() - 1;
      } else {
        if (elements.size() - 1 != columns) {
          cerr << "Unequal number of columns in line: " << endl << line << endl;
          exit(1);
        }
      }
      double T    = elements[0]; // temperature
      dvec values = dvec(elements.begin() + 1, elements.end());
      if (verbosity >= 2) cerr << T << " " << values << endl;
      data.push_back(make_pair(T, values));
    }
    if (data.size() != 0) {
      if (verbosity >= 1) cerr << "Block length " << data.size() << endl;
      result.push_back(data); // accumulate results for all blocks
    }
    // skip comments to next block
    while (f.good() && f.peek() == '#') {
      string line;
      getline(f, line);
      if (verbosity >= 2) { cerr << "#" << line << endl; }
    }
  } while (f.good() && !f.eof());
  return result;
}

// Load all the input data.
void read_files() {
  input = load(name, &input_header);
  Nz    = input.size();
  if (Nz == 0) {
    cerr << "Failed loading the input data!" << endl;
    exit(1);
  }
  if (ref_name != "") {
    reference           = load(ref_name, &reference_header);
    unsigned int Nz_ref = reference.size();
    if (Nz != Nz_ref) {
      cerr << "Reference data sets do not match the input!" << endl;
      exit(1);
    }
  }
  if (verbosity >= 1) cerr << "Nz=" << Nz << " columns=" << columns << endl;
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
  if (x <= xmin) return fxmin;
  if (x >= xmax) return fxmax;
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
  for (unsigned int i = 0; i < Nz; i++) {
    const unsigned int len = input[i].size();
    for (unsigned int j = 0; j < len; j++) { mesh_.push_back(input[i][j].first); }
  }
  sort(mesh_.begin(), mesh_.end());
  auto new_end = unique(mesh_.begin(), mesh_.end(), eq_approx);
  mesh_.erase(new_end, mesh_.end());
  return mesh_;
}

using LinIntVector = vector<LinInt>;
using IntType = vector<LinIntVector>;
IntType f, reff; // interpolation objects

IntType interpolate(const DataType &data) {
  IntType result;
  for (unsigned int i = 0; i < Nz; i++) {
    LinIntVector f0;
    for (unsigned int j = 0; j < columns; j++) {
      unsigned int len = data[i].size();
      Vec v(len);
      for (unsigned int k = 0; k < len; k++) v[k] = make_pair(data[i][k].first, data[i][k].second[j]);
      sort(v.begin(), v.end()); // important!
      f0.push_back(LinInt(v));
    }
    result.push_back(f0);
  }
  return result;
}

// Value of column k at temperature T for block i, with the reference subtracted.
inline double block_value(const unsigned int i, const unsigned int k, const double T) {
  return f[i][k](T) - (ref_name != "" ? reff[i][k](T) : 0.0);
}

// Spread over the blocks on the output mesh. Standard deviation (Nz-1 normalization): the amplitude of the z
// oscillations, i.e. the error of a single-z result. Split: half the difference between the averages over the odd
// (z=1/Nz,3/Nz,...) and the even (z=2/Nz,4/Nz,...) blocks. Averaging over Nz equally spaced z removes all Fourier
// harmonics of the z dependence except multiples of Nz; the two half-averages keep the harmonics Nz/2, 3Nz/2, ... with
// opposite signs, so the split measures the harmonic Nz/2. It bounds the error of the full average (dominated by the
// harmonic Nz) from above when the harmonics decrease with their order.
pair<multiVec, multiVec> spread() {
  multiVec sd, split;
  for (const double T : mesh) {
    dvec s(columns, 0.0), h(columns, 0.0);
    for (unsigned int k = 0; k < columns; k++) {
      dvec v(Nz);
      double mean = 0.0;
      for (unsigned int i = 0; i < Nz; i++) { v[i] = block_value(i, k, T); mean += v[i] / Nz; }
      double var = 0.0;
      for (unsigned int i = 0; i < Nz; i++) var += pow(v[i] - mean, 2);
      s[k] = Nz > 1 ? sqrt(var / (Nz - 1)) : 0.0;
      double odd = 0.0, even = 0.0;
      for (unsigned int i = 0; i < Nz; i++) (i % 2 == 0 ? odd : even) += v[i] / (Nz / 2.0); // block i has z=(i+1)/Nz
      h[k] = abs(odd - even) / 2.0;
    }
    sd.push_back(make_pair(T, s));
    split.push_back(make_pair(T, h));
  }
  return {sd, split};
}

multiVec avg() {
  multiVec result;
  const unsigned int len = mesh.size();
  for (unsigned int j = 0; j < len; j++) {
    const double T = mesh[j]; // temperature
    dvec sum(columns, 0.0);   // vector of column sums
    for (unsigned int k = 0; k < columns; k++) {
      for (unsigned int i = 0; i < Nz; i++) {
        sum[k] += f[i][k](T) / Nz;
        if (ref_name != "") sum[k] -= reff[i][k](T) / Nz;
      }
    }
    result.push_back(make_pair(T, sum));
  }

  return result;
}

void save(const multiVec &result, ostream &f_) {
  const unsigned int len = result.size();
  for (unsigned int j = 0; j < len; j++) {
    f_ << result[j].first << " ";
    assert(result[j].second.size() == columns);
    for (unsigned int k = 0; k < columns; k++) f_ << result[j].second[k] << " ";
    f_ << endl;
  }
}

void report_configuration(const string &output_name) {
  if (verbosity == 0) return;
  NRG::Tools::ConfigurationReport report("tdavg");
  report.value("verbosity", verbosity);
  if (input_defaulted)
    report.resolved("input", name, "default filename");
  else
    report.value("input", name);
  if (reference_explicit)
    report.value("reference", ref_name);
  else
    report.resolved("reference", ref_name.empty() ? string("none") : ref_name,
                    reference_default_found ? "default file exists" : "default file not found");
  report.resolved("output", output_name, "input filename");
  report.value("reference_mode", ref_name.empty() ? "none" : "subtract");
  report.value("copy_comments", copycomments);
  report.value("errors", write_errors);
  report.value("interpolation", "linear");
  report.value("extrapolation", "constant-endpoint");
  report.value("mesh_relative_merge_tolerance", EPS);
  report.value("output_precision", OUTPUT_PRECISION);
  report.resolved("input_blocks", Nz, "input data");
  if (!ref_name.empty()) report.resolved("reference_blocks", reference.size(), "reference data");
  report.resolved("value_columns", columns, "input data");
  report.resolved("output_rows", mesh.size(), "merged temperature mesh");
  report.resolved("mesh_lower_bound", mesh.front(), "merged temperature mesh");
  report.resolved("mesh_upper_bound", mesh.back(), "merged temperature mesh");
  report.write(cerr);
}

// Column names from a header line "# T col1 col2 ...", as a JSON array; null if absent or inconsistent.
string json_columns(const string &header) {
  if (header.empty()) return "null";
  istringstream is(header.substr(1));
  vector<string> names;
  for (string w; is >> w;) names.push_back(w);
  if (names.size() != columns + 1) return "null";
  string out = "[";
  for (size_t i = 0; i < names.size(); i++) out += (i ? ", " : "") + NRG::Tools::json_str(names[i]);
  return out + "]";
}

string json_file(const string &filename, const DataType &data, const string &header) {
  struct stat st{};
  stat(filename.c_str(), &st);
  string out = "{\"file\": " + NRG::Tools::json_str(filename) + ", \"sha256\": " + NRG::Tools::json_str(NRG::Tools::file_sha256(filename)) +
               ", \"size\": " + to_string(st.st_size) + ", \"columns\": " + json_columns(header) + ", \"blocks\": [";
  for (size_t i = 0; i < data.size(); i++) {
    double Tmin = data[i].front().first, Tmax = Tmin;
    for (const auto &[T, v] : data[i]) { Tmin = min(Tmin, T); Tmax = max(Tmax, T); }
    out += string(i ? ", " : "") + "{\"rows\": " + to_string(data[i].size()) + ", \"Tmin\": " + NRG::Tools::json_num(Tmin) +
           ", \"Tmax\": " + NRG::Tools::json_num(Tmax) + "}";
  }
  return out + "]}";
}

// "td-avg.dat" -> "td-avg"
string base_name(const string &output_name) { return output_name.substr(0, output_name.size() - 4); }

// Provenance record of the averaged output: inputs with hashes, method, and output hash.
void save_json(const string &json_name, const string &output_name, const size_t rows) {
  ofstream J(json_name.c_str());
  if (!J) {
    cerr << "Failed opening " << json_name << endl;
    exit(1);
  }
  J << "{\n";
  J << "  \"format\": \"nrgljubljana-tdavg\",\n";
  J << "  \"format_version\": 1,\n";
  J << "  \"program\": \"tdavg\",\n";
  J << "  \"version\": " << NRG::Tools::json_str(NRG::Tools::project_version) << ",\n";
  J << "  \"output\": {\"file\": " << NRG::Tools::json_str(output_name) << ", \"sha256\": "
    << NRG::Tools::json_str(NRG::Tools::file_sha256(output_name)) << ", \"rows\": " << rows
    << ", \"header\": " << (copycomments && !lastcommentline.empty() ? "true" : "false") << "},\n";
  J << "  \"input\": " << json_file(name, input, input_header) << ",\n";
  J << "  \"reference\": " << (ref_name.empty() ? string("null") : json_file(ref_name, reference, reference_header)) << ",\n";
  J << "  \"method\": {\"average\": \"arithmetic mean over the input blocks\", \"reference_mode\": "
    << (ref_name.empty() ? "\"none\"" : "\"subtract block by block\"")
    << ", \"mesh\": \"union of the block temperatures\", \"mesh_relative_merge_tolerance\": " << NRG::Tools::json_num(EPS)
    << ", \"interpolation\": \"linear in T\", \"extrapolation\": \"constant-endpoint\"}";
  if (write_errors)
    J << ",\n  \"errors\": {\"std\": {\"file\": " << NRG::Tools::json_str(base_name(output_name) + "-std.dat")
      << ", \"definition\": \"standard deviation over the blocks (Nz-1 normalization)\"}, \"split\": {\"file\": "
      << NRG::Tools::json_str(base_name(output_name) + "-split.dat")
      << ", \"definition\": \"|mean over blocks 1,3,5,... - mean over blocks 2,4,6,...|/2\"}}";
  J << "\n";
  J << "}\n";
}

void hello() {
  cout << PROGRAM << " - " << DESCRIPTION << endl;
}

int main(int argc, char *argv[]) {
  if (NRG::Tools::report_version_if_requested(argc, argv, PROGRAM)) return EXIT_SUCCESS;
  hello();
  cout << setprecision(OUTPUT_PRECISION);
  cerr << setprecision(OUTPUT_PRECISION);
  cmd_line(argc, argv);
  const string output_name = (name == "td.dat" ? "td-avg.dat" : name + ".avg.dat");
  ofstream OF(output_name.c_str());
  if (!OF) {
    cerr << "Failed opening " << output_name << endl;
    exit(1);
  }
  OF << setprecision(OUTPUT_PRECISION);
  read_files();
  mesh = merge_meshes();
  report_configuration(output_name);
  f    = interpolate(input);
  if (ref_name != "") reff = interpolate(reference);
  multiVec result = avg();
  if (copycomments && lastcommentline != "") OF << lastcommentline << endl;
  save(result, OF);
  OF.close();
  if (write_errors) {
    if (Nz < 2 || Nz % 2 != 0) {
      cerr << "-e needs an even number of blocks (z values), got " << Nz << endl;
      exit(1);
    }
    const auto [sd, split] = spread();
    for (const auto &[suffix, data] : {make_pair(string("-std.dat"), sd), make_pair(string("-split.dat"), split)}) {
      const string fn = base_name(output_name) + suffix;
      ofstream E(fn.c_str());
      if (!E) {
        cerr << "Failed opening " << fn << endl;
        exit(1);
      }
      E << setprecision(OUTPUT_PRECISION);
      if (copycomments && lastcommentline != "") E << lastcommentline << endl;
      save(data, E);
      cout << "Spread over " << Nz << " blocks written to " << fn << endl;
    }
  }
  if (write_json) {
    const string json_name = output_name.substr(0, output_name.size() - 4) + ".json"; // td-avg.dat -> td-avg.json
    save_json(json_name, output_name, result.size());
    cout << "Provenance written to " << json_name << endl;
  }
  return 0;
}
