#ifndef _binavg_binavg_hpp_
#define _binavg_binavg_hpp_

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
#include <getopt.h>

#include "../common/diagnostics.hpp"
#include "spectrum_file.hpp"
#include "spectrum_names.hpp"

namespace NRG::BinAvg {

inline std::string tostring(const int i) {
  std::ostringstream S;
  S << i;
  return S.str();
}

class BinAvg {
 private:   
    bool verbose = false; // output verbosity level
    bool veryverbose = false;
   bool one     = false; // For Nz=1, no subdir.
    int nrcol = 1; // Number of columns
    int col   = 1; // Which y column are we interested in?
    std::string name; // filename of binary files containing the raw data
    int Nz;           // Number of spectra (1..Nz)
    std::vector<std::vector<double>> buffers; // binary data buffers
    std::vector<int> sizes;                   // sizes of buffers

   typedef std::map<double, double> mapdd;
   using vec = std::vector<double>;
   mapdd spec;           // Spectrum
   unsigned int nr_spec; // Number of raw spectrum points
   vec vfreq, vspec;     // Same info as spectrum, but in vector<double> form

   void usage(std::ostream &F = std::cout) {
     F << "Usage: binavg <name> <Nz>" << std::endl;
     F << std::endl;
     F << "Optional parameters:" << std::endl;
      F << " -h, --help -- show help" << std::endl;
      F << " -v -- print resolved configuration and enable verbose diagnostics" << std::endl;
      F << " -vv -- enable very verbose diagnostics" << std::endl;
      F << " -V, --version -- show version and exit" << std::endl;
     F << " -o -- for Nz=1, read <name> directly instead of 1/<name>; write spec.bin or spec.h5" << std::endl;
     F << " -2 -- use the 2nd column for weight values (complex spectra)" << std::endl;
     F << " -3 -- use the 3rd column for weight values (complex spectra)" << std::endl;
   }

   void cmd_line(int argc, char *argv[]) {
     static const option long_options[] = {
       {"help", no_argument, nullptr, 'h'},
       {nullptr, 0, nullptr, 0}
     };
     int c;
     while ((c = getopt_long(argc, argv, "hvo23", long_options, nullptr)) != -1) {
       switch (c) {
       case 'h':
         usage();
         std::exit(EXIT_SUCCESS);
       case 'v':
         if (verbose) veryverbose = true;
         verbose = true;
         break;
       case 'o': one = true; break;
       case '2':
         nrcol = 2;
         col   = 1;
         break;
       case '3':
         nrcol = 2;
         col   = 2;
         break;
       default: std::abort();
       }
     }
     int remaining = argc - optind; // arguments left
     if (remaining != 2) {
       usage();
       std::exit(1);
     }
     name = std::string(argv[optind]); // Name of spectral density files
     Nz = std::atoi(argv[optind + 1]); // Number of z-values
     if (!(Nz >= 1)) throw std::invalid_argument("Nz must be greater than or equal to 1.");
     std::cout << "Processing: " << name << std::endl;
      std::cout << "Nz=" << Nz << std::endl;
    }

    void report_configuration() const {
      NRG::Tools::ConfigurationReport report("binavg");
      report.value("verbosity", veryverbose ? 2 : 1);
      report.value("input_name", name);
      report.value("Nz", Nz);
      report.value("one_file_mode", one);
      report.value("input_layout", one && Nz == 1 ? "direct" : "numbered_subdirectories");
      report.value("input_columns", 1 + nrcol);
      report.value("weight_column", col + 1);
      report.value("averaging_mode", "equal_weight_1_over_Nz");
      report.value("output_file", output_filename());
      report.value("output_mode", write_ordinary_spectra_as_hdf5 ? "hdf5" : "native_binary_pairs");
      report.write(std::cerr);
    }
   
   // Load a file containing binary representation of raw spectral density. The grid is not assumed to be uniform.
   void load(const int i) {
     // i-th z-value defines the name of the directory where the results of the NRG calculation are contained.
     std::string filename = one && Nz == 1 ? name : tostring(i) + "/" + name;
     if (SpectrumFile::is_hdf5_path(filename)) {
       buffers[i] = SpectrumFile::ordinary_columns(filename, 1 + nrcol, col);
       if (!std::in_range<int>(buffers[i].size())) throw std::length_error("Spectrum is too large: " + filename);
       sizes[i] = static_cast<int>(buffers[i].size()) / (1 + nrcol);
       return;
     }
     std::ifstream f(filename.c_str(), std::ios::in | std::ios::binary);
     if (!f.good() || f.eof() || !f.is_open()) {
       std::cerr << "Error opening file " << filename << std::endl;
       std::exit(1);
     }
      if (verbose) { std::cerr << "Reading " << filename << std::endl; }
     const int rows = 1 + nrcol; // number of elements in a line
     // Determine the number of records
     f.seekg(0, std::ios::beg);
     const auto begin_pos = f.tellg();
     f.seekg(0, std::ios::end);
     const auto end_pos   = f.tellg();
     const long len       = end_pos - begin_pos;
     if (len % (rows * sizeof(double)) != 0) throw std::runtime_error("Input binary file has incomplete row data.");
     const int nr = len / (rows * sizeof(double)); // number of lines
      if (verbose) { std::cerr << "len=" << len << " nr=" << nr << " data points" << std::endl; }
     // Allocate the read buffer. The data will be kept in memory for the duration of the calculation!
      auto buffer = std::vector<double>(rows * nr);
      f.seekg(0, std::ios::beg); // Return to the beginning of the file.
      f.read((char *)buffer.data(), len);
     if (f.fail()) {
       std::cerr << "Error reading " << filename << std::endl;
       std::exit(1);
      }
      f.close();
      // Keep record of the the buffer and its size.
      buffers[i] = std::move(buffer);
      sizes[i]   = nr;
      if (verbose) {
        // Check normalization.
        double sum = 0.0;
        for (int j = 0; j < nr; j++) sum += buffers[i][rows * j + col];
         std::cerr << "Weight=" << sum << std::endl;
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
     const int rows = 1 + nrcol; // number of elements in a line     
     // Sum weight corresponding to equal frequencies.  Map of (frequency,weight) pairs is used for this purpose.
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
      if (verbose) { std::cerr << nr_spec << " unique frequencies." << std::endl; }
     // Normalize weight by 1/Nz, determine total weight, and store the (frequency,weight) data in the form of linear
     // vectors for faster access in the ensuing calculations.
     double sum = 0.0;
     for (auto & I : spec) {
       const double weight = (I.second /= Nz); // Normalize weight on the fly
       const double freq   = I.first;
       vfreq.push_back(freq);
       vspec.push_back(weight);
       sum += weight;
     }
      if (verbose) { std::cerr << "Total weight=" << sum << std::endl; }
     assert(vfreq.size() == nr_spec && vspec.size() == nr_spec);
   }

   [[nodiscard]] std::string output_filename() const {
     if (one) return std::string("spec") + spectrum_file_extension();
     if (write_ordinary_spectra_as_hdf5 || SpectrumFile::is_hdf5_path(name))
       return std::filesystem::path(name).replace_extension(spectrum_file_extension()).string();
     return name;
   }

   void save_native_bins(const std::string &filename) const {
     std::ofstream out(filename, std::ios::out | std::ios::binary);
     if (!out) {
       std::cerr << "Failed to open " << filename << " for writing." << std::endl;
       std::exit(1);
     }
     for (size_t i = 0; i < vfreq.size(); ++i) {
       out.write(reinterpret_cast<const char *>(&vfreq[i]), sizeof(double));
       out.write(reinterpret_cast<const char *>(&vspec[i]), sizeof(double));
     }
   }

   void save_hdf5_bins(const std::string &filename) const {
     SpectrumFile::Spectrum spectrum;
     spectrum.name = std::filesystem::path(filename).stem().string();
     spectrum.averaged_runs = Nz;
     spectrum.bins.reserve(2 * vfreq.size());
     for (size_t i = 0; i < vfreq.size(); ++i) {
       spectrum.bins.push_back(vfreq[i]);
       spectrum.bins.push_back(vspec[i]);
     }
     SpectrumFile::write(filename, spectrum);
   }

   void save() const {
     const auto filename = output_filename();
     if (verbose) std::cerr << "Saving " << filename << std::endl;
     if constexpr (write_ordinary_spectra_as_hdf5) save_hdf5_bins(filename);
     else save_native_bins(filename);
   }

 public:
    BinAvg(int argc, char *argv[]) {
      cmd_line(argc, argv);
      if (verbose) report_configuration();
    }
   void calc() {
     read_files();
     merge();
     save();
   }
};

} // namespace

#endif
