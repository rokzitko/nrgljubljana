#ifndef NRG_SPECTRUM_FILE_HPP
#define NRG_SPECTRUM_FILE_HPP

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <limits>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <hdf5.h>
#include <hdf5_hl.h>
#include <unistd.h>

namespace NRG::SpectrumFile {

struct Run {
  double z, lambda, temperature, bandrescale;
};

struct Adaptive {
  // Rows of (frequency, sensitivity, real weight[, imaginary weight]).
  std::vector<double> bins;
  std::array<double, 2> elastic{};
};

struct Spectrum {
  std::string name;
  std::optional<Run> run;
  int averaged_runs = 1;
  bool adaptive = false;
  bool imaginary = false;
  std::vector<double> bins; // Rows of (frequency, real weight[, imaginary weight]).
  Adaptive sensitivities;

  [[nodiscard]] size_t columns() const { return imaginary ? 3 : 2; }
};

inline bool is_hdf5_path(const std::string &path) {
  return path.ends_with(".h5") || path.ends_with(".hdf5");
}

namespace detail {

// Some supported HDF5 builds lack internal locking.
inline std::mutex hdf5_mutex;
inline constexpr int version = 1;

class File {
 public:
  explicit File(hid_t id_) : id(id_) {}
  File(const File &) = delete;
  File &operator=(const File &) = delete;
  ~File() { if (id >= 0) H5Fclose(id); }
  [[nodiscard]] hid_t get() const { return id; }
  herr_t close() {
    const auto result = H5Fclose(id);
    if (result >= 0) id = -1;
    return result;
  }
 private:
  hid_t id;
};

inline void require(bool condition, const std::string &path, const char *message) {
  if (!condition) throw std::runtime_error(path + ": " + message);
}

inline void require_finite(const std::vector<double> &values, const std::string &path) {
  for (const auto value : values) require(std::isfinite(value), path, "nonfinite spectral value");
}

template<size_t Rank>
auto shape(hid_t file, const char *dataset, const std::string &path) {
  int rank = 0;
  std::array<hsize_t, Rank> dims{};
  require(H5LTget_dataset_ndims(file, dataset, &rank) >= 0 && rank == Rank &&
          H5LTget_dataset_info(file, dataset, dims.data(), nullptr, nullptr) >= 0, path, dataset);
  return dims;
}

inline int integer(hid_t file, const char *dataset, const std::string &path) {
  const auto [size] = shape<1>(file, dataset, path);
  int value = 0;
  require(size == 1 && H5LTread_dataset_int(file, dataset, &value) >= 0, path, dataset);
  return value;
}

inline std::vector<double> read_rows(hid_t file, const char *dataset, size_t columns, const std::string &path) {
  const auto [rows, cols] = shape<2>(file, dataset, path);
  std::vector<double> values;
  require(cols == columns && rows <= values.max_size() / columns, path, dataset);
  values.resize(static_cast<size_t>(rows) * columns);
  if (!values.empty()) require(H5LTread_dataset_double(file, dataset, values.data()) >= 0, path, dataset);
  require_finite(values, path);
  return values;
}

inline void write_rows(hid_t file, const char *dataset, const std::vector<double> &values, size_t columns, const std::string &path) {
  require(values.size() % columns == 0, path, dataset);
  const std::array<hsize_t, 2> dims{values.size() / columns, columns};
  require(H5LTmake_dataset_double(file, dataset, 2, dims.data(), values.data()) >= 0, path, dataset);
}

} // namespace detail

inline Spectrum read(const std::string &path, bool read_sensitivities = false) {
  using namespace detail;
  const std::lock_guard lock(hdf5_mutex);
  hid_t id;
  H5E_BEGIN_TRY { id = H5Fopen(path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT); } H5E_END_TRY;
  const File file(id);
  require(id >= 0, path, "cannot open HDF5 spectrum");
  require(integer(id, "/spectrum_version", path) == version, path, "unsupported spectrum version");
  Spectrum result;
  const int adaptive = integer(id, "/adaptive", path);
  const int imaginary = integer(id, "/imaginary", path);
  require((adaptive == 0 || adaptive == 1) && (imaginary == 0 || imaginary == 1), path, "invalid spectrum flags");
  result.adaptive = adaptive == 1;
  result.imaginary = imaginary == 1;
  result.averaged_runs = integer(id, "/averaged_runs", path);
  require(result.averaged_runs >= 1, path, "invalid averaging count");
  result.bins = read_rows(id, "/bins", result.columns(), path);
  if (H5Lexists(id, "/run", H5P_DEFAULT) > 0) {
    const auto [size] = shape<1>(id, "/run", path);
    std::array<double, 4> run{};
    require(size == run.size() && H5LTread_dataset_double(id, "/run", run.data()) >= 0, path, "invalid run metadata");
    for (const double value : run) require(std::isfinite(value), path, "nonfinite run metadata");
    result.run = Run{run[0], run[1], run[2], run[3]};
  }
  if (result.adaptive && read_sensitivities) {
    size_t length = 0;
    H5T_class_t type;
    int rank = 0;
    require(H5LTget_dataset_ndims(id, "/spectrum", &rank) >= 0 && rank == 0 &&
            H5LTget_dataset_info(id, "/spectrum", nullptr, &type, &length) >= 0 && type == H5T_STRING &&
            length > 1 && length <= 4096, path, "invalid spectrum identifier");
    const auto dataset = H5Dopen2(id, "/spectrum", H5P_DEFAULT);
    require(dataset >= 0, path, "cannot open spectrum identifier");
    const auto datatype = H5Dget_type(dataset);
    const bool fixed_string = datatype >= 0 && H5Tis_variable_str(datatype) == 0;
    if (datatype >= 0) H5Tclose(datatype);
    H5Dclose(dataset);
    require(fixed_string, path, "expected a fixed-length spectrum identifier");
    std::string storage(length + 1, '\0');
    require(H5LTread_dataset_string(id, "/spectrum", storage.data()) >= 0, path, "cannot read spectrum identifier");
    result.name = storage.c_str();
    require(H5Lexists(id, "/sensitivity", H5P_DEFAULT) > 0 && result.run && result.averaged_runs == 1, path,
            "missing adaptive per-run data");
    result.sensitivities.bins = read_rows(id, "/sensitivity/bins", result.columns() + 1, path);
    const auto [size] = shape<1>(id, "/sensitivity/elastic", path);
    auto &elastic = result.sensitivities.elastic;
    require(size == result.columns() - 1 && H5LTread_dataset_double(id, "/sensitivity/elastic", elastic.data()) >= 0 &&
            std::isfinite(elastic[0]) && std::isfinite(elastic[1]), path, "invalid elastic weight");
  }
  return result;
}

inline void write(const std::string &path, const Spectrum &spectrum) {
  using namespace detail;
  const std::lock_guard lock(hdf5_mutex);
  auto directory = path + ".XXXXXX";
  require(::mkdtemp(directory.data()) != nullptr, path, "cannot create spectrum staging directory");
  const auto temporary = directory + "/spectrum.h5";
  try {
    const auto id = H5Fcreate(temporary.c_str(), H5F_ACC_EXCL, H5P_DEFAULT, H5P_DEFAULT);
    File file(id);
    require(id >= 0, path, "cannot create HDF5 spectrum");
    const hsize_t one = 1;
    const int adaptive = spectrum.adaptive, imaginary = spectrum.imaginary;
    require(H5LTmake_dataset_int(id, "/spectrum_version", 1, &one, &version) >= 0 &&
            H5LTmake_dataset_int(id, "/adaptive", 1, &one, &adaptive) >= 0 &&
            H5LTmake_dataset_int(id, "/imaginary", 1, &one, &imaginary) >= 0 &&
            H5LTmake_dataset_int(id, "/averaged_runs", 1, &one, &spectrum.averaged_runs) >= 0 &&
            H5LTmake_dataset_string(id, "/spectrum", spectrum.name.c_str()) >= 0, path, "cannot write spectrum metadata");
    if (spectrum.run) {
      const auto &[z, lambda, temperature, bandrescale] = *spectrum.run;
      const hsize_t four = 4;
      const std::array values{z, lambda, temperature, bandrescale};
      require(H5LTmake_dataset_double(id, "/run", 1, &four, values.data()) >= 0, path, "cannot write run metadata");
    }
    const auto columns = spectrum.columns();
    write_rows(id, "/bins", spectrum.bins, columns, path);
    if (spectrum.adaptive) {
      const auto group = H5Gcreate2(id, "/sensitivity", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
      require(group >= 0 && H5Gclose(group) >= 0, path, "cannot create sensitivity group");
      write_rows(id, "/sensitivity/bins", spectrum.sensitivities.bins, columns + 1, path);
      const hsize_t weight_columns = columns - 1;
      require(H5LTmake_dataset_double(id, "/sensitivity/elastic", 1, &weight_columns, spectrum.sensitivities.elastic.data()) >= 0,
              path, "cannot write elastic weight");
    }
    require(file.close() >= 0, path, "cannot close spectrum");
    std::filesystem::rename(temporary, path);
  } catch (...) {
    std::remove(temporary.c_str());
    ::rmdir(directory.c_str());
    throw;
  }
  ::rmdir(directory.c_str());
}

inline std::vector<double> ordinary_columns(Spectrum spectrum, const std::string &path, size_t columns, size_t component) {
  if (component == 2 && !spectrum.imaginary) throw std::invalid_argument(path + ": no imaginary weights");
  if (columns == spectrum.columns()) return std::move(spectrum.bins);
  std::vector<double> result;
  result.reserve(spectrum.bins.size() / spectrum.columns() * columns);
  for (size_t i = 0; i < spectrum.bins.size(); i += spectrum.columns()) {
    result.push_back(spectrum.bins[i]);
    result.push_back(spectrum.bins[i + 1]);
    if (columns == 3) result.push_back(0.0);
  }
  return result;
}

inline std::vector<double> ordinary_columns(const std::string &path, size_t columns, size_t component) {
  return ordinary_columns(read(path), path, columns, component);
}

} // namespace NRG::SpectrumFile

#endif
