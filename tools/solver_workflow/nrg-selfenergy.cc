#include <nrgljubljana/solver_self_energy.hpp>
#include <nrgljubljana/solver_output.hpp>
#include "self_energy_internal.hpp"
#include <cerrno>
#include <charconv>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>

namespace {
using namespace NRG::Workflow;
using Complex = std::complex<double>;

const char *usage = R"(Usage: nrg-selfenergy [options] [TWIST_DIRECTORY ...]
  --nz N                 read 1/ ... N/ instead of named directories (default: .)
                          real spin-symmetric FDM bins (reim=false) and customfdm
  --electron A_d --interaction self_d --hartree SigmaHartree
                          comma-separated names, Hartree in row-major order
  --estimator fg|fg-right|ifg|ifg-im|ifg-crossover (default ifg)
  --order discrete-per-z|discrete-averaged|continuous-per-z|continuous-averaged
                          default continuous-averaged
  --mesh FILE --temperature T --alpha A    real axis, first mesh column is omega
  --kernel peak|output|gaussian (default peak) --omega0-ratio R (default 1)
  --gamma G               optional final thermal pass, width G*T
  --piecewise-thermal     integrate piecewise linear density in the thermal pass
  --crossover C --width W --jobs J (defaults 0.01, 3, 1)
  --save-poles            discrete orders: write poles.dat (twist kind E Re Im ...)
  --probes FILE           direct evaluation instead of broadening, rows Re(zeta) Im(zeta)
  --diagnostics           print per-twist spectral diagnostics to stderr
  --samples FILE          continuous-averaged scalar input, rows omega H G FL FR I
                          (each correlator as Re Im), bypass spectral reconstruction
  --out FILE              sampled result (default sigma.dat), row-major Re Im pairs
)";

std::size_t count(const std::string &text) {
  std::size_t n{};
  const auto [end, err] = std::from_chars(text.data(), text.data()+text.size(), n);
  if (err != std::errc{} || end != text.data()+text.size() || n == 0) throw std::invalid_argument("Expected a positive integer.");
  return n;
}

double number(const std::string &text) {
  // strtod may report ERANGE for representable subnormal thermal tails.
  char *end;
  errno = 0;
  const double v = std::strtod(text.c_str(), &end);
  if (end == text.c_str() || end != text.c_str()+text.size() || !std::isfinite(v) || (errno == ERANGE && v == 0.))
    throw std::invalid_argument("Invalid number: " + text);
  return v;
}

std::vector<std::string> names(const std::string &text) {
  if (text.empty() || text.back() == ',') throw std::invalid_argument("Empty operator name.");
  std::istringstream input(text);
  std::vector<std::string> result;
  for (std::string value; std::getline(input, value, ',');) {
    if (value.empty()) throw std::invalid_argument("Empty operator name.");
    result.push_back(value);
  }
  return result;
}

std::vector<std::vector<double>> table(const std::string &path, std::size_t columns) {
  std::ifstream input(path);
  std::vector<std::vector<double>> rows;
  for (std::string line; std::getline(input, line);) {
    std::istringstream in(line.substr(0, line.find('#')));
    std::vector<double> row;
    for (std::string token; in >> token;) row.push_back(number(token));
    if (row.empty()) continue;
    if (columns && row.size() != columns) throw std::runtime_error("Wrong column count in " + path);
    rows.push_back(std::move(row));
  }
  if (!input.eof() || rows.empty()) throw std::runtime_error("Missing, unreadable or empty table: " + path);
  return rows;
}

void write(std::ostream &out, std::span<const Complex> values) {
  for (const auto v : values) out << ' ' << v.real() << ' ' << v.imag();
  out << '\n';
}

int calculate(int argc, char **argv) {
  SelfEnergyOptions opt;
  auto &b = opt.broadening;
  FdmOperators ops{{"A_d"}, {"self_d"}, {"SigmaHartree"}, {}};
  std::vector<std::string> dirs;
  std::string output = "sigma.dat", mesh, probes, samples;
  std::size_t nz = 0;
  bool save = false, diagnostics = false, broadening = false, operators = false, crossover = false;
  for (int i = 1; i < argc; ++i) {
    const std::string key = argv[i];
    auto arg = [&]() -> std::string {
      if (++i >= argc) throw std::invalid_argument("Missing value for " + key);
      return argv[i];
    };
    if (key == "--help" || key == "-h") { std::cout << usage; return 0; }
    if (key == "--alpha" || key == "--temperature" || key == "--omega0-ratio" || key == "--kernel" ||
        key == "--gamma" || key == "--piecewise-thermal") broadening = true;
    if (key == "--electron" || key == "--interaction" || key == "--hartree") operators = true;
    if (key == "--width" || key == "--crossover") crossover = true;
    if (key == "--nz") nz = count(arg());
    else if (key == "--electron") ops.electron = names(arg());
    else if (key == "--interaction") ops.interaction = names(arg());
    else if (key == "--hartree") ops.hartree = names(arg());
    else if (key == "--estimator") opt.method = estimator(arg());
    else if (key == "--order") opt.order = processing_order(arg());
    else if (key == "--mesh") mesh = arg();
    else if (key == "--probes") probes = arg();
    else if (key == "--samples") samples = arg();
    else if (key == "--out") output = arg();
    else if (key == "--alpha") b.alpha = number(arg());
    else if (key == "--temperature") b.temperature = number(arg());
    else if (key == "--omega0-ratio") b.omega0_ratio = number(arg());
    else if (key == "--gamma") b.final_derfd_gamma = number(arg());
    else if (key == "--jobs") b.jobs = count(arg());
    else if (key == "--piecewise-thermal") opt.piecewise_thermal = true;
    else if (key == "--crossover") opt.crossover = number(arg());
    else if (key == "--width") opt.width = number(arg());
    else if (key == "--save-poles") save = true;
    else if (key == "--diagnostics") diagnostics = true;
    else if (key == "--kernel") {
      const auto kernel = arg();
      using K = NRG::Numerics::BroadeningKernel;
      if (kernel == "gaussian") b.kernel = K::gaussian;
      else if (kernel == "peak") b.kernel = K::hybrid_peak_frequency;
      else if (kernel == "output") b.kernel = K::hybrid_output_frequency;
      else throw std::invalid_argument("Unknown broadening kernel.");
    } else if (key.starts_with("-")) throw std::invalid_argument("Unknown option " + key);
    else dirs.push_back(key);
  }
  if (nz && !dirs.empty()) throw std::invalid_argument("Use --nz or explicit directories.");
  if (nz > dirs.max_size()) throw std::invalid_argument("Too many twists.");
  for (std::size_t k = 0; k < nz; ++k) dirs.push_back(std::to_string(k+1));
  const bool discrete = opt.order == ProcessingOrder::discrete_per_z || opt.order == ProcessingOrder::discrete_averaged;
  namespace fs = std::filesystem;
  const auto same_file = [](const fs::path &lhs, const fs::path &rhs) {
    return fs::weakly_canonical(fs::absolute(lhs)) == fs::weakly_canonical(fs::absolute(rhs)) ||
           (fs::exists(lhs) && fs::exists(rhs) && fs::equivalent(lhs, rhs));
  };
  if (save && (!discrete || !probes.empty() || same_file(output, "poles.dat")))
    throw std::invalid_argument("--save-poles requires a discrete order, no --probes and a separate output.");
  const auto check_output = [&](const fs::path &path) {
    if (!path.empty() && (same_file(output, path) || (save && same_file("poles.dat", path))))
      throw std::invalid_argument("Input and output files must be separate.");
  };
  for (const auto &path : {mesh, samples, probes}) check_output(path);
  if (broadening && mesh.empty()) throw std::invalid_argument("Broadening options require --mesh.");
  if (crossover && opt.method != Estimator::ifg_crossover) throw std::invalid_argument("--width and --crossover require ifg-crossover.");
  if (opt.piecewise_thermal && !b.final_derfd_gamma) throw std::invalid_argument("--piecewise-thermal requires --gamma.");
  if (!mesh.empty() && !probes.empty()) throw std::invalid_argument("Use --mesh or --probes.");
  std::vector<double> omega;
  std::vector<Complex> frequencies;
  SelfEnergyResult result;
  if (!samples.empty()) {
    if (!dirs.empty() || operators || !mesh.empty() || !probes.empty() || diagnostics || opt.order != ProcessingOrder::continuous_averaged)
      throw std::invalid_argument("--samples requires one continuous-averaged table.");
    FdmResult data;
    data.orbitals = 1;
    for (const auto &row : table(samples, 10)) {
      if (data.hartree.empty()) data.hartree = {row[1]};
      if (data.hartree[0] != row[1]) throw std::invalid_argument("Nonconstant Hartree term.");
      data.omega.push_back(row[0]);
      std::size_t i = 2;
      for (auto *block : {&data.green, &data.left, &data.right, &data.composite}) {
        block->emplace_back(row[i], row[i+1]);
        i += 2;
      }
    }
    omega = data.omega;
    result.values = estimate_self_energy(data, opt);
  } else {
    if (dirs.empty()) dirs.push_back(".");
    std::vector<CorrelatorSpectrum> input;
    auto fields = ops.electron;
    fields.insert(fields.end(), ops.interaction.begin(), ops.interaction.end());
    for (const auto &dir : dirs) {
      if (fs::exists(output) || (save && fs::exists("poles.dat"))) {
        for (const auto *name : {"param", "data", "customfdm", "DONE"}) check_output(fs::path(dir)/name);
        for (const auto &first : fields)
          for (const auto &second : fields) {
            const auto base = spectrum_file_name("specd", first + "-" + second, "FDM");
            for (const auto *suffix : {".bin", ".h5"}) check_output(fs::path(dir)/(base+suffix));
          }
      }
      input.push_back(read_fdm_spectrum(dir, ops));
      if (diagnostics) {
        const auto d = diagnose_spectrum(input.back());
        std::cerr << std::setprecision(17) << dir << " max_nonhermiticity=" << d.max_nonhermiticity
                  << " min_eigenvalue=" << d.min_eigenvalue << " negative_mass=" << d.negative_mass << " moment:";
        write(std::cerr, d.moment);
      }
    }
    if (!probes.empty()) {
      if (opt.order == ProcessingOrder::continuous_averaged || opt.order == ProcessingOrder::discrete_averaged)
        input = {detail::pooled(input)};
      for (const auto &row : table(probes, 2)) {
        frequencies.emplace_back(row[0], row[1]);
        FdmMatrix values(input.front().hartree.size());
        for (const auto &s : input) {
          const auto v = evaluate_self_energy(s, frequencies.back(), opt.method);
          for (std::size_t j = 0; j < v.size(); ++j) values[j] += v[j]/static_cast<double>(input.size());
        }
        result.values.insert(result.values.end(), values.begin(), values.end());
      }
    } else {
      if (!mesh.empty()) for (const auto &row : table(mesh, 0)) omega.push_back(row.front());
      if (omega.empty() && !save) {
        if (diagnostics) return 0;
        throw std::invalid_argument("Specify --mesh, --samples, --probes or --save-poles.");
      }
      result = calculate_self_energy(input, omega, opt);
    }
  }
  if (save) {
    std::ofstream out("poles.dat");
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out << std::setprecision(17) << "# twist (0=pooled) kind (0=constant,1=pole) energy Re Im ...\n";
    std::size_t k = 0;
    for (const auto &expansion : result.expansions) {
      if (opt.order == ProcessingOrder::discrete_per_z) ++k;
      out << k << " 0 0";
      write(out, expansion.constant);
      for (const auto &p : expansion.poles) {
        out << k << " 1 " << p.energy;
        write(out, p.weight);
      }
    }
    out.close();
  }
  const auto size = omega.size()+frequencies.size();
  if (size) {
    std::ofstream out(output);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    const auto stride = result.values.size()/size;
    out << std::setprecision(17);
    for (std::size_t k = 0; k < size; ++k) {
      if (probes.empty()) out << omega[k];
      else out << frequencies[k].real() << ' ' << frequencies[k].imag();
      write(out, std::span(result.values).subspan(k*stride, stride));
    }
    out.close();
  }
  return 0;
}
} // namespace

int main(int argc, char **argv) {
  try { return calculate(argc, argv); }
  catch (const std::exception &e) {
    std::cerr << "nrg-selfenergy: " << e.what() << '\n';
    return 1;
  }
}
