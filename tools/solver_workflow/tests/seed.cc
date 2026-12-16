// generate_seed against the nrginit++ executable: for each input directory (param and the model files it names),
// the files the executable writes must equal those of generate_seed byte for byte, also on a second call in the
// same process.

#include <nrgljubljana/solver_workflow.hpp>

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace fs = std::filesystem;

namespace {

void require(const bool condition, const std::string &message) {
  if (!condition) throw std::runtime_error(message);
}

std::string read(const fs::path &path) {
  std::ifstream in(path, std::ios::binary);
  require(static_cast<bool>(in), "Cannot read " + path.string());
  return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

std::set<std::string> files(const fs::path &directory) {
  std::set<std::string> names;
  for (const auto &entry : fs::directory_iterator(directory))
    if (entry.is_regular_file()) names.insert(entry.path().filename().string());
  return names;
}

// The input files: param and the Wolfram Language files beside it.
void copy_inputs(const fs::path &source, const fs::path &target) {
  fs::create_directories(target);
  for (const auto &entry : fs::directory_iterator(source)) {
    const auto name = entry.path().filename().string();
    if (entry.is_regular_file() && (name == "param" || entry.path().extension() == ".m"))
      fs::copy_file(entry.path(), target / name);
  }
}

void check(const fs::path &executable, const fs::path &input, const fs::path &work) {
  const auto by_executable = work / "executable", by_library = work / "library", again = work / "again";
  for (const auto &directory : {by_executable, by_library, again}) copy_inputs(input, directory);
  const auto inputs = files(by_executable);

  const auto command = "cd '" + by_executable.string() + "' && '" + executable.string() + "' > ../executable.log 2>&1";
  require(std::system(command.c_str()) == 0, "nrginit++ failed for " + input.string());
  const auto first = NRG::Workflow::generate_seed({by_library.string()}, (work / "library.log").string());
  const auto second = NRG::Workflow::generate_seed({again.string()}, (work / "again.log").string());

  std::set<std::string> written;
  for (const auto &name : files(by_executable))
    if (!inputs.contains(name)) written.insert(name);
  const auto main_file = written.contains("data.in") ? "data.in" : "data";
  require(written.contains(main_file), "nrginit++ wrote no seed for " + input.string());
  for (const auto &[directory, data_file] : {std::pair{by_library, first.data_file}, std::pair{again, second.data_file}}) {
    std::set<std::string> other;
    for (const auto &name : files(directory))
      if (!inputs.contains(name)) other.insert(name);
    require(other == written, "generate_seed wrote other files than nrginit++ in " + directory.string());
    for (const auto &name : written)
      require(read(directory / name) == read(by_executable / name), name + " differs in " + directory.string());
    // The working directory may have been reached through a symlink.
    const auto expected = directory / main_file;
    require(fs::path(data_file).is_absolute() && fs::equivalent(data_file, expected), "Expected " + expected.string() + ", got " + data_file);
  }
  std::cout << input.filename().string() << ": " << written.size() << " files agree\n";
}

} // namespace

int main(int argc, char **argv) {
  try {
    require(argc >= 4, "Usage: workflow_seed NRGINIT++ WORK INPUT...");
    const fs::path executable = fs::absolute(argv[1]), work = fs::absolute(argv[2]);
    fs::remove_all(work);
    for (int i = 3; i < argc; ++i) {
      const fs::path input = fs::absolute(argv[i]);
      check(executable, input, work / input.filename());
    }
    return EXIT_SUCCESS;
  } catch (const std::exception &error) {
    std::cerr << "workflow seed: " << error.what() << '\n';
    return EXIT_FAILURE;
  }
}
