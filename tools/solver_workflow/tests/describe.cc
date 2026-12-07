// describe_model on models written for nrginit++ with their parameters unbound and without H: the channels and the
// impurity orbitals in the order of the seed, in several symmetry types, and the errors of the declarations. Nothing
// is solved.
//
// Usage: workflow_describe <work directory>
#include <nrgljubljana/solver_workflow.hpp>

#include "compare.hpp"

#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace {

namespace fs = std::filesystem;
using namespace NRG::Workflow;
using namespace workflow_test;

static_assert(workflow_api_version >= 6);

struct Case {
  std::string name;
  std::string model;
  std::vector<std::string> symtypes;
  std::size_t channels;
  std::vector<std::string> orbitals;
};

struct Refused {
  std::string name;
  std::string param;
  std::string model;
  std::string message;
};

const std::string siam = "def1ch[1];\nHint = U1 hubbard[d[]];\n";
const std::string two = "def2ch[2];\nimpuritybasis = {d[1], d[2]};\nHint = U1 hubbard[d[1]] + U2 hubbard[d[2]] + J nc[number[d[1]], number[d[2]]];\n";
const std::string side = "def1ch[2];\nHint = U1 hubbard[d[]] + Ua hubbard[a[]];\n";

const std::vector<Case> cases{
    {"siam", siam, {"QS", "QSZ", "ISO", "U1", "SPSU2", "SPU1"}, 1, {"d[]"}},
    {"two", two, {"QS", "QSZ", "U1"}, 2, {"d[1]", "d[2]"}},
    {"side", side, {"QS", "QSZ", "ISO", "U1"}, 1, {"d[]", "a[]"}},
    {"side-basis", "def1ch[2];\nimpuritybasis = {d[], a[]};\nHint = U1 hubbard[d[]] + Ua hubbard[a[]];\n", {"QS", "QSZ", "ISO"}, 1, {"d[]", "a[]"}},
    {"side-swapped", "def1ch[2];\nimpuritybasis = {a[], d[]};\nHint = U1 hubbard[d[]] + Ua hubbard[a[]];\n", {"QS", "QSZ", "ISO"}, 1, {"a[]", "d[]"}},
    {"phonon", "def1ch[1];\nMAKEPHONON = 1;\nHint = U1 hubbard[d[]] + omega phononnumber[Nph] + g number[d[]] (phononplus[Nph] + phononminus[Nph]);\n", {"QS", "QSZ"}, 1, {"d[]"}},
};

const std::vector<Refused> refused{
    {"repeated", "symtype=QSZ\n", "def1ch[2];\nimpuritybasis = {d[], d[]};\nHint = U1 hubbard[d[]];\n", "impuritybasis must not repeat an orbital"},
    {"wilson", "symtype=QSZ\n", "def1ch[1];\nimpuritybasis = {f[0]};\nHint = U1 hubbard[d[]];\n", "impuritybasis must contain only impurity orbitals"},
    {"count", "symtype=QSZ\n", "def1ch[2];\nimpuritybasis = {d[]};\nHint = U1 hubbard[d[]];\n", "impuritybasis must contain the declared impurity orbitals"},
    {"symtype", "symtype=NOSUCH\n", siam, "param: symtype requires"},
};

void write(const fs::path &file, const std::string &text) {
  std::ofstream out(file);
  check(bool(out << text), "Cannot write " + file.string());
}

fs::path directory(const fs::path &work, const std::string &name, const std::string &param, const std::string &model) {
  const auto dir = work / name;
  fs::create_directories(dir);
  write(dir / "param", "[param]\n" + param + "model=model.m\n");
  write(dir / "model.m", model);
  return dir;
}

std::string joined(const std::vector<std::string> &labels) {
  std::string text;
  for (const auto &label : labels) text += (text.empty() ? "" : " ") + label;
  return "{" + text + "}";
}

void run(const fs::path &work) {
  fs::remove_all(work);
  bool passed = true;
  for (const auto &c : cases)
    for (const auto &symtype : c.symtypes) {
      const auto name = c.name + "-" + symtype;
      const auto dir = directory(work, name, "symtype=" + symtype + "\n", c.model);
      std::string result;
      try {
        const auto description = describe_model({dir.string()}, "describe.log");
        result = std::to_string(description.channels) + " " + joined(description.impurity_orbitals);
      } catch (const std::exception &error) { result = std::string("error: ") + error.what(); }
      const auto expected = std::to_string(c.channels) + " " + joined(c.orbitals);
      const bool ok = result == expected;
      std::cout << name << ": " << result << (ok ? "" : " FAILED, expected " + expected) << '\n';
      passed = passed && ok;
    }
  for (const auto &r : refused) {
    const auto dir = directory(work, "refused-" + r.name, r.param, r.model);
    std::string message;
    try {
      describe_model({dir.string()}, "describe.log");
    } catch (const std::exception &error) { message = error.what(); }
    const bool ok = message.find(r.message) != std::string::npos;
    std::cout << "refused-" << r.name << ": " << (message.empty() ? "accepted" : message)
              << (ok ? "" : " FAILED, expected '" + r.message + "'") << '\n';
    passed = passed && ok;
  }
  for (const auto &entry : fs::directory_iterator(work))
    for (const auto &file : fs::directory_iterator(entry.path())) {
      const auto name = file.path().filename().string();
      check(name == "param" || name == "model.m" || name == "describe.log", "describe_model wrote " + file.path().string());
    }
  check(passed, "a description differs");
}

} // namespace

int main(int argc, char **argv) {
  try {
    check(argc == 2, "Usage: workflow_describe <work directory>");
    run(fs::absolute(argv[1]));
    std::cout << "The descriptions agree.\n";
    return 0;
  } catch (const std::exception &error) {
    std::cerr << "Describe: " << error.what() << '\n';
    return 1;
  }
}
