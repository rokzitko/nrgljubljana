#include "initialize.hpp"

#include "common/version.hpp"

#include <cstdlib>
#include <exception>
#include <iostream>
#include <stdexcept>
#include <string_view>

int main(const int argc, char *argv[]) {
  if (NRG::Tools::report_version_if_requested(argc, argv, "nrginit++")) return EXIT_SUCCESS;
  if (argc == 2 && (std::string_view(argv[1]) == "--help" || std::string_view(argv[1]) == "-h")) {
    std::cout << "Usage: nrginit++\nRead param in the current calculation directory and generate data,\n"
                 "or data.in and its companion matrices with options=GENERATE_TEMPLATE.\n"
                 "The files data, seed.vec and dhdz.in of an earlier run are deleted at the start.\n";
    return EXIT_SUCCESS;
  }
  try {
    if (argc != 1) throw std::invalid_argument("Expected no arguments. Use --help for usage.");
    NRG::Initializer::remove_previous_output();
    NRG::Initializer::initialize();
    std::cout << "Success!\n";
    return EXIT_SUCCESS;
  } catch (const std::exception &error) {
    std::cerr << "nrginit++: " << error.what() << '\n';
    return EXIT_FAILURE;
  }
}
