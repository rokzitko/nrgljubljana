#ifndef NRG_INSTANTIATE_SP2K_MODEL_HPP
#define NRG_INSTANTIATE_SP2K_MODEL_HPP

#include "sp2k-impurity.hpp"
#include "../common/parser.hpp"

#include <fstream>
#include <sstream>

namespace NRG::Tools {

// Each record occupies one line. Validate the number of entries before
// allocating a matrix with user-supplied dimensions.
inline SP2K::SP2KImpurity read_sp2k_model(const std::string &filename) {
  std::ifstream input(filename);
  if (!input) throw std::invalid_argument("Cannot open SP2K impurity file " + filename);
  SP2K::SP2KImpurity model;
  std::map<std::string,size_t> indices;
  bool have_sp = false, have_axial = false;
  size_t number = 0;
  for (std::string line; std::getline(input,line);) {
    ++number;
    std::istringstream record(line.substr(0,line.find('#')));
    std::string keyword;
    if (!(record >> keyword)) continue;
    const auto next = [&]() {
      std::string token;
      if (!(record >> token)) throw std::invalid_argument("Missing field in " + keyword);
      return token;
    };
    const auto integer = [&]() { return parse_parameter_int(next(),keyword); };
    const auto real = [&]() { return parse_parameter_double(next(),keyword); };
    const auto scalar = [&]() -> std::complex<double> {
      const auto token = next();
      const auto comma = token.find(',');
      if (comma == std::string::npos) return parse_parameter_double(token,keyword);
      if (token.front() != '(' || token.back() != ')') throw std::invalid_argument("Expected (real,imag)");
      return {parse_parameter_double(token.substr(1,comma-1),keyword),
              parse_parameter_double(token.substr(comma+1,token.size()-comma-2),keyword)};
    };
    const auto weight = [&]() {
      Symplectic::Weight labels{};
      for (size_t i = 0; i < model.channels; ++i) labels[i] = integer();
      return Symplectic::from_dynkin(labels,int(model.channels));
    };
    const auto matrix = [&](const int rows, const int cols) {
      std::vector<std::complex<double>> values;
      while (record >> std::ws && !record.eof()) values.push_back(scalar());
      if (rows < 1 || cols < 1 || values.size() != size_t(rows)*size_t(cols))
        throw std::invalid_argument("Wrong number of matrix entries in " + keyword);
      SP2K::Matrix result(rows,cols);
      size_t n = 0;
      for (int i = 0; i < rows; ++i)
        for (int j = 0; j < cols; ++j) result(i,j) = values[n++];
      return result;
    };
    try {
      if (!model.channels) {
        if (keyword != "sp2k" || integer() != Symplectic::convention)
          throw std::invalid_argument("Expected sp2k 1 CHANNELS header");
        const auto rank = integer();
        if (rank < 1 || rank > Symplectic::max_rank) throw std::invalid_argument("Invalid SP2K channel count");
        model.channels = size_t(rank);
      } else if (keyword == "sector") {
        const auto name = next();
        if (!Symplectic::valid_name(name) || !indices.emplace(name,model.sectors.size()).second)
          throw std::invalid_argument("Invalid or duplicate sector " + name);
        const int spin = integer(), parity = integer();
        const auto w = weight();
        const int m = integer();
        model.sectors.push_back({spin,w,parity,matrix(m,m)});
      } else if (keyword == "tensor" || keyword == "site") {
        const auto name = next();
        auto &tensors = keyword == "site" ? model.site_tensors : model.tensors;
        const int spin = integer(), parity = integer();
        const auto w = weight();
        const int q = keyword == "tensor" && (record >> std::ws) && !record.eof() ? integer() : spin%2;
        if (name == "total" || !tensors.emplace(name,SP2K::Tensor{spin,w,parity,{},q}).second)
          throw std::invalid_argument("Reserved or duplicate tensor " + name);
      } else if (keyword == "block" || keyword == "site_block") {
        const bool site = keyword == "site_block";
        const auto name = next();
        auto &tensors = site ? model.site_tensors : model.tensors;
        if (!tensors.contains(name)) throw std::invalid_argument("Undeclared tensor " + name);
        const auto index = [&]() {
          if (site) {
            const int a = integer();
            if (a < 0 || size_t(a) > model.channels) throw std::invalid_argument("Invalid site degree");
            return size_t(a);
          }
          const auto sector = next();
          if (!indices.contains(sector)) throw std::invalid_argument("Undeclared sector " + sector);
          return indices.at(sector);
        };
        const SP2K::Transition key{index(),index(),integer()};
        const auto copies = [&](size_t i) { return site ? 1 : int(model.sectors[i].h.rows()); };
        if (!tensors.at(name).blocks.emplace(key,matrix(copies(key.bra),copies(key.ket))).second)
          throw std::invalid_argument("Duplicate reduced block for " + name);
      } else if (keyword == "product") {
        model.products.push_back({next(),next(),next(),integer(),weight(),integer(),scalar()});
      } else if (keyword == "spin_exchange") {
        const auto name = next();
        const double jz = real();
        const double jperp = (record >> std::ws) && !record.eof() ? real() : jz;
        model.exchange.push_back({name == "total" ? "" : name,jz,jperp});
      } else if (keyword == "sp_exchange" && !have_sp) {
        model.symplectic_exchange = real();
        have_sp = true;
      } else if (keyword == "axial" && !have_axial) {
        model.field = real();
        model.anisotropy = real();
        model.quartic = real();
        have_axial = true;
      } else if (keyword == "contract") {
        model.contractions.push_back({next(),next(),scalar()});
      } else if (keyword == "hybridize") {
        // A complete Nambu tensor already includes both hopping directions.
        model.contractions.push_back({next(),"f0",real()/2.});
      } else {
        throw std::invalid_argument("Unknown or duplicate SP2K record " + keyword);
      }
      if (std::string extra; record >> extra) throw std::invalid_argument("Unexpected field " + extra);
    } catch (const std::invalid_argument &e) {
      throw std::invalid_argument(filename + ":" + std::to_string(number) + ": " + e.what());
    }
  }
  if (input.bad()) throw std::runtime_error("Error reading " + filename);
  if (!model.channels) throw std::invalid_argument("Missing sp2k header in " + filename);
  return model;
}

} // namespace NRG::Tools
#endif
