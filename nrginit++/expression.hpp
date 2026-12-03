#ifndef NRGLJUBLJANA_INIT_EXPRESSION_HPP
#define NRGLJUBLJANA_INIT_EXPRESSION_HPP

#include <cstddef>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

namespace NRG::Initializer::Wolfram {

struct Source {
  std::string name;
  std::string text;
};

struct Location {
  std::shared_ptr<const Source> source;
  std::size_t offset = 0;
  [[noreturn]] void fail(std::string_view message) const;
};

enum class Kind { symbol, integer, real, string, call };

struct Expression {
  Kind kind;
  Location location;
  std::string text;
  // Calls store the head followed by the arguments.
  std::vector<Expression> parts;

  [[nodiscard]] bool is_call(std::string_view name, std::size_t arity) const;
};

Expression symbol(std::string_view name, const Location &location);
Expression call(std::string_view head, const Location &location, std::vector<Expression> arguments);
Expression parse(std::string source_name, std::string source_text);

} // namespace NRG::Initializer::Wolfram

#endif
