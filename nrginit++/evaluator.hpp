#ifndef NRGLJUBLJANA_INIT_EVALUATOR_HPP
#define NRGLJUBLJANA_INIT_EVALUATOR_HPP

#include "expression.hpp"
#include "abelian_shell.hpp"

#include <Eigen/Core>
#include <boost/multiprecision/cpp_int.hpp>

#include <array>
#include <functional>
#include <map>
#include <optional>
#include <set>
#include <span>
#include <variant>

namespace NRG::Initializer::Wolfram {

using Exact = boost::multiprecision::cpp_rational;
using Complex = AbelianShell::cmpl;
using Operator = AbelianShell::Operator;

enum class LocalSpace { unspecified, spin, oscillator };

struct TensorTerm {
  Operator fermions;
  // Independent local spin, orbital, or phonon factors. An empty matrix acts as identity.
  std::array<::Eigen::MatrixXcd, 2> local;
  std::array<LocalSpace, 2> spaces{};
};
using TensorOperator = std::vector<TensorTerm>;

struct Orbital {
  std::size_t index;
  std::string head{};
  std::vector<Exact> labels{};
};

struct SpinState {
  enum class Kind { ket, bra };

  Kind kind;
  std::size_t position;
  int two_j;
  int index; // Basis index, starting at m = j.

  bool operator==(const SpinState &) const = default;
};

struct FockState {
  std::map<AbelianShell::State, Complex> amplitudes;
  bool bra = false;
};

struct Symbol {
  std::string name;
  Location location;
};

struct Call;
using CallPtr = std::shared_ptr<const Call>;
struct DelayedRule;
using DelayedRulePtr = std::shared_ptr<const DelayedRule>;
struct PureFunction;
using PureFunctionPtr = std::shared_ptr<const PureFunction>;
using Value = std::variant<std::monostate, Exact, double, Complex, bool, std::string, Orbital, Operator, TensorOperator, SpinState, FockState,
                           Symbol, CallPtr, DelayedRulePtr, PureFunctionPtr>;
using Arguments = std::span<const Value>;

struct Call {
  std::string head;
  Location location;
  std::vector<Value> arguments;
};

[[nodiscard]] Value make_call(std::string_view head, const Location &location, std::vector<Value> arguments);
[[nodiscard]] bool same_operator(const Operator &left, const Operator &right);
[[nodiscard]] double real(const Value &value, const Location &location);
[[nodiscard]] Complex complex(const Value &value, const Location &location);
[[nodiscard]] Value machine_number(Complex value, const Location &location);
[[nodiscard]] Operator as_operator(const Value &value, const Location &location);
[[nodiscard]] TensorOperator as_tensor_operator(const Value &value, const Location &location);
[[nodiscard]] TensorOperator tensor_product(const TensorOperator &left, const TensorOperator &right, const Location &location);

class Evaluator {
 public:
  using Builtin = std::function<Value(const Location &, Arguments)>;
  using ArgumentGuard = std::function<bool(const Value &)>;
  using FermionArguments = std::function<std::optional<std::vector<Value>>(const AbelianShell::Fermion &, std::string_view, std::size_t)>;
  enum class BuiltinArguments { concrete, symbolic };

  Evaluator();
  void bind(std::string name, Value value);
  void add_builtin(std::string name, Builtin builtin, BuiltinArguments arguments = BuiltinArguments::concrete, ArgumentGuard guard = {});
  void remove_builtin(std::string_view name);
  void set_listable(std::string name);
  void set_fermion_arguments(FermionArguments describe);
  [[nodiscard]] bool has_value(std::string_view name) const;
  [[nodiscard]] std::string symbolic_parameter_hint(const Value &value) const;
  [[nodiscard]] std::optional<Value> lookup(std::string_view name);
  // Record whether the model reads a variable: as a symbol with a value or through a replacement rule.
  void track(std::string name);
  [[nodiscard]] bool was_read(std::string_view name) const;
  Value evaluate(const Expression &expression);
  Value evaluate_call(std::string_view name, const Location &location, std::vector<Value> arguments);
  Value evaluate_function(const PureFunction &function, Arguments arguments);

 private:
  friend struct DelayedRule;
  friend struct PureFunction;

  struct Pattern {
    enum class Blank { any, integer, function, list, symbol, string };
    enum class Arity { one, nonempty_sequence, sequence };
    std::string name;
    Blank blank = Blank::any;
    Arity arity = Arity::one;
    std::optional<Value> literal;
    std::vector<Pattern> application; // Head pattern followed by argument patterns.
  };
  using DefinitionBody = std::variant<Expression, Value>;
  using Bindings = std::map<std::string, Value, std::less<>>;
  struct Definition {
    std::vector<Pattern> patterns;
    std::optional<Expression> condition;
    DefinitionBody body;
    Bindings locals;
    int specificity = 0;
  };
  struct DelayedValue {
    Expression body;
    Bindings locals;
  };
  using SymbolBinding = std::variant<Value, std::shared_ptr<const DelayedValue>>;
  struct BuiltinDefinition {
    Builtin invoke;
    BuiltinArguments arguments;
    ArgumentGuard guard;
  };

  std::map<std::string, SymbolBinding, std::less<>> values;
  std::map<std::string, BuiltinDefinition, std::less<>> builtins;
  std::map<std::string, std::vector<std::shared_ptr<const Definition>>, std::less<>> definitions;
  std::set<std::string, std::less<>> listable;
  FermionArguments fermion_arguments;
  std::map<std::string, bool, std::less<>> tracked;
  std::size_t module_serial = 0;

  void mark_read(std::string_view name);

  std::vector<Pattern> parse_patterns(std::span<const Expression> signature, const Bindings &locals, std::size_t depth);
  static bool bind_pattern(const std::string &name, const Value &value, Bindings &bindings);
  static bool match_pattern(const Pattern &pattern, const Value &value, Bindings &bindings);
  static bool match_arguments(std::span<const Pattern> patterns, Arguments arguments, Bindings &bindings);
  void define(const Expression &left, DefinitionBody body, const Bindings &locals, std::size_t depth);
  std::optional<Value> lookup(std::string_view name, std::size_t depth);
  Value evaluate(const Expression &expression, const Bindings &locals, std::size_t depth);
  Value evaluate_function(const PureFunction &function, Arguments arguments, std::size_t depth);
  Value iterate(std::string_view operation, const Expression &term, std::span<const Expression> iterators,
                const Bindings &locals, std::size_t depth);
  Value invoke(const Value &callable, const Location &location, std::vector<Value> arguments, std::size_t depth);
  Value apply(std::string_view name, const Location &location, std::vector<Value> arguments, std::size_t depth);
  Value substitute(const Value &body, Bindings bindings, const Location &location, std::size_t depth);
  Value replace(const Value &value, Arguments rules, std::size_t depth);
  Value simplify_arithmetic(const Value &value, std::size_t depth);
  Value simplify(const Value &value, const Location &location, std::size_t depth);
  Value derivative(const Value &value, std::string_view variable, const Location &location, std::size_t depth);
};

} // namespace NRG::Initializer::Wolfram

#endif
