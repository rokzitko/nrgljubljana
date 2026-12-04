#include "evaluator.hpp"

#include "common/parser.hpp"

#include <boost/range/irange.hpp>

#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <numbers>
#include <ranges>
#include <set>
#include <stdexcept>
#include <utility>

namespace NRG::Initializer::Wolfram {
namespace {

bool numeric(const Value &value) {
  return std::holds_alternative<Exact>(value) || std::holds_alternative<double>(value) || std::holds_alternative<Complex>(value);
}

bool integer(const Value &value) {
  const auto *exact = std::get_if<Exact>(&value);
  return exact && denominator(*exact) == 1;
}

const Call *get_call(const Value &value, const std::string_view head) {
  const auto *expression = std::get_if<CallPtr>(&value);
  if (expression && (*expression)->head == head) return expression->get();
  return nullptr;
}

const Symbol *unresolved_symbol(const Value &value) {
  if (const auto *symbol = std::get_if<Symbol>(&value)) return symbol;
  if (const auto *expression = std::get_if<CallPtr>(&value))
    for (const auto &argument : (*expression)->arguments)
      if (const auto *symbol = unresolved_symbol(argument)) return symbol;
  return nullptr;
}

bool same_literal(const Value &left, const Value &right) {
  if (left.index() != right.index()) return false;
  if (const auto *exact = std::get_if<Exact>(&left)) return *exact == std::get<Exact>(right);
  if (const auto *machine = std::get_if<double>(&left)) return *machine == std::get<double>(right);
  if (const auto *machine = std::get_if<Complex>(&left)) return *machine == std::get<Complex>(right);
  if (const auto *text = std::get_if<std::string>(&left)) return *text == std::get<std::string>(right);
  if (const auto *orbital = std::get_if<Orbital>(&left)) return orbital->index == std::get<Orbital>(right).index;
  if (const auto *spin = std::get_if<SpinState>(&left)) return *spin == std::get<SpinState>(right);
  if (const auto *boolean = std::get_if<bool>(&left)) return *boolean == std::get<bool>(right);
  if (const auto *symbol = std::get_if<Symbol>(&left)) return symbol->name == std::get<Symbol>(right).name;
  if (const auto *call = std::get_if<CallPtr>(&left)) {
    const auto &other = *std::get<CallPtr>(right);
    return (*call)->head == other.head && std::ranges::equal((*call)->arguments, other.arguments, same_literal);
  }
  return std::holds_alternative<std::monostate>(left);
}

double finite(const double value, const Location &location) {
  if (!std::isfinite(value)) location.fail("Expected a finite real number");
  return value;
}

Value parse_number(const Expression &expression) {
  if (expression.kind == Kind::integer) {
    // cpp_int uses a leading zero to denote octal in its string constructor.
    const auto first = expression.text.find_first_not_of('0');
    return first == std::string::npos ? Exact(0) : Exact(boost::multiprecision::cpp_int(expression.text.substr(first)));
  }
  auto text = expression.text;
  if (const auto pos = text.find("*^"); pos != std::string::npos) text.replace(pos, 2, "e");
  try {
    return Tools::parse_parameter_double(text, "Real literal");
  } catch (const std::invalid_argument &error) {
    expression.location.fail(error.what());
  }
}

enum class Arithmetic { add, multiply };

Value tensor_arithmetic(const Arithmetic operation, const Value &left, const Value &right, const Location &location) {
  if (operation == Arithmetic::add) {
    auto result = as_tensor_operator(left, location);
    auto rhs = as_tensor_operator(right, location);
    result.insert(result.end(), std::make_move_iterator(rhs.begin()), std::make_move_iterator(rhs.end()));
    return result;
  }
  const auto *tensor = std::get_if<TensorOperator>(numeric(left) ? &right : &left);
  const auto &scalar = numeric(left) ? left : right;
  if (!tensor || !numeric(scalar)) location.fail("Times requires scalar factors and at most one operator; use nc for an ordered operator product");
  auto result = *tensor;
  const auto factor = complex(scalar, location);
  for (auto &term : result) term.fermions = AbelianShell::operator*(factor, std::move(term.fermions));
  return result;
}

Value arithmetic(const Arithmetic operation, const Value &left, const Value &right, const Location &location) {
  if (std::holds_alternative<TensorOperator>(left) || std::holds_alternative<TensorOperator>(right))
    return tensor_arithmetic(operation, left, right, location);
  if (const auto *lhs = std::get_if<Exact>(&left)) {
    if (const auto *rhs = std::get_if<Exact>(&right)) {
      if (operation == Arithmetic::add) return Exact(*lhs + *rhs);
      return Exact(*lhs * *rhs);
    }
  }
  if (numeric(left) && numeric(right)) {
    if (std::holds_alternative<Complex>(left) || std::holds_alternative<Complex>(right)) {
      const auto lhs = complex(left, location);
      const auto rhs = complex(right, location);
      return machine_number(operation == Arithmetic::add ? lhs + rhs : lhs * rhs, location);
    }
    const auto lhs = real(left, location);
    const auto rhs = real(right, location);
    return finite(operation == Arithmetic::add ? lhs + rhs : lhs * rhs, location);
  }

  if (operation == Arithmetic::add)
    return AbelianShell::operator+(as_operator(left, location), as_operator(right, location));
  if (const auto *op = std::get_if<Operator>(&left); op && numeric(right))
    return AbelianShell::operator*(complex(right, location), *op);
  if (const auto *op = std::get_if<Operator>(&right); op && numeric(left))
    return AbelianShell::operator*(complex(left, location), *op);
  location.fail("Times requires scalar factors and at most one operator; use nc for an ordered operator product");
}

template <typename T>
T integer_power(T factor, unsigned count) {
  T result = 1;
  for (; count > 0; count >>= 1) {
    if (count & 1U) result *= factor;
    if (count > 1) factor *= factor;
  }
  return result;
}

Value power(const Value &base, const Value &exponent, const Location &location) {
  if (integer(exponent)) {
    auto exp = numerator(std::get<Exact>(exponent));
    const bool reciprocal = exp < 0;
    if (reciprocal) exp = -exp;
    if (const auto *exact = std::get_if<Exact>(&base)) {
      if (exp > std::numeric_limits<unsigned>::max()) location.fail("Integer exponent out of range");
      if (*exact == 0 && reciprocal) location.fail("Division by zero");
      return integer_power(reciprocal ? Exact(1 / *exact) : *exact, exp.convert_to<unsigned>());
    }
    if (std::holds_alternative<Complex>(base) && exp <= std::numeric_limits<int>::max()) {
      // libc++ can evaluate pow(complex, int) via log/exp, leaving I^2 with a nonzero imaginary part.
      const auto z = complex(base, location);
      return machine_number(integer_power(reciprocal ? 1.0 / z : z, exp.convert_to<unsigned>()), location);
    }
  }
  if (std::holds_alternative<Complex>(base) || std::holds_alternative<Complex>(exponent))
    return machine_number(std::pow(complex(base, location), complex(exponent, location)), location);
  return finite(std::pow(real(base, location), real(exponent, location)), location);
}

using FermionProduct = std::vector<AbelianShell::Fermion>;

bool fermion_before(const AbelianShell::Fermion &left, const AbelianShell::Fermion &right) {
  if (left.dagger != right.dagger) return left.dagger;
  return left.mode < right.mode;
}

bool same_fermion(const AbelianShell::Fermion &left, const AbelianShell::Fermion &right) {
  return left.mode == right.mode && left.dagger == right.dagger;
}

struct FermionProductOrder {
  bool operator()(const FermionProduct &left, const FermionProduct &right) const {
    return std::lexicographical_compare(left.begin(), left.end(), right.begin(), right.end(), fermion_before);
  }
};

using OrderedFermionTerms = std::map<FermionProduct, Complex, FermionProductOrder>;

OrderedFermionTerms append_fermion(const OrderedFermionTerms &terms, const AbelianShell::Fermion &factor) {
  OrderedFermionTerms result;
  for (const auto &[ops, coefficient] : terms) {
    if (coefficient == Complex{}) continue;
    if (factor.dagger) {
      const AbelianShell::Fermion annihilator{factor.mode, false};
      const auto match = std::lower_bound(ops.begin(), ops.end(), annihilator, fermion_before);
      if (match != ops.end() && same_fermion(*match, annihilator)) {
        // The contraction crosses the annihilators to the right of the matching mode.
        auto contracted = ops;
        contracted.erase(contracted.begin() + (match - ops.begin()));
        result[std::move(contracted)] += (ops.end() - match - 1) % 2 == 0 ? coefficient : -coefficient;
      }
    }
    const auto position = std::lower_bound(ops.begin(), ops.end(), factor, fermion_before);
    if (position != ops.end() && same_fermion(*position, factor)) continue;
    auto product = ops;
    product.insert(product.begin() + (position - ops.begin()), factor);
    result[std::move(product)] += (ops.end() - position) % 2 == 0 ? coefficient : -coefficient;
  }
  return result;
}

Operator simplify_fermions(const Operator &op, const Location &location) {
  const auto require_finite = [&](const Complex coefficient) {
    if (!std::isfinite(coefficient.real()) || !std::isfinite(coefficient.imag()))
      location.fail("Simplify requires finite fermion coefficients");
  };
  OrderedFermionTerms combined;
  for (const auto &[coefficient, ops] : op) {
    require_finite(coefficient);
    if (coefficient == Complex{}) continue;
    if (std::ranges::is_sorted(ops, fermion_before)) {
      if (std::adjacent_find(ops.begin(), ops.end(), same_fermion) == ops.end()) combined[ops] += coefficient;
      continue;
    }
    // At each step, the prefix is in normal order. Merge contractions of the same product as they arise.
    OrderedFermionTerms prefix{{{}, coefficient}};
    for (const auto &factor : ops) {
      prefix = append_fermion(prefix, factor);
      if (prefix.empty()) break;
    }
    for (const auto &[product, weight] : prefix) combined[product] += weight;
  }
  Operator result;
  for (const auto &[ops, coefficient] : combined) {
    require_finite(coefficient);
    if (coefficient != Complex{}) result.push_back({coefficient, ops});
  }
  return result;
}

bool scalar_head(const std::string_view head) {
  constexpr std::array<std::string_view, 9> heads{"Plus", "Times", "Power", "Sqrt", "Exp", "Cos", "Sin", "Complex", "Conjugate"};
  return std::ranges::find(heads, head) != heads.end();
}

bool scalar_expression(const Value &value) {
  if (numeric(value) || std::holds_alternative<Symbol>(value)) return true;
  const auto *call = std::get_if<CallPtr>(&value);
  return call && scalar_head((*call)->head) && std::ranges::all_of((*call)->arguments, scalar_expression);
}

std::vector<Value> flatten_arguments(const std::string_view head, const Arguments args) {
  std::vector<Value> result;
  for (const auto &arg : args) {
    if (const auto *nested = get_call(arg, head))
      result.insert(result.end(), nested->arguments.begin(), nested->arguments.end());
    else
      result.push_back(arg);
  }
  return result;
}

bool zero_scalar(const Value &value, const Location &location) {
  if (const auto *exact = std::get_if<Exact>(&value)) return *exact == 0;
  return complex(value, location) == Complex{};
}

struct ScalarTerm {
  Value coefficient = Exact(1);
  std::vector<Value> factors;
};

ScalarTerm scalar_product(const Arguments args, const Location &location) {
  ScalarTerm product;
  for (const auto &arg : args) {
    if (numeric(arg)) product.coefficient = arithmetic(Arithmetic::multiply, product.coefficient, arg, location);
    else product.factors.push_back(arg);
  }
  return product;
}

Value product_expression(ScalarTerm product, const Location &location) {
  if (product.factors.empty() || zero_scalar(product.coefficient, location)) return std::move(product.coefficient);
  const auto *exact = std::get_if<Exact>(&product.coefficient);
  if (!exact || *exact != 1) product.factors.insert(product.factors.begin(), std::move(product.coefficient));
  if (product.factors.size() == 1) return std::move(product.factors.front());
  return make_call("Times", location, std::move(product.factors));
}

const Call *trig_square(const ScalarTerm &term) {
  if (term.factors.size() != 1) return nullptr;
  const auto *power = get_call(term.factors.front(), "Power");
  if (!power || power->arguments.size() != 2) return nullptr;
  const auto *exponent = std::get_if<Exact>(&power->arguments[1]);
  if (!exponent || *exponent != 2) return nullptr;
  const auto *function = std::get_if<CallPtr>(&power->arguments.front());
  if (!function || (*function)->arguments.size() != 1) return nullptr;
  return (*function)->head == "Sin" || (*function)->head == "Cos" ? function->get() : nullptr;
}

Value simplify_scalar_sum(const Arguments args, const Location &location) {
  std::vector<ScalarTerm> terms;
  Value constant = Exact(0);
  for (const auto &arg : args) {
    if (numeric(arg)) {
      constant = arithmetic(Arithmetic::add, constant, arg, location);
      continue;
    }
    const auto *product = get_call(arg, "Times");
    auto term = scalar_product(product ? Arguments(product->arguments) : Arguments(&arg, 1), location);
    const auto match = std::ranges::find_if(terms, [&](const auto &other) {
      return std::is_permutation(term.factors.begin(), term.factors.end(), other.factors.begin(), other.factors.end(), same_literal);
    });
    if (match == terms.end()) terms.push_back(std::move(term));
    else match->coefficient = arithmetic(Arithmetic::add, match->coefficient, term.coefficient, location);
  }

  std::vector<Value> result;
  for (auto term = terms.begin(); term != terms.end(); ++term) {
    if (zero_scalar(term->coefficient, location)) continue;
    if (const auto *trig = trig_square(*term)) {
      const auto pair = std::find_if(term + 1, terms.end(), [&](const auto &other) {
        const auto *other_trig = trig_square(other);
        return other_trig && trig->head != other_trig->head && same_literal(trig->arguments.front(), other_trig->arguments.front())
            && same_literal(term->coefficient, other.coefficient);
      });
      if (pair != terms.end()) {
        constant = arithmetic(Arithmetic::add, constant, term->coefficient, location);
        pair->coefficient = Exact(0);
        continue;
      }
    }
    result.push_back(product_expression(std::move(*term), location));
  }
  if (result.empty() || !zero_scalar(constant, location)) result.push_back(std::move(constant));
  if (result.size() == 1) return std::move(result.front());
  return make_call("Plus", location, std::move(result));
}

Complex chop_complex(const Complex value, const double tolerance) {
  const auto component = [tolerance](const double x) { return std::abs(x) < tolerance ? 0.0 : x; };
  return {component(value.real()), component(value.imag())};
}

Operator chop_operator(Operator op, const double tolerance) {
  for (auto &term : op) term.coef = chop_complex(term.coef, tolerance);
  std::erase_if(op, [](const auto &term) { return term.coef == Complex{}; });
  return op;
}

std::optional<::Eigen::MatrixXcd> chop_matrix(const ::Eigen::MatrixXcd &matrix, const Complex scale, const double tolerance) {
  bool changed = false;
  ::Eigen::MatrixXcd result = matrix.unaryExpr([&](const Complex entry) {
    const auto coefficient = scale * entry;
    const auto rounded = chop_complex(coefficient, tolerance);
    changed |= rounded != coefficient;
    return rounded;
  });
  if (changed) return result;
  return std::nullopt;
}

TensorOperator chop_operator(const TensorOperator &op, const double tolerance) {
  TensorOperator result;
  for (const auto &term : op) {
    const auto inner = term.local[0].size() >= term.local[1].size() ? 0u : 1u;
    const auto outer = 1u - inner;
    const auto &matrix = term.local[inner];
    const auto &factor = term.local[outer];
    if (matrix.size() == 0) {
      auto fermions = chop_operator(term.fermions, tolerance);
      if (!fermions.empty()) result.push_back({std::move(fermions), {}});
      continue;
    }

    // The cutoff applies to the product of the fermion coefficient and local matrix elements.
    // Keep unaffected factors and split the affected entries of the smaller factor into matrix units.
    const bool has_outer = factor.size() != 0;
    const auto rows = has_outer ? factor.rows() : 1;
    const auto columns = has_outer ? factor.cols() : 1;
    Operator unmodified;
    for (const auto &fermion : term.fermions) {
      if (fermion.coef == Complex{}) continue;
      auto remaining = factor;
      bool changed = false;
      for (const auto i : boost::irange(::Eigen::Index{0}, rows))
        for (const auto j : boost::irange(::Eigen::Index{0}, columns)) {
          const auto scale = has_outer ? fermion.coef * factor(i, j) : fermion.coef;
          if (scale == Complex{}) continue;
          auto chopped = chop_matrix(matrix, scale, tolerance);
          if (!chopped) continue;
          changed = true;
          if (has_outer) remaining(i, j) = 0.0;
          if (chopped->isZero(0.0)) continue;
          TensorTerm kept{{{1.0, fermion.ops}}, {}, term.spaces};
          kept.local[inner] = std::move(*chopped);
          if (has_outer) {
            kept.local[outer] = ::Eigen::MatrixXcd::Zero(rows, columns);
            kept.local[outer](i, j) = 1.0;
          }
          result.push_back(std::move(kept));
        }
      if (!changed) {
        unmodified.push_back(fermion);
      } else if (has_outer && !remaining.isZero(0.0)) {
        TensorTerm kept{{fermion}, {}, term.spaces};
        kept.local[inner] = matrix;
        kept.local[outer] = std::move(remaining);
        result.push_back(std::move(kept));
      }
    }
    if (!unmodified.empty()) result.push_back({std::move(unmodified), term.local, term.spaces});
  }
  return result;
}

} // namespace

struct DelayedRule {
  std::string name;
  bool call;
  std::vector<Evaluator::Pattern> patterns;
  Expression body;
  Evaluator::Bindings locals;
};

struct PureFunction {
  Expression body;
  Evaluator::Bindings locals;
  std::optional<std::vector<std::string>> parameters;
};

TensorOperator as_tensor_operator(const Value &value, const Location &location) {
  if (const auto *op = std::get_if<TensorOperator>(&value)) return *op;
  return {{as_operator(value, location), {}}};
}

TensorOperator tensor_product(const TensorOperator &left, const TensorOperator &right, const Location &location) {
  TensorOperator result;
  for (const auto &a : left)
    for (const auto &b : right) {
      TensorTerm term{AbelianShell::product(a.fermions, b.fermions), a.local, a.spaces};
      for (const auto i : boost::irange(std::size_t{0}, term.local.size())) {
        if (b.local[i].size() == 0) continue;
        if (term.local[i].size() == 0) term.local[i] = b.local[i];
        else {
          if (a.spaces[i] != LocalSpace::unspecified && b.spaces[i] != LocalSpace::unspecified && a.spaces[i] != b.spaces[i])
            location.fail("Use ketbratensorproduct to place spin and oscillator operators on independent coordinates");
          if (term.local[i].cols() != b.local[i].rows()) location.fail("Inconsistent local dimensions in nc");
          term.local[i] = term.local[i] * b.local[i];
        }
        if (b.spaces[i] != LocalSpace::unspecified) term.spaces[i] = b.spaces[i];
      }
      result.push_back(std::move(term));
    }
  return result;
}

Value make_call(const std::string_view head, const Location &location, std::vector<Value> arguments) {
  return std::make_shared<const Call>(Call{std::string(head), location, std::move(arguments)});
}

double real(const Value &value, const Location &location) {
  if (const auto *machine = std::get_if<double>(&value)) return finite(*machine, location);
  if (const auto *machine = std::get_if<Complex>(&value); machine && machine->imag() == 0.0) return finite(machine->real(), location);
  if (const auto *exact = std::get_if<Exact>(&value)) {
    const auto result = finite(exact->convert_to<double>(), location);
    if (result == 0.0 && *exact != 0) location.fail("Exact number underflows machine arithmetic");
    return result;
  }
  if (const auto *symbol = unresolved_symbol(value)) symbol->location.fail("Unresolved symbol " + symbol->name);
  location.fail("Expected a real number");
}

Complex complex(const Value &value, const Location &location) {
  if (const auto *machine = std::get_if<Complex>(&value)) {
    if (!std::isfinite(machine->real()) || !std::isfinite(machine->imag())) location.fail("Expected a finite complex number");
    return *machine;
  }
  return real(value, location);
}

Value machine_number(const Complex value, const Location &location) {
  if (value.imag() == 0.0) return finite(value.real(), location);
  if (!std::isfinite(value.real()) || !std::isfinite(value.imag())) location.fail("Expected a finite complex number");
  return value;
}

Operator as_operator(const Value &value, const Location &location) {
  if (const auto *op = std::get_if<Operator>(&value)) return *op;
  return AbelianShell::operator*(complex(value, location), AbelianShell::unity());
}

Evaluator::Evaluator() {
  bind("Pi", std::numbers::pi_v<double>);
  bind("I", Complex(0.0, 1.0));
  bind("True", true);
  bind("False", false);
  bind("Null", std::monostate{});

  add_builtin("Plus", [](const Location &location, const Arguments args) {
    Value result = Exact(0);
    for (const auto &arg : args) result = arithmetic(Arithmetic::add, result, arg, location);
    return result;
  });
  add_builtin("Total", [](const Location &location, const Arguments args) {
    const auto *list = args.size() == 1 ? get_call(args.front(), "List") : nullptr;
    if (!list) location.fail("Total expects one list");
    Value result = Exact(0);
    for (const auto &value : list->arguments) result = arithmetic(Arithmetic::add, result, value, location);
    return result;
  });
  add_builtin("Length", [](const Location &location, const Arguments args) -> Value {
    if (args.size() != 1) location.fail("Length expects one list");
    if (const auto *list = get_call(args.front(), "List")) return Exact(list->arguments.size());
    if (unresolved_symbol(args.front())) return make_call("Length", location, {args.front()});
    location.fail("Length expects one list");
  }, BuiltinArguments::symbolic);
  add_builtin("Part", [](const Location &location, const Arguments args) -> Value {
    if (args.size() < 2) location.fail("Part expects a list and integer indices");
    const Value *part = &args.front();
    for (const auto &index : args.subspan(1)) {
      const auto *list = get_call(*part, "List");
      if ((!list && unresolved_symbol(*part)) || unresolved_symbol(index))
        return make_call("Part", location, std::vector<Value>(args.begin(), args.end()));
      if (!list || !integer(index)) location.fail("Part expects a list and exact integer indices");
      auto position = std::get<Exact>(index);
      if (position < 0) position += list->arguments.size() + 1;
      if (position < 1 || position > list->arguments.size()) location.fail("Part index is out of range");
      part = &list->arguments[position.convert_to<std::size_t>() - 1];
    }
    return *part;
  }, BuiltinArguments::symbolic);
  add_builtin("Times", [](const Location &location, const Arguments args) {
    Value result = Exact(1);
    for (const auto &arg : args) result = arithmetic(Arithmetic::multiply, result, arg, location);
    return result;
  });
  add_builtin("Power", [](const Location &location, const Arguments args) {
    if (args.size() != 2) location.fail("Power expects two arguments");
    return power(args[0], args[1], location);
  });
  add_builtin("Sqrt", [](const Location &location, const Arguments args) {
    if (args.size() != 1) location.fail("Sqrt expects one argument");
    const auto value = complex(args[0], location);
    if (value.imag() == 0.0 && value.real() >= 0.0) return Value(finite(std::sqrt(value.real()), location));
    return machine_number(std::sqrt(value), location);
  });
  add_builtin("Exp", [](const Location &location, const Arguments args) {
    if (args.size() != 1) location.fail("Exp expects one argument");
    return machine_number(std::exp(complex(args[0], location)), location);
  });
  add_builtin("Cos", [](const Location &location, const Arguments args) {
    if (args.size() != 1) location.fail("Cos expects one argument");
    return machine_number(std::cos(complex(args[0], location)), location);
  });
  add_builtin("Sin", [](const Location &location, const Arguments args) {
    if (args.size() != 1) location.fail("Sin expects one argument");
    return machine_number(std::sin(complex(args[0], location)), location);
  });
  add_builtin("Complex", [](const Location &location, const Arguments args) {
    if (args.size() != 2) location.fail("Complex expects real and imaginary parts");
    return machine_number(Complex(real(args[0], location), real(args[1], location)), location);
  });
  add_builtin("Conjugate", [](const Location &location, const Arguments args) -> Value {
    if (args.size() != 1) location.fail("Conjugate expects one number");
    if (const auto *value = std::get_if<Complex>(&args[0])) return machine_number(std::conj(*value), location);
    if (std::holds_alternative<Symbol>(args[0])) return make_call("Conjugate", location, {args[0]});
    static_cast<void>(real(args[0], location));
    return args[0];
  });
  add_builtin("Chop", [](const Location &location, const Arguments args) -> Value {
    if (args.empty() || args.size() > 2) location.fail("Chop expects an expression and optional tolerance");
    const auto tolerance = args.size() == 2 ? real(args[1], location) : 1e-10;
    if (tolerance < 0.0) location.fail("Chop requires a nonnegative tolerance");
    if (const auto *op = std::get_if<Operator>(&args[0])) return chop_operator(*op, tolerance);
    if (const auto *op = std::get_if<TensorOperator>(&args[0])) return chop_operator(*op, tolerance);
    if (std::holds_alternative<Exact>(args[0])) return args[0];
    const auto result = chop_complex(complex(args[0], location), tolerance);
    if (result == Complex{}) return Exact(0);
    return machine_number(result, location);
  });
  add_builtin("Not", [](const Location &location, const Arguments args) {
    if (args.size() != 1 || !std::holds_alternative<bool>(args[0])) location.fail("Not expects a Boolean operand");
    return !std::get<bool>(args[0]);
  });
  add_builtin("MemberQ", [](const Location &location, const Arguments args) -> Value {
    const auto *list = args.size() == 2 ? get_call(args.front(), "List") : nullptr;
    if (!list) location.fail("MemberQ expects a list and a value");
    return std::ranges::any_of(list->arguments, [&](const auto &item) { return same_literal(item, args[1]); });
  }, BuiltinArguments::symbolic);
  const auto compare = [this](const std::string &name, auto operation) {
    add_builtin(name, [name, operation](const Location &location, const Arguments args) -> Value {
      if (args.size() != 2) location.fail(name + " expects two arguments");
      if (name == "Equal" && (std::holds_alternative<std::string>(args[0]) || std::holds_alternative<std::string>(args[1])))
        return same_literal(args[0], args[1]);
      if (name == "Equal" && (std::holds_alternative<Complex>(args[0]) || std::holds_alternative<Complex>(args[1])))
        return complex(args[0], location) == complex(args[1], location);
      const auto *left = std::get_if<Exact>(&args[0]);
      const auto *right = std::get_if<Exact>(&args[1]);
      if (left && right) return operation(*left, *right);
      return operation(real(args[0], location), real(args[1], location));
    });
  };
  compare("Greater", std::greater<>{});
  compare("Less", std::less<>{});
  compare("GreaterEqual", std::greater_equal<>{});
  compare("LessEqual", std::less_equal<>{});
  compare("Equal", std::equal_to<>{});
}

void Evaluator::bind(std::string name, Value value) {
  values.insert_or_assign(std::move(name), std::move(value));
}

void Evaluator::add_builtin(std::string name, Builtin builtin, const BuiltinArguments arguments) {
  builtins.emplace(std::move(name), BuiltinDefinition{std::move(builtin), arguments});
}

void Evaluator::remove_builtin(const std::string_view name) {
  if (const auto found = builtins.find(name); found != builtins.end()) builtins.erase(found);
}

void Evaluator::set_listable(std::string name) {
  listable.insert(std::move(name));
}

void Evaluator::set_fermion_arguments(FermionArguments describe) {
  fermion_arguments = std::move(describe);
}

bool Evaluator::has_value(const std::string_view name) const {
  return values.contains(name);
}

std::optional<Value> Evaluator::lookup(const std::string_view name) {
  return lookup(name, 0);
}

std::optional<Value> Evaluator::lookup(const std::string_view name, const std::size_t depth) {
  const auto binding = values.find(name);
  if (binding == values.end()) return std::nullopt;
  if (const auto *value = std::get_if<Value>(&binding->second)) return *value;
  // The body can replace its own definition while it is being evaluated.
  const auto delayed = std::get<std::shared_ptr<const DelayedValue>>(binding->second);
  return evaluate(delayed->body, delayed->locals, depth);
}

std::vector<Evaluator::Pattern> Evaluator::parse_patterns(const std::span<const Expression> arguments, const Bindings &locals,
                                                         const std::size_t depth) {
  std::vector<Pattern> patterns;
  std::set<std::string> names;
  for (const auto &argument : arguments) {
    if (argument.is_call("Pattern", 2)) {
      const auto &formal = argument.parts[1];
      const auto &blank = argument.parts[2];
      if (formal.kind != Kind::symbol || !names.insert(formal.text).second)
        argument.location.fail("Pattern arguments must have distinct names");
      auto type = Pattern::Blank::any;
      if (blank.is_call("Blank", 1) && blank.parts[1].kind == Kind::symbol) {
        const auto &head = blank.parts[1].text;
        if (head == "Integer") type = Pattern::Blank::integer;
        else if (head == "Function") type = Pattern::Blank::function;
        else if (head == "List") type = Pattern::Blank::list;
        else blank.location.fail("Only Integer, Function and List typed blanks are supported");
      } else if (!blank.is_call("Blank", 0)) {
        blank.location.fail("Expected a blank");
      }
      patterns.push_back({formal.text, type, {}});
    } else {
      auto literal = evaluate(argument, locals, depth + 1);
      if (!numeric(literal) && !std::holds_alternative<bool>(literal) && !std::holds_alternative<std::string>(literal)
          && !std::holds_alternative<Orbital>(literal) && !std::holds_alternative<Symbol>(literal))
        argument.location.fail("Expected a numeric, boolean, string, orbital or symbol literal in the pattern");
      patterns.push_back({{}, Pattern::Blank::any, std::move(literal)});
    }
  }
  return patterns;
}

bool Evaluator::match_arguments(const std::span<const Pattern> patterns, const Arguments arguments, Bindings &bindings) {
  if (patterns.size() != arguments.size()) return false;
  for (std::size_t i = 0; i < arguments.size(); ++i) {
    const auto &pattern = patterns[i];
    const auto &value = arguments[i];
    if (pattern.literal) {
      if (!same_literal(*pattern.literal, value)) return false;
    } else {
      if (pattern.blank == Pattern::Blank::integer && !integer(value)) return false;
      if (pattern.blank == Pattern::Blank::function && !std::holds_alternative<PureFunctionPtr>(value)) return false;
      if (pattern.blank == Pattern::Blank::list && !get_call(value, "List")) return false;
      bindings.insert_or_assign(pattern.name, value);
    }
  }
  return true;
}

void Evaluator::define(const Expression &left, DefinitionBody body, const Bindings &locals, const std::size_t depth) {
  const bool delayed = std::holds_alternative<Expression>(body);
  const bool conditional = delayed && left.is_call("Condition", 2);
  const auto &signature = conditional ? left.parts[1] : left;
  if (signature.kind != Kind::call || signature.parts.front().kind != Kind::symbol)
    left.location.fail(delayed ? "SetDelayed expects a symbol or a function definition" : "Set expects a symbol or a literal function application");
  const auto &name = signature.parts.front().text;
  if (builtins.contains(name) || name == "Simplify") left.location.fail("Cannot assign to built-in function " + name);
  Definition definition{parse_patterns(std::span(signature.parts).subspan(1), locals, depth), {}, std::move(body), 0};
  if (conditional) definition.condition = left.parts[2];
  for (const auto &pattern : definition.patterns)
    definition.specificity += pattern.literal ? 2 : int(pattern.blank != Pattern::Blank::any);

  auto &rules = definitions[name];
  const auto position = std::ranges::find_if(rules, [&](const auto &rule) { return rule->specificity <= definition.specificity; });
  rules.insert(position, std::make_shared<Definition>(std::move(definition)));
}

Value Evaluator::evaluate(const Expression &expression) {
  return evaluate(expression, {}, 0);
}

Value Evaluator::evaluate_call(const std::string_view name, const Location &location, std::vector<Value> arguments) {
  return apply(name, location, std::move(arguments), 0);
}

Value Evaluator::evaluate_function(const PureFunction &function, const Arguments arguments) {
  return evaluate_function(function, arguments, 0);
}

Value Evaluator::evaluate_function(const PureFunction &function, const Arguments arguments, const std::size_t depth) {
  auto locals = function.locals;
  if (function.parameters) {
    const auto &parameters = *function.parameters;
    if (arguments.size() < parameters.size()) function.body.location.fail("Too few arguments for Function");
    for (std::size_t i = 0; i < parameters.size(); ++i) locals.insert_or_assign(parameters[i], arguments[i]);
  } else {
    for (std::size_t i = 0; i < arguments.size(); ++i) locals.emplace("#" + std::to_string(i + 1), arguments[i]);
  }
  return evaluate(function.body, locals, depth);
}

Value Evaluator::evaluate(const Expression &expression, const Bindings &locals, const std::size_t depth) {
  const auto &location = expression.location;
  if (depth >= 128) location.fail("Wolfram evaluation recursion limit exceeded");
  if (expression.kind == Kind::symbol) {
    if (const auto it = locals.find(expression.text); it != locals.end()) return it->second;
    if (auto value = lookup(expression.text, depth + 1)) return std::move(*value);
    return Symbol{expression.text, location};
  }
  if (expression.kind == Kind::string) return expression.text;
  if (expression.kind != Kind::call) return parse_number(expression);

  const auto &head = expression.parts.front();
  const auto name = head.kind == Kind::symbol ? std::string_view(head.text) : std::string_view{};
  const auto arguments = std::span(expression.parts).subspan(1);
  if (name == "CompoundExpression") {
    Value result;
    for (const auto &argument : arguments) result = evaluate(argument, locals, depth + 1);
    return result;
  }
  if (name == "Set") {
    if (arguments.size() != 2) location.fail("Set expects two arguments");
    const auto &left = arguments[0];
    auto result = evaluate(arguments[1], locals, depth + 1);
    if (left.kind == Kind::symbol && !locals.contains(left.text)) bind(left.text, result);
    else define(left, result, locals, depth);
    return result;
  }
  if (name == "AddTo" || name == "AppendTo") {
    if (arguments.size() != 2 || arguments[0].kind != Kind::symbol || locals.contains(arguments[0].text))
      location.fail(std::string(name) + " expects an assignable symbol and a value");
    auto left = evaluate(arguments[0], locals, depth + 1);
    auto right = evaluate(arguments[1], locals, depth + 1);
    Value result;
    if (name == "AddTo") {
      result = apply("Plus", location, {std::move(left), std::move(right)}, depth + 1);
    } else {
      const auto *list = get_call(left, "List");
      if (!list) location.fail("AppendTo expects a symbol with a list value");
      auto entries = list->arguments;
      entries.push_back(std::move(right));
      result = make_call("List", location, std::move(entries));
    }
    bind(arguments[0].text, result);
    return result;
  }
  if (name == "D") {
    if (arguments.size() != 2) location.fail("D expects an expression and an unassigned symbol");
    const auto variable = evaluate(arguments[1], locals, depth + 1);
    const auto *symbol = std::get_if<Symbol>(&variable);
    if (!symbol) arguments[1].location.fail("D expects an unassigned symbol");
    return derivative(evaluate(arguments[0], locals, depth + 1), symbol->name, location, depth + 1);
  }
  if (name == "SetDelayed") {
    if (arguments.size() != 2) location.fail("SetDelayed expects two arguments");
    const auto &left = arguments[0];
    if (left.kind == Kind::symbol && !locals.contains(left.text))
      values.insert_or_assign(left.text, std::make_shared<const DelayedValue>(DelayedValue{arguments[1], locals}));
    else
      define(left, arguments[1], locals, depth);
    return {};
  }
  if (name == "ValueQ") {
    if (arguments.size() != 1 || arguments[0].kind != Kind::symbol) location.fail("ValueQ expects a symbol");
    const auto &symbol = arguments[0].text;
    return locals.contains(symbol) || has_value(symbol);
  }
  if (name == "Module" || name == "Modules") {
    if (arguments.size() != 2 || arguments[0].kind != Kind::call || arguments[0].parts.front().kind != Kind::symbol
        || arguments[0].parts.front().text != "List")
      location.fail("Module expects a list of locals and a body");
    const auto suffix = "/" + std::to_string(++module_serial);
    std::map<std::string, std::string, std::less<>> names;
    for (const auto &local : std::span(arguments[0].parts).subspan(1)) {
      const auto &declaration = local.is_call("Set", 2) ? local.parts[1] : local;
      if (declaration.kind != Kind::symbol || !names.emplace(declaration.text, declaration.text + suffix).second)
        local.location.fail("Module locals must have distinct names");
      if (local.is_call("Set", 2)) bind(names.at(declaration.text), evaluate(local.parts[2], locals, depth + 1));
    }
    // Fresh names also allow delayed rules formed inside the body to retain local variables.
    auto body = arguments[1];
    const auto rename = [&](auto &&self, Expression &node) -> void {
      if (node.kind == Kind::symbol) {
        if (const auto replacement = names.find(node.text); replacement != names.end()) node.text = replacement->second;
      }
      for (auto &part : node.parts) self(self, part);
    };
    rename(rename, body);
    return evaluate(body, locals, depth + 1);
  }
  if (name == "ToExpression") {
    if (arguments.size() != 1) location.fail("ToExpression expects a string");
    const auto argument = evaluate(arguments[0], locals, depth + 1);
    const auto *source = std::get_if<std::string>(&argument);
    if (!source) arguments[0].location.fail("ToExpression expects a string");
    return evaluate(parse("ToExpression", *source), locals, depth + 1);
  }
  if (name == "RuleDelayed") {
    if (arguments.size() != 2) location.fail("RuleDelayed expects two arguments");
    const auto &left = arguments[0];
    if (left.kind == Kind::symbol)
      return std::make_shared<const DelayedRule>(DelayedRule{left.text, false, {}, arguments[1], locals});
    if (left.kind != Kind::call || left.parts.front().kind != Kind::symbol || left.is_call("Pattern", 2))
      left.location.fail("RuleDelayed expects a symbol or a function pattern");
    auto patterns = parse_patterns(std::span(left.parts).subspan(1), locals, depth);
    return std::make_shared<const DelayedRule>(DelayedRule{left.parts.front().text, true, std::move(patterns), arguments[1], locals});
  }
  if (name == "Function") {
    if (arguments.size() != 1 && arguments.size() != 2) location.fail("Function expects a body and optionally a list of parameters");
    std::optional<std::vector<std::string>> parameters;
    if (arguments.size() == 2) {
      const auto &formal = arguments.front();
      auto list = arguments.first(1);
      if (formal.kind == Kind::call && formal.parts.front().kind == Kind::symbol && formal.parts.front().text == "List")
        list = std::span(formal.parts).subspan(1);
      parameters.emplace();
      std::set<std::string> names;
      for (const auto &parameter : list) {
        if (parameter.kind != Kind::symbol || !names.insert(parameter.text).second)
          parameter.location.fail("Function parameters must be distinct symbols");
        parameters->push_back(parameter.text);
      }
    }
    auto captured = locals;
    std::erase_if(captured, [](const auto &binding) { return binding.first.starts_with('#'); });
    return std::make_shared<const PureFunction>(PureFunction{arguments.back(), std::move(captured), std::move(parameters)});
  }
  if (name == "Slot") {
    if (arguments.size() != 1 || arguments[0].kind != Kind::integer) location.fail("Slot expects a positive integer index");
    const auto index = std::get<Exact>(parse_number(arguments[0]));
    if (index <= 0) location.fail("Slot expects a positive integer index");
    const auto key = "#" + numerator(index).convert_to<std::string>();
    if (const auto it = locals.find(key); it != locals.end()) return it->second;
    location.fail("Missing argument for slot " + key);
  }
  if (name == "If") {
    if (arguments.size() != 2 && arguments.size() != 3) location.fail("If expects two or three arguments");
    const auto condition = evaluate(arguments[0], locals, depth + 1);
    const auto *decision = std::get_if<bool>(&condition);
    if (!decision) arguments[0].location.fail("If condition must evaluate to True or False");
    if (*decision) return evaluate(arguments[1], locals, depth + 1);
    return arguments.size() == 3 ? evaluate(arguments[2], locals, depth + 1) : Value{};
  }
  if (name == "Sum" || name == "Table") {
    if (arguments.size() < 2) location.fail(std::string(name) + " expects an expression and at least one iterator");
    return iterate(name, arguments.front(), arguments.subspan(1), locals, depth + 1);
  }
  if (name == "And" || name == "Or") {
    const bool short_circuit_value = name == "Or";
    for (const auto &argument : arguments) {
      const auto value = evaluate(argument, locals, depth + 1);
      const auto *condition = std::get_if<bool>(&value);
      if (!condition) argument.location.fail(std::string(name) + " operands must evaluate to True or False");
      if (*condition == short_circuit_value) return short_circuit_value;
    }
    return !short_circuit_value;
  }

  PureFunctionPtr function;
  if (head.kind != Kind::symbol) {
    const auto value = evaluate(head, locals, depth + 1);
    const auto *callable = std::get_if<PureFunctionPtr>(&value);
    if (!callable) head.location.fail("Expected a callable function");
    function = *callable;
  } else if (const auto it = locals.find(name); it != locals.end()) {
    if (const auto *callable = std::get_if<PureFunctionPtr>(&it->second)) function = *callable;
  }

  std::vector<Value> evaluated;
  evaluated.reserve(arguments.size());
  for (const auto &argument : arguments) evaluated.push_back(evaluate(argument, locals, depth + 1));
  if (function) return evaluate_function(*function, evaluated, depth + 1);
  return apply(name, location, std::move(evaluated), depth);
}

Value Evaluator::derivative(const Value &value, const std::string_view variable, const Location &location, const std::size_t depth) {
  if (depth >= 128) location.fail("Wolfram evaluation recursion limit exceeded");
  if (const auto *symbol = std::get_if<Symbol>(&value)) return Exact(symbol->name == variable ? 1 : 0);
  const auto *expression = std::get_if<CallPtr>(&value);
  if (!expression) return Exact(0);
  const auto &[head, source, args] = **expression;
  std::vector<std::pair<std::size_t, Value>> nonzero;
  for (const auto i : boost::irange(std::size_t{0}, args.size())) {
    auto term = derivative(args[i], variable, source, depth + 1);
    if (const auto *number = std::get_if<Exact>(&term); number && *number == 0) continue;
    nonzero.emplace_back(i, std::move(term));
  }
  if (nonzero.empty()) return Exact(0);
  std::vector<Value> terms;
  if (head == "Plus" || head == "Times" || head == "nc" || head == "NonCommutativeMultiply") {
    for (auto &[index, term] : nonzero) {
      if (head == "Plus") {
        terms.push_back(std::move(term));
      } else {
        auto factors = args;
        factors[index] = std::move(term);
        terms.push_back(apply(head, source, std::move(factors), depth + 1));
      }
    }
    return apply("Plus", source, std::move(terms), depth + 1);
  }
  if (head == "Exp")
    return apply("Times", source, {value, std::move(nonzero.front().second)}, depth + 1);
  if (head == "Power" && args.size() == 2 && numeric(args[1]) && nonzero.size() == 1 && nonzero.front().first == 0) {
    if (complex(args[1], source) == Complex{}) return Exact(0);
    const auto exponent = apply("Plus", source, {args[1], Exact(-1)}, depth + 1);
    const auto factor = apply("Power", source, {args[0], exponent}, depth + 1);
    return apply("Times", source, {args[1], factor, std::move(nonzero.front().second)}, depth + 1);
  }
  source.fail("D does not support a variable in " + head);
}

Value Evaluator::iterate(const std::string_view operation, const Expression &term, const std::span<const Expression> iterators,
                         const Bindings &locals, const std::size_t depth) {
  if (depth >= 128) term.location.fail("Wolfram evaluation recursion limit exceeded");
  if (iterators.empty()) return evaluate(term, locals, depth);

  const auto &iterator = iterators.front();
  const bool from_one = iterator.is_call("List", 2);
  if ((!from_one && !iterator.is_call("List", 3)) || iterator.parts[1].kind != Kind::symbol)
    iterator.location.fail(std::string(operation) + " expects an iterator {i, max} or {i, min, max}");
  const auto first = from_one ? Value(Exact(1)) : evaluate(iterator.parts[2], locals, depth + 1);
  const auto last = evaluate(iterator.parts.back(), locals, depth + 1);

  Bindings scoped = locals;
  std::vector<Value> terms;
  const auto add_term = [&](const Value &value) {
    scoped.insert_or_assign(iterator.parts[1].text, value);
    terms.push_back(iterate(operation, term, iterators.subspan(1), scoped, depth + 1));
  };
  if (const auto *list = from_one ? get_call(last, "List") : nullptr) {
    for (const auto &value : list->arguments) add_term(value);
  } else {
    if (!integer(first) || !integer(last)) iterator.location.fail(std::string(operation) + " expects exact integer bounds or a list of values");
    const auto upper = numerator(std::get<Exact>(last));
    for (auto index = numerator(std::get<Exact>(first)); index <= upper; ++index) add_term(Exact(index));
  }
  return apply(operation == "Sum" ? "Plus" : "List", iterator.location, std::move(terms), depth);
}

Value Evaluator::replace(const Value &value, const Arguments rules, const std::size_t depth) {
  const auto delayed_function = [](const Value &entry) {
    const auto *rule = std::get_if<DelayedRulePtr>(&entry);
    return rule && (*rule)->call;
  };
  if (fermion_arguments && std::ranges::any_of(rules, delayed_function)) {
    if (const auto *op = std::get_if<Operator>(&value)) {
      std::vector<Value> sum;
      for (const auto &[coef, factors] : *op) {
        if (coef == Complex{}) continue;
        std::vector<Value> product{machine_number(coef, {})};
        for (const auto &factor : factors) {
          std::optional<Value> replacement;
          for (const auto &entry : rules) {
            if (!delayed_function(entry)) continue;
            const auto &rule = *std::get<DelayedRulePtr>(entry);
            const auto arguments = fermion_arguments(factor, rule.name, rule.patterns.size());
            auto bindings = rule.locals;
            if (arguments && match_arguments(rule.patterns, *arguments, bindings)) {
              replacement = evaluate(rule.body, bindings, depth + 1);
              break;
            }
          }
          product.push_back(replacement ? std::move(*replacement) : Value(Operator{{1.0, {factor}}}));
        }
        sum.push_back(apply("nc", {}, std::move(product), depth + 1));
      }
      return apply("Plus", {}, std::move(sum), depth + 1);
    }
    if (const auto *op = std::get_if<TensorOperator>(&value)) {
      std::vector<Value> sum;
      for (const auto &term : *op) {
        TensorOperator local{{AbelianShell::unity(), term.local, term.spaces}};
        sum.push_back(apply("nc", {}, {replace(term.fermions, rules, depth + 1), std::move(local)}, depth + 1));
      }
      return apply("Plus", {}, std::move(sum), depth + 1);
    }
  }
  const auto *symbol = std::get_if<Symbol>(&value);
  const auto *expression = std::get_if<CallPtr>(&value);
  for (const auto &entry : rules) {
    if (const auto *immediate = get_call(entry, "Rule")) {
      if (symbol && symbol->name == std::get<Symbol>(immediate->arguments[0]).name) return immediate->arguments[1];
    } else {
      const auto &rule = *std::get<DelayedRulePtr>(entry);
      if (!rule.call) {
        if (symbol && symbol->name == rule.name) return evaluate(rule.body, rule.locals, depth + 1);
        continue;
      }
      if (expression && (*expression)->head == rule.name) {
        auto bindings = rule.locals;
        if (match_arguments(rule.patterns, (*expression)->arguments, bindings)) return evaluate(rule.body, bindings, depth + 1);
      }
      if (const auto *op = std::get_if<Operator>(&value);
          op && std::ranges::any_of(*op, [](const auto &term) { return !term.ops.empty() && term.coef != Complex{}; }))
        rule.body.location.fail("Function replacement on a native fermion operator requires symbolic factors");
    }
  }
  if (expression) {
    const auto &call = **expression;
    if (depth >= 128) call.location.fail("Wolfram evaluation recursion limit exceeded");
    std::vector<Value> arguments;
    arguments.reserve(call.arguments.size());
    for (const auto &argument : call.arguments) arguments.push_back(replace(argument, rules, depth + 1));
    return apply(call.head, call.location, std::move(arguments), depth);
  }
  return value;
}

Value Evaluator::simplify_arithmetic(const Value &value, const std::size_t depth) {
  const auto *expression = std::get_if<CallPtr>(&value);
  if (!expression || !scalar_head((*expression)->head)) return value;
  const auto &[head, location, args] = **expression;
  if (depth >= 128) location.fail("Wolfram evaluation recursion limit exceeded");
  std::vector<Value> reduced;
  reduced.reserve(args.size());
  for (const auto &arg : args) reduced.push_back(simplify_arithmetic(arg, depth + 1));
  if ((head == "Plus" || head == "Times") && std::ranges::all_of(reduced, scalar_expression)) {
    auto flattened = flatten_arguments(head, reduced);
    if (head == "Plus") return simplify_scalar_sum(flattened, location);
    return product_expression(scalar_product(flattened, location), location);
  }
  return apply(head, location, std::move(reduced), depth);
}

Value Evaluator::simplify(const Value &value, const Location &location, const std::size_t depth) {
  if (depth >= 128) location.fail("Wolfram evaluation recursion limit exceeded");
  if (const auto *list = get_call(value, "List")) {
    std::vector<Value> entries;
    entries.reserve(list->arguments.size());
    for (const auto &entry : list->arguments) entries.push_back(simplify(entry, location, depth + 1));
    return make_call("List", list->location, std::move(entries));
  }
  auto reduced = simplify_arithmetic(value, depth + 1);
  if (const auto *op = std::get_if<Operator>(&reduced)) {
    auto terms = simplify_fermions(*op, location);
    if (terms.empty()) return Exact(0);
    if (terms.size() == 1 && terms.front().ops.empty()) return machine_number(terms.front().coef, location);
    return terms;
  }
  if (const auto *op = std::get_if<TensorOperator>(&reduced)) {
    TensorOperator terms;
    for (const auto &term : *op) {
      auto fermions = simplify_fermions(term.fermions, location);
      if (!fermions.empty()) terms.push_back({std::move(fermions), term.local, term.spaces});
    }
    return terms;
  }
  if (!scalar_expression(reduced) && unresolved_symbol(reduced) && !get_call(reduced, "Simplify"))
    return make_call("Simplify", location, {std::move(reduced)});
  return reduced;
}

Value Evaluator::apply(const std::string_view name, const Location &location, std::vector<Value> arguments, const std::size_t depth) {
  if (depth >= 128) location.fail("Wolfram evaluation recursion limit exceeded");
  if (name == "List") return make_call(name, location, std::move(arguments));
  if (name == "ReleaseHold") {
    if (arguments.size() != 1) location.fail("ReleaseHold expects one argument");
    return std::move(arguments[0]);
  }
  if (name == "SameQ") {
    if (arguments.size() != 2) location.fail("SameQ expects two arguments");
    return same_literal(arguments[0], arguments[1]);
  }
  if (name == "Simplify") {
    if (arguments.size() != 1) location.fail("Simplify expects one expression");
    return simplify(arguments[0], location, depth);
  }
  if (name == "MyAssert") {
    if (arguments.size() != 1) location.fail("MyAssert expects one argument");
    const auto *passed = std::get_if<bool>(&arguments[0]);
    if (!passed || !*passed) location.fail("Assertion failed");
    return {};
  }
  if (name == "Rule") {
    if (arguments.size() != 2) location.fail("Rule expects two arguments");
    return make_call(name, location, std::move(arguments));
  }
  if (name == "Join") {
    std::vector<Value> joined;
    for (const auto &argument : arguments) {
      const auto *list = get_call(argument, "List");
      if (!list) location.fail("Join expects lists");
      joined.insert(joined.end(), list->arguments.begin(), list->arguments.end());
    }
    return make_call("List", location, std::move(joined));
  }
  if (name == "ReplaceAll") {
    if (arguments.size() != 2) location.fail("ReplaceAll expects an expression and rules");
    const auto *list = get_call(arguments[1], "List");
    const auto rules = list ? Arguments(list->arguments) : Arguments(arguments).subspan(1);
    for (const auto &value : rules) {
      if (std::holds_alternative<DelayedRulePtr>(value)) continue;
      const auto *rule = get_call(value, "Rule");
      if (!rule) location.fail("ReplaceAll expects a rule or list of rules");
      if (!std::holds_alternative<Symbol>(rule->arguments[0])) rule->location.fail("Immediate replacement rules require a symbol on the left");
    }
    return replace(arguments[0], rules, depth + 1);
  }
  if (const auto value = lookup(name, depth + 1)) {
    if (const auto *function = std::get_if<PureFunctionPtr>(&*value)) return evaluate_function(**function, arguments, depth + 1);
  }
  if (listable.contains(name)) {
    std::optional<std::size_t> length;
    for (const auto &argument : arguments) {
      const auto *list = get_call(argument, "List");
      if (!list) continue;
      if (length && *length != list->arguments.size()) location.fail(std::string(name) + " requires lists of equal length");
      length = list->arguments.size();
    }
    if (length) {
      std::vector<Value> result;
      result.reserve(*length);
      for (const auto index : boost::irange(std::size_t{0}, *length)) {
        std::vector<Value> elements;
        elements.reserve(arguments.size());
        for (const auto &argument : arguments) {
          const auto *list = get_call(argument, "List");
          elements.push_back(list ? list->arguments[index] : argument);
        }
        result.push_back(apply(name, location, std::move(elements), depth + 1));
      }
      return make_call("List", location, std::move(result));
    }
  }
  if (const auto builtin = builtins.find(name); builtin != builtins.end()) {
    // Keep symbolic leaves in otherwise supported calls until parameter
    // replacement can provide values. Operators themselves are native values.
    if (builtin->second.arguments == BuiltinArguments::concrete &&
        std::ranges::any_of(arguments, [](const Value &value) { return unresolved_symbol(value) != nullptr; }))
      return make_call(name, location, std::move(arguments));
    return builtin->second.invoke(location, arguments);
  }
  const auto definitions_it = definitions.find(name);
  if (definitions_it == definitions.end()) location.fail("Unsupported function " + std::string(name));

  // Evaluation can define new rules. Keep this invocation's candidate list valid.
  const auto rules = definitions_it->second;
  for (const auto &rule : rules) {
    Bindings bindings;
    if (!match_arguments(rule->patterns, arguments, bindings)) continue;
    if (rule->condition) {
      const auto condition = evaluate(*rule->condition, bindings, depth + 1);
      const auto *decision = std::get_if<bool>(&condition);
      if (!decision) rule->condition->location.fail("Condition must evaluate to True or False");
      if (!*decision) continue;
    }
    if (const auto *body = std::get_if<Expression>(&rule->body)) return evaluate(*body, bindings, depth + 1);
    const auto &body = std::get<Value>(rule->body);
    if (bindings.empty()) return body;
    // Set has already evaluated the body. Resolve only the remaining symbolic arguments.
    std::vector<Value> replacements;
    for (auto &[parameter, value] : bindings)
      replacements.push_back(make_call("Rule", location, {Symbol{parameter, location}, std::move(value)}));
    return replace(body, replacements, depth + 1);
  }
  location.fail("No matching definition for " + std::string(name));
}

} // namespace NRG::Initializer::Wolfram
