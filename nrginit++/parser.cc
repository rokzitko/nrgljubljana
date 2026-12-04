#include "expression.hpp"

#include <lexy/action/parse.hpp>
#include <lexy/callback.hpp>
#include <lexy/dsl.hpp>
#include <lexy/input/string_input.hpp>

#include <stdexcept>
#include <utility>

namespace NRG::Initializer::Wolfram {

void Location::fail(const std::string_view message) const {
  if (!source) throw std::runtime_error(std::string(message));
  std::size_t line = 1;
  std::size_t column = 1;
  for (std::size_t index = 0; index < offset; ++index) {
    if (source->text[index] == '\n') {
      ++line;
      column = 1;
    } else {
      ++column;
    }
  }
  throw std::runtime_error(source->name + ":" + std::to_string(line) + ":" + std::to_string(column) + ": " + std::string(message));
}

bool Expression::is_call(const std::string_view name, const std::size_t arity) const {
  return kind == Kind::call && parts.size() == arity + 1 && parts.front().kind == Kind::symbol && parts.front().text == name;
}

Expression symbol(const std::string_view name, const Location &location) {
  return {Kind::symbol, location, std::string(name), {}};
}

Expression call(const std::string_view head, const Location &location, std::vector<Expression> arguments) {
  arguments.insert(arguments.begin(), symbol(head, location));
  return {Kind::call, location, {}, std::move(arguments)};
}

namespace {

namespace dsl = lexy::dsl;
using SourcePtr = std::shared_ptr<const Source>;
using Input = lexy::string_input<lexy::utf8_char_encoding>;
using Token = lexy::lexeme_for<Input>;
using Expressions = std::vector<Expression>;

Location at(const SourcePtr &source, const char *position) {
  return {source, static_cast<std::size_t>(position - source->text.data())};
}

constexpr auto comment = [] {
  auto depth = dsl::context_counter<struct CommentDepth>;
  return LEXY_LIT("(*") >> (depth.create<1>() +
    dsl::loop((LEXY_LIT("(*") >> depth.inc()) |
              (LEXY_LIT("*)") >> (depth.dec() + dsl::if_(depth.is_zero() >> dsl::break_))) |
              (dsl::else_ >> dsl::code_point)));
}();

constexpr auto symbol_start = dsl::ascii::alpha / dsl::lit_c<'$'>;
constexpr auto symbol_token = dsl::identifier(symbol_start, symbol_start / dsl::ascii::digit);
constexpr auto number_start = dsl::ascii::digit / dsl::lit_c<'.'>;

struct Number {
  static constexpr auto rule = [] {
    auto digits = dsl::digits<>;
    auto decimal = (digits >> dsl::if_(dsl::period >> dsl::if_(digits))) | (dsl::period >> digits);
    auto exponent = LEXY_LIT("*^") >> (dsl::sign + digits);
    return dsl::peek(number_start) >> dsl::capture(dsl::token(decimal + dsl::if_(exponent)));
  }();
  static constexpr auto value = lexy::bind(lexy::callback<Expression>([](const SourcePtr &source, const Token token) {
    std::string text(token.begin(), token.end());
    const auto kind = text.find_first_of(".*") == std::string::npos ? Kind::integer : Kind::real;
    return Expression{kind, at(source, token.begin()), std::move(text), {}};
  }), lexy::parse_state, lexy::_1);
};

constexpr auto string_escapes = lexy::symbol_table<char>
  .map(dsl::lit_c<'"'>, '"')
  .map(dsl::lit_c<'\\'>, '\\')
  .map(dsl::lit_c<'n'>, '\n')
  .map(dsl::lit_c<'t'>, '\t')
  .map(dsl::lit_c<'r'>, '\r');

struct String {
  static constexpr auto rule = dsl::position(dsl::quoted(dsl::code_point, dsl::backslash_escape.symbol<string_escapes>()));
  static constexpr auto value = lexy::as_string<std::string> >>
    lexy::bind(lexy::callback<Expression>([](const SourcePtr &source, const char *position, std::string text) {
      return Expression{Kind::string, at(source, position), std::move(text), {}};
    }), lexy::parse_state, lexy::_1, lexy::_2);
};

struct Blank {
  static constexpr auto marker = LEXY_LIT("___") | LEXY_LIT("__") | LEXY_LIT("_");
  static constexpr auto rule = dsl::peek(dsl::lit_c<'_'>) >> dsl::no_whitespace(dsl::capture(dsl::token(marker)) + dsl::opt(symbol_token));
  static Expression make(const SourcePtr &source, const Token token, Expressions types) {
    const auto head = token.size() == 1 ? "Blank" : token.size() == 2 ? "BlankSequence" : "BlankNullSequence";
    return call(head, at(source, token.begin()), std::move(types));
  }
  static constexpr auto value = lexy::bind(lexy::callback<Expression>(
    [](const SourcePtr &source, const Token token, lexy::nullopt) { return make(source, token, {}); },
    [](const SourcePtr &source, const Token token, const Token type) {
      return make(source, token, {symbol({type.data(), type.size()}, at(source, type.begin()))});
    }), lexy::parse_state, lexy::_1, lexy::_2);
};

struct SymbolOrPattern {
  static constexpr auto rule = dsl::peek(symbol_start) >> dsl::no_whitespace(symbol_token + dsl::opt(dsl::p<Blank>));
  static constexpr auto value = lexy::bind(lexy::callback<Expression>(
    [](const SourcePtr &source, const Token name, lexy::nullopt) {
      return symbol({name.data(), name.size()}, at(source, name.begin()));
    },
    [](const SourcePtr &source, const Token name, Expression blank) {
      const auto location = at(source, name.begin());
      return call("Pattern", location, {symbol({name.data(), name.size()}, location), std::move(blank)});
    }), lexy::parse_state, lexy::_1, lexy::_2);
};

struct Slot {
  static constexpr auto marker = dsl::not_followed_by(LEXY_LIT("##"), symbol_start / dsl::lit_c<'#'>)
    | dsl::not_followed_by(LEXY_LIT("#"), symbol_start / dsl::lit_c<'#'>);
  static constexpr auto rule = dsl::peek(marker) >> dsl::no_whitespace(dsl::capture(dsl::token(marker)) + dsl::opt(dsl::capture(dsl::digits<>)));
  static constexpr auto value = lexy::bind(lexy::callback<Expression>(
    [](const SourcePtr &source, const Token token, lexy::nullopt) {
      const auto location = at(source, token.begin());
      return call(token.size() == 1 ? "Slot" : "SlotSequence", location, {{Kind::integer, location, "1", {}}});
    },
    [](const SourcePtr &source, const Token token, const Token digits) {
      const auto location = at(source, token.begin());
      return call(token.size() == 1 ? "Slot" : "SlotSequence", location, {{Kind::integer, location, {digits.data(), digits.size()}, {}}});
    }), lexy::parse_state, lexy::_1, lexy::_2);
};

struct Compound;

struct Arguments {
  static constexpr auto brackets = dsl::brackets(dsl::not_followed_by(LEXY_LIT("["), LEXY_LIT("[")), LEXY_LIT("]"));
  static constexpr auto rule = brackets.opt_list(dsl::recurse<Compound>, dsl::sep(dsl::comma));
  static constexpr auto value = lexy::as_list<Expressions>;
};

struct ListElements {
  static constexpr auto rule = dsl::curly_bracketed.opt_list(dsl::recurse<Compound>, dsl::sep(dsl::comma));
  static constexpr auto value = lexy::as_list<Expressions>;
};

struct List {
  static constexpr auto rule = dsl::position(dsl::p<ListElements>);
  static constexpr auto value = lexy::bind(
    lexy::callback<Expression>([](const SourcePtr &source, const char *position, Expressions elements) {
      return call("List", at(source, position), std::move(elements));
    }), lexy::parse_state, lexy::_1, lexy::_2);
};

Expression application(Expression head, Expressions arguments) {
  const auto location = head.location;
  arguments.insert(arguments.begin(), std::move(head));
  return {Kind::call, location, {}, std::move(arguments)};
}

struct FunctionApplication {
  static constexpr auto rule = (dsl::p<Number> | dsl::p<String> | dsl::p<SymbolOrPattern> | dsl::p<Blank> | dsl::p<Slot> | dsl::p<List> |
                                dsl::parenthesized(dsl::recurse<Compound>)) + dsl::opt(dsl::p<Arguments>);
  static constexpr auto value = lexy::callback<Expression>(
    [](Expression head, lexy::nullopt) { return head; },
    application);
};

struct PartIndices {
  static constexpr auto brackets = dsl::brackets(LEXY_LIT("[["), LEXY_LIT("]]"));
  static constexpr auto rule = brackets.list(dsl::recurse<Compound>, dsl::sep(dsl::comma));
  static constexpr auto value = lexy::as_list<Expressions>;
};

struct Parts {
  static constexpr auto rule = dsl::list(dsl::p<PartIndices>);
  static constexpr auto value = lexy::as_list<std::vector<Expressions>>;
};

struct Application {
  static constexpr auto rule = dsl::p<FunctionApplication> + dsl::opt(dsl::p<Parts>);
  static constexpr auto value = lexy::callback<Expression>(
    [](Expression term, lexy::nullopt) { return term; },
    [](Expression term, std::vector<Expressions> parts) {
      const auto location = term.location;
      for (auto &indices : parts) {
        indices.insert(indices.begin(), std::move(term));
        term = call("Part", location, std::move(indices));
      }
      return term;
    });
};

struct PrefixApplication : lexy::expression_production {
  static constexpr auto atom = dsl::p<Application>;
  struct Operation : dsl::infix_op_right {
    static constexpr auto op = dsl::op(dsl::not_followed_by(LEXY_LIT("@"), dsl::lit_c<'@'>));
    using operand = dsl::atom;
  };
  using operation = Operation;
  static constexpr auto value = lexy::callback<Expression>(
    [](Expression term) { return term; },
    [](Expression head, lexy::op<Operation::op>, Expression term) { return application(std::move(head), {std::move(term)}); });
};

struct InfixArgument {
  using Item = std::pair<Expression, Expression>;
  static constexpr auto rule = LEXY_LIT("~") >> (dsl::p<SymbolOrPattern> + LEXY_LIT("~") + dsl::p<PrefixApplication>);
  static constexpr auto value = lexy::construct<Item>;
};

struct InfixApplication {
  using Items = std::vector<InfixArgument::Item>;
  static constexpr auto rule = dsl::p<PrefixApplication> + dsl::opt(dsl::list(dsl::p<InfixArgument>));
  static constexpr auto value = lexy::as_list<Items> >> lexy::callback<Expression>(
    [](Expression term, lexy::nullopt) { return term; },
    [](Expression term, Items rest) {
      for (auto &[head, right] : rest) term = application(std::move(head), {std::move(term), std::move(right)});
      return term;
    });
};

Expression binary(const std::string_view name, Expression left, Expression right) {
  const auto location = left.location;
  Expressions operands;
  operands.push_back(std::move(left));
  operands.push_back(std::move(right));
  return call(name, location, std::move(operands));
}

constexpr auto plus = dsl::not_followed_by(LEXY_LIT("+"), dsl::lit_c<'+'> / dsl::lit_c<'='>);
constexpr auto minus = dsl::not_followed_by(LEXY_LIT("-"), dsl::lit_c<'-'> / dsl::lit_c<'>'>);

struct ListApplication : lexy::expression_production {
  enum class Op { map, apply, apply_rows };
  static constexpr auto atom = dsl::p<InfixApplication>;
  struct Operation : dsl::infix_op_right {
    static constexpr auto op = dsl::op<Op::map>(LEXY_LIT("/@")) / dsl::op<Op::apply_rows>(LEXY_LIT("@@@")) /
      dsl::op<Op::apply>(dsl::not_followed_by(LEXY_LIT("@@"), dsl::lit_c<'@'>));
    using operand = dsl::atom;
  };
  using operation = Operation;
  static constexpr auto value = lexy::callback<Expression>(
    [](Expression term) { return term; },
    [](Expression left, const Op op, Expression right) {
      if (op == Op::map) return binary("Map", std::move(left), std::move(right));
      if (op == Op::apply) return binary("Apply", std::move(left), std::move(right));
      const auto location = left.location;
      return call("Apply", location, {std::move(left), std::move(right), call("List", location, {{Kind::integer, location, "1", {}}})});
    });
};

// A sign binds outside a power on its left, and can begin the exponent.
struct SignedPower {
  static constexpr auto rule =
    (dsl::position(minus) >> dsl::recurse<SignedPower>) |
    (plus >> (dsl::recurse<SignedPower> + dsl::nullopt)) |
    (dsl::else_ >> (dsl::p<ListApplication> + dsl::opt(LEXY_LIT("^") >> dsl::recurse<SignedPower>)));
  static constexpr auto value = lexy::callback<Expression>(
    [](Expression term, lexy::nullopt) { return term; },
    [](const char *, Expression term) {
      Expression minus_one{Kind::integer, term.location, "-1", {}};
      return binary("Times", std::move(minus_one), std::move(term));
    },
    [](Expression base, Expression exponent) { return binary("Power", std::move(base), std::move(exponent)); });
};

struct OrderedProduct : lexy::expression_production {
  enum class Op { dot, ordered };
  static constexpr auto atom = dsl::p<SignedPower>;
  struct NonCommutative : dsl::infix_op_left {
    static constexpr auto op = dsl::op<Op::ordered>(LEXY_LIT("**"));
    using operand = dsl::atom;
  };
  struct Dot : dsl::infix_op_left {
    static constexpr auto op = dsl::op<Op::dot>(LEXY_LIT("."));
    using operand = NonCommutative;
  };
  struct CenterDot : dsl::infix_op_left {
    static constexpr auto op = dsl::op<Op::ordered>(LEXY_LIT("\\[CenterDot]")) / dsl::op<Op::ordered>(LEXY_LIT("·"));
    using operand = Dot;
  };
  using operation = CenterDot;
  static constexpr auto value = lexy::callback<Expression>(
    [](Expression term) { return term; },
    [](Expression left, const Op op, Expression right) { return binary(op == Op::dot ? "Dot" : "nc", std::move(left), std::move(right)); });
};

struct Divide : lexy::expression_production {
  static constexpr auto atom = dsl::p<OrderedProduct>;
  struct Operation : dsl::infix_op_left {
    static constexpr auto op = dsl::op(dsl::not_followed_by(LEXY_LIT("/"), dsl::lit_c<';'> / dsl::lit_c<'.'> / dsl::lit_c<'/'>));
    using operand = dsl::atom;
  };
  using operation = Operation;
  static constexpr auto value = lexy::callback<Expression>(
    [](Expression term) { return term; },
    [](Expression left, lexy::op<Operation::op>, Expression right) {
      Expression minus_one{Kind::integer, right.location, "-1", {}};
      return binary("Times", std::move(left), binary("Power", std::move(right), std::move(minus_one)));
    });
};

struct Product {
  static constexpr auto juxtaposition = dsl::peek(symbol_start / number_start / dsl::lit_c<'('> / dsl::lit_c<'{'> / dsl::lit_c<'#'>);
  static constexpr auto times = dsl::not_followed_by(LEXY_LIT("*"), dsl::lit_c<'*'> / dsl::lit_c<'^'>);
  static constexpr auto rule = dsl::p<Divide> + dsl::opt(dsl::list((times >> dsl::p<Divide>) | (juxtaposition >> dsl::p<Divide>)));
  static constexpr auto value = lexy::as_list<Expressions> >> lexy::callback<Expression>(
    [](Expression first, lexy::nullopt) { return first; },
    [](Expression first, Expressions rest) {
      const auto location = first.location;
      rest.insert(rest.begin(), std::move(first));
      return call("Times", location, std::move(rest));
    });
};

struct Operators : lexy::expression_production {
  enum class Op {
    plus, minus, greater, less, ge, le, equal, unequal, same, unsame, logical_not, logical_and, logical_or, condition, rule, rule_delayed, replace_all, function,
    replace_repeated, postfix_application, set, add_to, delayed
  };
  static constexpr auto atom = dsl::p<Product>;
  struct Sum : dsl::infix_op_left {
    static constexpr auto op = dsl::op<Op::plus>(plus) / dsl::op<Op::minus>(minus);
    using operand = dsl::atom;
  };
  struct Compare : dsl::infix_op_single {
    static constexpr auto op = dsl::op<Op::greater>(LEXY_LIT(">")) / dsl::op<Op::less>(LEXY_LIT("<")) /
      dsl::op<Op::ge>(LEXY_LIT(">=")) / dsl::op<Op::le>(LEXY_LIT("<=")) / dsl::op<Op::equal>(LEXY_LIT("==")) /
      dsl::op<Op::unequal>(LEXY_LIT("!=")) / dsl::op<Op::same>(LEXY_LIT("===")) / dsl::op<Op::unsame>(LEXY_LIT("=!="));
    using operand = Sum;
  };
  struct Not : dsl::prefix_op {
    static constexpr auto op = dsl::op<Op::logical_not>(dsl::not_followed_by(LEXY_LIT("!"), LEXY_LIT("=")));
    using operand = Compare;
  };
  struct And : dsl::infix_op_left {
    static constexpr auto op = dsl::op<Op::logical_and>(LEXY_LIT("&&"));
    using operand = Not;
  };
  struct Or : dsl::infix_op_left {
    static constexpr auto op = dsl::op<Op::logical_or>(LEXY_LIT("||"));
    using operand = And;
  };
  struct Condition : dsl::infix_op_left {
    static constexpr auto op = dsl::op<Op::condition>(LEXY_LIT("/;"));
    using operand = Or;
  };
  struct Rule : dsl::infix_op_right {
    static constexpr auto op = dsl::op<Op::rule>(LEXY_LIT("->")) / dsl::op<Op::rule_delayed>(LEXY_LIT(":>"));
    using operand = Condition;
  };
  struct ReplaceAll : dsl::infix_op_left {
    static constexpr auto op = dsl::op<Op::replace_all>(LEXY_LIT("/.")) / dsl::op<Op::replace_repeated>(LEXY_LIT("//."));
    using operand = Rule;
  };
  struct Function : dsl::postfix_op {
    static constexpr auto op = dsl::op<Op::function>(dsl::not_followed_by(LEXY_LIT("&"), LEXY_LIT("&")));
    using operand = ReplaceAll;
  };
  struct PostfixApplication : dsl::infix_op_left {
    static constexpr auto op = dsl::op<Op::postfix_application>(dsl::not_followed_by(LEXY_LIT("//"), dsl::lit_c<'.'> / dsl::lit_c<'='>));
    using operand = Function;
  };
  struct Assignment : dsl::infix_op_right {
    static constexpr auto op = dsl::op<Op::delayed>(LEXY_LIT(":=")) / dsl::op<Op::add_to>(LEXY_LIT("+=")) /
      dsl::op<Op::set>(dsl::not_followed_by(LEXY_LIT("="), LEXY_LIT("=")));
    using operand = PostfixApplication;
  };
  using operation = Assignment;
  static constexpr auto value = lexy::callback<Expression>(
    [](Expression term) { return term; },
    [](Expression body, Op) {
      const auto location = body.location;
      return call("Function", location, {std::move(body)});
    },
    [](Op, Expression body) {
      const auto location = body.location;
      return call("Not", location, {std::move(body)});
    },
    [](Expression left, const Op op, Expression right) {
      switch (op) {
        case Op::minus: {
          Expression minus_one{Kind::integer, right.location, "-1", {}};
          return binary("Plus", std::move(left), binary("Times", std::move(minus_one), std::move(right)));
        }
        case Op::plus: return binary("Plus", std::move(left), std::move(right));
        case Op::greater: return binary("Greater", std::move(left), std::move(right));
        case Op::less: return binary("Less", std::move(left), std::move(right));
        case Op::ge: return binary("GreaterEqual", std::move(left), std::move(right));
        case Op::le: return binary("LessEqual", std::move(left), std::move(right));
        case Op::equal: return binary("Equal", std::move(left), std::move(right));
        case Op::unequal: return binary("Unequal", std::move(left), std::move(right));
        case Op::same: return binary("SameQ", std::move(left), std::move(right));
        case Op::unsame: return binary("UnsameQ", std::move(left), std::move(right));
        case Op::logical_and: return binary("And", std::move(left), std::move(right));
        case Op::logical_or: return binary("Or", std::move(left), std::move(right));
        case Op::condition: return binary("Condition", std::move(left), std::move(right));
        case Op::rule: return binary("Rule", std::move(left), std::move(right));
        case Op::rule_delayed: return binary("RuleDelayed", std::move(left), std::move(right));
        case Op::replace_all: return binary("ReplaceAll", std::move(left), std::move(right));
        case Op::replace_repeated: return binary("ReplaceRepeated", std::move(left), std::move(right));
        case Op::postfix_application: return application(std::move(right), {std::move(left)});
        case Op::logical_not:
        case Op::function: break;
        case Op::set: return binary("Set", std::move(left), std::move(right));
        case Op::add_to: return binary("AddTo", std::move(left), std::move(right));
        case Op::delayed: return binary("SetDelayed", std::move(left), std::move(right));
      }
      throw std::logic_error("Unknown expression operator");
    });
};

struct NullExpression {
  static constexpr auto rule = dsl::position;
  static constexpr auto value = lexy::bind(lexy::callback<Expression>([](const SourcePtr &source, const char *position) {
    return symbol("Null", at(source, position));
  }), lexy::parse_state, lexy::_1);
};

struct Compound {
  static constexpr auto terminator = dsl::peek(dsl::eof) | dsl::peek(dsl::lit_c<')'> / dsl::lit_c<','> / dsl::lit_c<']'> / dsl::lit_c<'}'>);
  static constexpr auto semicolon = dsl::not_followed_by(LEXY_LIT(";"), LEXY_LIT(";"));
  static constexpr auto rule =
    dsl::p<Operators> + dsl::opt(dsl::list(semicolon >> ((terminator >> dsl::p<NullExpression>) | (dsl::else_ >> dsl::p<Operators>))));
  static constexpr auto value = lexy::as_list<Expressions> >> lexy::callback<Expression>(
    [](Expression first, lexy::nullopt) { return first; },
    [](Expression first, Expressions rest) {
      const auto location = first.location;
      rest.insert(rest.begin(), std::move(first));
      return call("CompoundExpression", location, std::move(rest));
    });
};

struct File {
  static constexpr auto whitespace = dsl::ascii::space | comment;
  static constexpr auto rule = ((dsl::peek(dsl::eof) >> dsl::p<NullExpression>) | (dsl::else_ >> dsl::p<Compound>)) + dsl::eof;
  static constexpr auto value = lexy::forward<Expression>;
};

} // namespace

Expression parse(std::string source_name, std::string source_text) {
  const SourcePtr source = std::make_shared<Source>(Source{std::move(source_name), std::move(source_text)});
  const Input input(source->text.data(), source->text.size());
  auto parsed = lexy::parse<File>(input, source, lexy::callback<void>([&](const auto &, const auto &error) {
    at(source, error.position()).fail("Invalid or unsupported Wolfram syntax");
  }));
  return std::move(parsed).value();
}

} // namespace NRG::Initializer::Wolfram
