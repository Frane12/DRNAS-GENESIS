#include "exact.hpp"

#include <algorithm>
#include <numeric>
#include <set>

#include <openssl/evp.h>

namespace mathphy {

Budget::Budget(unsigned milliseconds)
    : deadline_(std::chrono::steady_clock::now() + std::chrono::milliseconds(milliseconds)) {}

void Budget::check() const {
    if (std::chrono::steady_clock::now() >= deadline_) throw Timeout();
}

void require(bool condition, const char* message) {
    if (!condition) throw std::invalid_argument(message);
}

void fields(const Json& object, std::initializer_list<std::string_view> keys) {
    require(object.is_object() && object.size() == keys.size(), "Unexpected object fields");
    for (const auto key : keys) require(object.contains(key), "Required field is missing");
}

unsigned bounded_integer(const Json& value, unsigned low, unsigned high) {
    require(value.is_number_integer(), "Expected a bounded integer");
    if (!value.is_number_unsigned()) require(value.get<std::int64_t>() >= 0, "Negative integer");
    const auto number = value.get<std::uint64_t>();
    require(low <= number && number <= high, "Integer exceeds bounds");
    return static_cast<unsigned>(number);
}

static bool decimal_integer(std::string_view text, bool signed_number) {
    if (signed_number && !text.empty() && text.front() == '-') text.remove_prefix(1);
    return !text.empty() && text.size() <= 128 &&
           std::ranges::all_of(text, [](char c) { return c >= '0' && c <= '9'; });
}

Rational parse_rational(const Json& value) {
    require(value.is_string(), "Rationals must be decimal strings such as -3/7");
    const auto& text = value.get_ref<const std::string&>();
    const auto slash = text.find('/');
    const std::string numerator = text.substr(0, slash);
    const std::string denominator = slash == std::string::npos ? "1" : text.substr(slash + 1);
    require(decimal_integer(numerator, true) && decimal_integer(denominator, false),
            "Invalid exact rational or more than 128 digits per component");
    const mpz_class divisor(denominator, 10);
    require(divisor != 0, "Zero denominator");
    Rational result(mpz_class(numerator, 10), divisor);
    result.canonicalize();
    return result;
}

unsigned degree(const Powers& powers) {
    return std::accumulate(powers.begin(), powers.end(), 0U);
}

void add_term(Polynomial& polynomial, const Powers& powers, const Rational& coefficient) {
    if (coefficient == 0) return;
    auto& total = polynomial[powers];
    total += coefficient;
    if (total == 0) polynomial.erase(powers);
}

Polynomial parse_polynomial(const Json& terms, std::size_t dimension, unsigned max_power) {
    require(terms.is_array() && terms.size() <= 256, "Expected at most 256 polynomial terms");
    Polynomial result;
    for (const auto& term : terms) {
        require(term.is_array() && term.size() == 2 && term[1].is_array() &&
                term[1].size() == dimension, "Expected [coefficient, exponents]");
        Powers powers{};
        for (std::size_t i = 0; i < dimension; ++i) {
            powers[i] = bounded_integer(term[1][i], 0, max_power);
        }
        require(degree(powers) <= max_power, "Polynomial total degree exceeds bounds");
        add_term(result, powers, parse_rational(term[0]));
    }
    return result;
}

Point parse_point(const Json& coordinates, std::size_t dimension) {
    require(coordinates.is_array() && coordinates.size() == dimension, "Wrong point dimension");
    Point result;
    for (const auto& coordinate : coordinates) result.push_back(parse_rational(coordinate));
    return result;
}

Json encode(const Polynomial& polynomial, std::size_t dimension) {
    auto result = Json::array();
    for (const auto& [powers, coefficient] : polynomial) {
        result.push_back({coefficient.get_str(), std::vector(powers.begin(), powers.begin() + dimension)});
    }
    return result;
}

Json encode(const Point& point) {
    auto result = Json::array();
    for (const auto& coordinate : point) result.push_back(coordinate.get_str());
    return result;
}

static bool letter(char c) {
    return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z');
}

Task parse_task(const Json& input) {
    require(input.at("kind") == "mathphy", "Expected a MathPhy task");
    const auto& op = input.at("op");
    if (op == "periodic_shear") return parse_shear(input);
    Task task;
    if (op == "weyl_centralizer") {
        fields(input, {"kind", "op", "hamiltonian", "max_degree"});
        task.operation = Operation::weyl_centralizer;
        task.left = parse_polynomial(input.at("hamiltonian"), 4, max_degree);
        task.search_degree = bounded_integer(input.at("max_degree"), 1, 6);
        return task;
    }
    if (op == "weyl_powers") {
        fields(input, {"kind", "op", "hamiltonian", "max_order"});
        task.operation = Operation::weyl_powers;
        task.left = parse_polynomial(input.at("hamiltonian"), 4, max_degree);
        task.operator_order = bounded_integer(input.at("max_order"), 1, 12);
        return task;
    }
    if (op == "weyl_product") {
        fields(input, {"kind", "op", "left", "right"});
        task.operation = Operation::weyl_product;
        task.left = parse_polynomial(input.at("left"), 4, max_degree);
        task.right = parse_polynomial(input.at("right"), 4, max_degree);
        return task;
    }
    if (op == "relation") {
        fields(input, {"kind", "op", "variables", "left", "right", "relation"});
        task.operation = Operation::relation;
        const std::map<std::string, Relation> relations{
            {"eq", Relation::eq}, {"ne", Relation::ne}, {"le", Relation::le},
            {"lt", Relation::lt}, {"ge", Relation::ge}, {"gt", Relation::gt}
        };
        const auto name = input.at("relation").get<std::string>();
        require(relations.contains(name), "Unknown relation");
        task.relation = relations.at(name);
    } else if (op == "conservation") {
        fields(input, {"kind", "op", "variables", "field", "law"});
        task.operation = Operation::conservation;
    } else {
        require(op == "discover_invariants", "Unknown MathPhy operation");
        fields(input, {"kind", "op", "variables", "field", "max_degree"});
        task.operation = Operation::discover_invariants;
        task.search_degree = bounded_integer(input.at("max_degree"), 1, max_search_degree);
    }
    const auto& variables = input.at("variables");
    require(variables.is_array() && !variables.empty() && variables.size() <= 4,
            "Expected one to four variable names");
    std::set<std::string> names;
    for (const auto& item : variables) {
        const auto& name = item.get_ref<const std::string&>();
        require(!name.empty() && name.size() <= 32 && letter(name.front()) &&
                std::ranges::all_of(name, [](char c) { return letter(c) || (c >= '0' && c <= '9') || c == '_'; }) &&
                names.insert(name).second, "Invalid or duplicate variable name");
        task.variables.push_back(name);
    }
    const auto size = variables.size();
    if (task.operation == Operation::relation) {
        task.left = parse_polynomial(input.at("left"), size, max_degree);
        task.right = parse_polynomial(input.at("right"), size, max_degree);
    } else {
        const auto& field = input.at("field");
        require(field.is_array() && field.size() == size, "Wrong vector field dimension");
        for (const auto& component : field) task.field.push_back(parse_polynomial(component, size, max_degree));
        if (task.operation == Operation::conservation) {
            task.left = parse_polynomial(input.at("law"), size, max_degree);
        }
    }
    return task;
}

Polynomial difference(Polynomial left, const Polynomial& right) {
    for (const auto& [powers, coefficient] : right) add_term(left, powers, -coefficient);
    return left;
}

Polynomial lie_derivative(const Polynomial& law, const Field& field, const Budget& budget) {
    Polynomial result;
    for (const auto& [powers, coefficient] : law) {
        budget.check();
        for (std::size_t i = 0; i < field.size(); ++i) {
            if (powers[i] == 0) continue;
            auto partial = powers;
            --partial[i];
            for (const auto& [other, factor] : field[i]) {
                auto product = partial;
                for (std::size_t j = 0; j < field.size(); ++j) product[j] += other[j];
                add_term(result, product, powers[i] * coefficient * factor);
            }
        }
    }
    return result;
}

Rational evaluate(const Polynomial& polynomial, const Point& point, const Budget& budget) {
    Rational result = 0;
    for (const auto& [powers, coefficient] : polynomial) {
        budget.check();
        Rational term = coefficient;
        for (std::size_t i = 0; i < point.size(); ++i) {
            for (unsigned j = 0; j < powers[i]; ++j) term *= point[i];
        }
        result += term;
    }
    return result;
}

bool holds(Relation relation, const Rational& residual) {
    switch (relation) {
        case Relation::eq: return residual == 0;
        case Relation::ne: return residual != 0;
        case Relation::le: return residual <= 0;
        case Relation::lt: return residual < 0;
        case Relation::ge: return residual >= 0;
        case Relation::gt: return residual > 0;
    }
    throw std::logic_error("Unreachable relation");
}

bool sign_certificate(Relation relation, const Polynomial& residual) {
    if (relation == Relation::eq) return residual.empty();
    const auto sign = [&](bool positive, bool strict) {
        for (const auto& [powers, coefficient] : residual) {
            if (std::ranges::any_of(powers, [](unsigned p) { return p % 2 != 0; }) ||
                (positive ? coefficient < 0 : coefficient > 0)) return false;
        }
        return !strict || residual.contains(Powers{});
    };
    switch (relation) {
        case Relation::ne: return sign(true, true) || sign(false, true);
        case Relation::le: return sign(false, false);
        case Relation::lt: return sign(false, true);
        case Relation::ge: return sign(true, false);
        case Relation::gt: return sign(true, true);
        case Relation::eq: break;
    }
    return false;
}

std::string sha256(std::string_view bytes) {
    unsigned char digest[EVP_MAX_MD_SIZE];
    unsigned size = 0;
    if (EVP_Digest(bytes.data(), bytes.size(), digest, &size, EVP_sha256(), nullptr) != 1) {
        throw std::runtime_error("SHA-256 failed");
    }
    static constexpr char hex[] = "0123456789abcdef";
    std::string result;
    for (unsigned i = 0; i < size; ++i) {
        result += hex[digest[i] >> 4];
        result += hex[digest[i] & 15];
    }
    return result;
}

}  // namespace mathphy
