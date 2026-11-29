#pragma once

#include <array>
#include <chrono>
#include <cstdint>
#include <string_view>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include <gmpxx.h>
#include <nlohmann/json.hpp>

namespace mathphy {

using Json = nlohmann::json;
using Rational = mpq_class;
using Powers = std::array<unsigned, 4>;
using Point = std::vector<Rational>;
using Polynomial = std::map<Powers, Rational>;
using Field = std::vector<Polynomial>;

inline constexpr auto schema = "drnas-mathphy/1";
inline constexpr auto version = "0.1.0";
inline constexpr unsigned max_degree = 8;
inline constexpr unsigned max_search_degree = 4;

struct Timeout : std::runtime_error {
    Timeout() : std::runtime_error("MathPhy deadline exhausted") {}
};

class Budget {
public:
    explicit Budget(unsigned milliseconds);
    void check() const;
private:
    std::chrono::steady_clock::time_point deadline_;
};

enum class Operation { relation, conservation, discover_invariants, periodic_shear, weyl_product, weyl_powers, weyl_centralizer };
enum class Relation { eq, ne, le, lt, ge, gt };

struct FourierMode {
    std::array<int, 3> wavevector;
    std::string wave;
    Point amplitude;
};

struct Task {
    Operation operation{};
    Relation relation{};
    std::vector<std::string> variables;
    Polynomial left;
    Polynomial right;
    Field field;
    unsigned search_degree{};
    unsigned operator_order{};
    Rational viscosity;
    std::vector<FourierMode> modes;
};

void require(bool condition, const char* message);
void fields(const Json& object, std::initializer_list<std::string_view> keys);
unsigned bounded_integer(const Json& value, unsigned low, unsigned high);
Task parse_task(const Json& input);
Rational parse_rational(const Json& value);
Task parse_shear(const Json& input);
bool has_no_advection(const Task& task, const Budget& budget);
Json shear_claim(const Task& task, const Budget& budget);
Polynomial parse_polynomial(const Json& terms, std::size_t dimension, unsigned degree);
Point parse_point(const Json& coordinates, std::size_t dimension);
Json encode(const Polynomial& polynomial, std::size_t dimension);
Json encode(const Point& point);
unsigned degree(const Powers& powers);
void add_term(Polynomial& polynomial, const Powers& powers, const Rational& coefficient);
Polynomial difference(Polynomial left, const Polynomial& right);
Polynomial lie_derivative(const Polynomial& law, const Field& field, const Budget& budget);
Rational evaluate(const Polynomial& polynomial, const Point& point, const Budget& budget);
bool holds(Relation relation, const Rational& residual);
bool sign_certificate(Relation relation, const Polynomial& residual);
std::string sha256(std::string_view bytes);

struct WeylLimit : std::runtime_error {
    WeylLimit() : std::runtime_error("Weyl work or certificate limit") {}
};
Json weyl_search(const Task& task, std::string_view hash, const Budget& budget);
Json weyl_audit(const Task& task, std::string_view hash, const Json& certificate, const Budget& budget);

Json search(const Task& task, std::string_view hash, const Budget& budget, Json& attempts);
Json audit(const Task& task, std::string_view hash, const Json& certificate, const Budget& budget);

}  // namespace mathphy
