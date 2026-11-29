#include "exact.hpp"

#include <algorithm>
#include <set>

namespace mathphy {
namespace {

Json scope(const Task& task) {
    const bool relation = task.operation == Operation::relation;
    return {{"variables", task.variables},
            {"domain", "R^" + std::to_string(task.variables.size())},
            {"coefficients", "Q"},
            {"quantifier", relation ? "all_real_points" : "all_local_solutions_while_defined"},
            {"assumptions", relation ? Json::array()
                                     : Json::array({"autonomous polynomial vector field"})}};
}

const char* relation_name(Relation relation) {
    static constexpr std::array names{"eq", "ne", "le", "lt", "ge", "gt"};
    return names.at(static_cast<std::size_t>(relation));
}

// Check the differential condition at the witness without expanding the Lie
// derivative used by the search.
Rational derivative_at(const Task& task, const Point& point, const Budget& budget) {
    Rational result = 0;
    for (std::size_t axis = 0; axis < task.field.size(); ++axis) {
        Polynomial partial;
        for (const auto& [powers, coefficient] : task.left) {
            if (powers[axis] == 0) continue;
            auto reduced = powers;
            --reduced[axis];
            add_term(partial, reduced, coefficient * powers[axis]);
        }
        result += evaluate(partial, point, budget) * evaluate(task.field[axis], point, budget);
    }
    return result;
}

}  // namespace

Json audit(const Task& task, std::string_view hash, const Json& certificate, const Budget& budget) {
    budget.check();
    require(certificate.at("schema") == schema && certificate.at("request_sha256") == hash,
            "Certificate schema or request hash mismatch");
    if (task.operation == Operation::weyl_powers || task.operation == Operation::weyl_product || task.operation == Operation::weyl_centralizer)
        return weyl_audit(task, hash, certificate, budget);
    const auto& rule = certificate.at("rule");
    if (task.operation == Operation::periodic_shear) {
        fields(certificate, {"schema", "request_sha256", "rule"});
        require(rule == "periodic_shear_heat_flow", "Invalid rule for periodic shear");
        auto claim = shear_claim(task, budget);
        claim.update(Json{{"request_sha256", hash}, {"rule", rule}});
        budget.check();
        return claim;
    }
    const auto dimension = task.variables.size();
    Json claim{{"request_sha256", hash}, {"scope", scope(task)}, {"rule", rule}};
    if (task.operation == Operation::discover_invariants) {
        fields(certificate, {"schema", "request_sha256", "rule", "laws"});
        require(rule == "conservation_laws", "Invalid rule for invariant discovery");
        const auto& laws = certificate.at("laws");
        require(laws.is_array() && !laws.empty() && laws.size() <= 69, "Invalid list of laws");
        auto verified = Json::array();
        std::set<Polynomial> unique;
        for (const auto& encoded_law : laws) {
            const auto law = parse_polynomial(encoded_law, dimension, task.search_degree);
            require(std::ranges::any_of(law, [](const auto& term) { return degree(term.first) != 0; }) &&
                    unique.insert(law).second && lie_derivative(law, task.field, budget).empty(),
                    "Expected a distinct nonconstant law with zero Lie derivative");
            verified.push_back(encode(law, dimension));
        }
        claim.update(Json{{"claim", "POLYNOMIAL_CONSERVATION_LAWS"}, {"laws", verified},
                          {"requested_max_degree", task.search_degree},
                          {"identity", "sum_i (partial_i H) * F_i = 0"}});
    } else if (rule == "rational_counterexample") {
        fields(certificate, {"schema", "request_sha256", "rule", "point"});
        const auto point = parse_point(certificate.at("point"), dimension);
        const bool relation = task.operation == Operation::relation;
        if (relation) {
            const auto left = evaluate(task.left, point, budget);
            const auto right = evaluate(task.right, point, budget);
            require(!holds(task.relation, left - right), "Point satisfies the relation");
            claim.update(Json{{"claim", "POLYNOMIAL_RELATION_REFUTED"}, {"relation", relation_name(task.relation)},
                              {"left_value", left.get_str()}, {"right_value", right.get_str()}});
        } else {
            const auto derivative = derivative_at(task, point, budget);
            require(derivative != 0, "Derivative vanishes at this point");
            claim.update(Json{{"claim", "POLYNOMIAL_CONSERVATION_REFUTED"},
                              {"lie_derivative_at_point", derivative.get_str()}});
        }
        claim["point"] = encode(point);
        claim["scope"]["quantifier"] = relation ? "exists_real_point" : "exists_local_solution";
    } else {
        fields(certificate, {"schema", "request_sha256", "rule"});
        if (task.operation == Operation::relation) {
            require(rule == "polynomial_sign", "Invalid rule for a relation");
            const auto residual = difference(task.left, task.right);
            require(sign_certificate(task.relation, residual), "Relation fails the exact sign rule");
            claim.update(Json{{"claim", "POLYNOMIAL_RELATION"}, {"relation", relation_name(task.relation)},
                              {"left_minus_right", encode(residual, dimension)}});
        } else {
            require(rule == "zero_lie_derivative" && lie_derivative(task.left, task.field, budget).empty(),
                    "Law fails the zero Lie derivative rule");
            claim.update(Json{{"claim", "POLYNOMIAL_CONSERVATION_LAW"}, {"law", encode(task.left, dimension)},
                              {"identity", "sum_i (partial_i H) * F_i = 0"}});
        }
    }
    budget.check();
    return claim;
}

}  // namespace mathphy
