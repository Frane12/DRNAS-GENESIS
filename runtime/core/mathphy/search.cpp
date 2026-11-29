#include "exact.hpp"

#include <algorithm>

namespace mathphy {
namespace {

int sample(unsigned index) {
    const auto magnitude = static_cast<int>((index + 1) / 2);
    return index % 2 ? magnitude : -magnitude;
}

// A nonzero univariate polynomial has at most its degree many roots.
// Apply this fact one coordinate at a time to keep the specialization nonzero.
Point nonzero_point(Polynomial residual, std::size_t dimension, const Budget& budget) {
    Point point;
    for (std::size_t coordinate = 0; coordinate < dimension; ++coordinate) {
        unsigned max_power = 0;
        for (const auto& [powers, coefficient] : residual) {
            max_power = std::max(max_power, powers[coordinate]);
        }
        bool found = false;
        for (unsigned i = 0; i <= max_power; ++i) {
            budget.check();
            const int value = sample(i);
            Polynomial specialized;
            for (const auto& [powers, coefficient] : residual) {
                auto remaining = powers;
                remaining[coordinate] = 0;
                Rational term = coefficient;
                for (unsigned j = 0; j < powers[coordinate]; ++j) term *= value;
                add_term(specialized, remaining, term);
            }
            if (specialized.empty()) continue;
            point.emplace_back(value);
            residual = std::move(specialized);
            found = true;
            break;
        }
        if (!found) throw std::logic_error("Nonzero specialization was lost");
    }
    return point;
}

Point sampled_counterexample(Relation relation, const Polynomial& residual,
                            std::size_t dimension, const Budget& budget) {
    constexpr unsigned samples_per_coordinate = 5;
    Point point(dimension);
    const auto visit = [&](const auto& self, std::size_t coordinate) -> bool {
        budget.check();
        if (coordinate == dimension) return !holds(relation, evaluate(residual, point, budget));
        for (unsigned i = 0; i < samples_per_coordinate; ++i) {
            point[coordinate] = sample(i);
            if (self(self, coordinate + 1)) return true;
        }
        return false;
    };
    return visit(visit, 0) ? point : Point{};
}

std::vector<Powers> monomials(std::size_t dimension, unsigned bound) {
    std::vector<Powers> result;
    Powers powers{};
    const auto visit = [&](const auto& self, std::size_t axis, unsigned remaining) -> void {
        if (axis == dimension) {
            if (degree(powers) != 0) result.push_back(powers);
            return;
        }
        for (unsigned power = 0; power <= remaining; ++power) {
            powers[axis] = power;
            self(self, axis + 1, remaining - power);
        }
    };
    visit(visit, 0, bound);
    return result;
}

using Row = std::vector<Rational>;

std::vector<Polynomial> invariant_candidates(const Field& field, unsigned bound, const Budget& budget) {
    const auto basis = monomials(field.size(), bound);
    std::map<Powers, Row> coefficient_rows;
    for (std::size_t column = 0; column < basis.size(); ++column) {
        for (const auto& [powers, coefficient] : lie_derivative({{basis[column], 1}}, field, budget)) {
            auto row = coefficient_rows.try_emplace(powers, basis.size()).first;
            row->second[column] = coefficient;
        }
    }
    std::vector<Row> matrix;
    for (auto& [powers, row] : coefficient_rows) matrix.push_back(std::move(row));

    std::vector<std::size_t> pivots;
    std::vector<bool> is_pivot(basis.size());
    for (std::size_t column = 0; column < basis.size(); ++column) {
        budget.check();
        const auto first = matrix.begin() + pivots.size();
        const auto row = std::find_if(first, matrix.end(), [column](const Row& r) { return r[column] != 0; });
        if (row == matrix.end()) continue;
        std::iter_swap(first, row);
        const Rational divisor = (*first)[column];
        for (auto& value : *first) value /= divisor;
        for (auto current = matrix.begin(); current != matrix.end(); ++current) {
            budget.check();
            if (current == first || (*current)[column] == 0) continue;
            const Rational factor = (*current)[column];
            for (std::size_t i = column; i < basis.size(); ++i) (*current)[i] -= factor * (*first)[i];
        }
        pivots.push_back(column);
        is_pivot[column] = true;
    }

    std::vector<Polynomial> candidates;
    for (std::size_t free = 0; free < basis.size(); ++free) {
        budget.check();
        if (is_pivot[free]) continue;
        Polynomial law{{basis[free], 1}};
        for (std::size_t row = 0; row < pivots.size(); ++row) {
            add_term(law, basis[pivots[row]], -matrix[row][free]);
        }
        candidates.push_back(std::move(law));
    }
    return candidates;
}

bool encodable(const Polynomial& polynomial) {
    return std::ranges::all_of(polynomial, [](const auto& term) {
        const auto& value = term.second;
        const auto numerator = value.get_num().get_str();
        return numerator.size() - (numerator.front() == '-') <= 128 &&
               value.get_den().get_str().size() <= 128;
    });
}

}  // namespace

Json search(const Task& task, std::string_view hash, const Budget& budget, Json& attempts) {
    if (task.operation == Operation::weyl_powers || task.operation == Operation::weyl_product || task.operation == Operation::weyl_centralizer) {
        attempts.push_back({{"method", "exact_weyl_differential_expansion"}});
        return weyl_search(task, hash, budget);
    }
    Json certificate = {{"schema", schema}, {"request_sha256", hash}};
    if (task.operation == Operation::periodic_shear) {
        attempts.push_back({{"method", "fourier_advection_cancellation"}});
        if (!has_no_advection(task, budget)) return nullptr;
        certificate["rule"] = "periodic_shear_heat_flow";
        return certificate;
    }
    const auto dimension = task.variables.size();
    if (task.operation == Operation::discover_invariants) {
        for (unsigned bound = 1; bound <= task.search_degree; ++bound) {
            attempts.push_back({{"method", "lie_derivative_kernel"}, {"degree", bound}});
            const auto candidates = invariant_candidates(task.field, bound, budget);
            auto laws = Json::array();
            for (const auto& law : candidates) {
                if (encodable(law)) laws.push_back(encode(law, dimension));
            }
            attempts.back()["candidates"] = candidates.size();
            attempts.back()["encodable"] = laws.size();
            if (!laws.empty()) {
                certificate.update(Json{{"rule", "conservation_laws"}, {"laws", std::move(laws)}});
                return certificate;
            }
        }
        return nullptr;
    }

    const bool conservation = task.operation == Operation::conservation;
    const auto relation = conservation ? Relation::eq : task.relation;
    const auto residual = conservation ? lie_derivative(task.left, task.field, budget)
                                       : difference(task.left, task.right);
    attempts.push_back({{"method", conservation ? "lie_derivative" : "polynomial_normal_form"}});
    if (sign_certificate(relation, residual)) {
        certificate["rule"] = conservation ? "zero_lie_derivative" : "polynomial_sign";
        return certificate;
    }
    attempts.push_back({{"method", relation == Relation::eq ? "exact_specialization" : "rational_point_search"}});
    const auto point = relation == Relation::eq ? nonzero_point(residual, dimension, budget)
                                               : sampled_counterexample(relation, residual, dimension, budget);
    if (point.empty()) return nullptr;
    certificate.update(Json{{"rule", "rational_counterexample"}, {"point", encode(point)}});
    return certificate;
}

}  // namespace mathphy
