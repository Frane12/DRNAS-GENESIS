#include "exact.hpp"

#include <algorithm>
#include <numeric>

namespace mathphy {
namespace {

int wave_component(const Json& value) {
    constexpr int maximum = 8192;
    if (value.is_number_unsigned()) return static_cast<int>(bounded_integer(value, 0, maximum));
    require(value.is_number_integer(), "Fourier wavevector must have integer components");
    const auto component = value.get<std::int64_t>();
    require(-maximum <= component && component <= maximum, "Fourier wavevector is out of bounds");
    return static_cast<int>(component);
}

}  // namespace

Task parse_shear(const Json& input) {
    fields(input, {"kind", "op", "viscosity", "modes"});
    Task task;
    task.operation = Operation::periodic_shear;
    task.viscosity = parse_rational(input.at("viscosity"));
    require(task.viscosity > 0, "Viscosity must be strictly positive");
    const auto& modes = input.at("modes");
    require(modes.is_array() && modes.size() <= 32, "Expected at most 32 Fourier modes");
    for (const auto& item : modes) {
        fields(item, {"k", "wave", "amplitude"});
        const auto& wave = item.at("wave");
        require(wave == "sin" || wave == "cos", "Expected a real sine or cosine");
        const auto& vector = item.at("k");
        require(vector.is_array() && vector.size() == 3, "Fourier wavevector must have dimension 3");
        const std::array k{wave_component(vector[0]), wave_component(vector[1]), wave_component(vector[2])};
        require(k != std::array<int, 3>{}, "Zero wavevector is outside the shear module");
        task.modes.push_back({k, wave.get<std::string>(), parse_point(item.at("amplitude"), 3)});
    }
    return task;
}

bool has_no_advection(const Task& task, const Budget& budget) {
    for (const auto& outer : task.modes) {
        for (const auto& inner : task.modes) {
            budget.check();
            if (std::ranges::all_of(inner.amplitude, [](const Rational& value) { return value == 0; })) continue;
            Rational dot = 0;
            for (std::size_t axis = 0; axis < 3; ++axis) {
                dot += outer.amplitude[axis] * inner.wavevector[axis];
            }
            if (dot != 0) return false;
        }
    }
    return true;
}

Json shear_claim(const Task& task, const Budget& budget) {
    require(has_no_advection(task, budget), "Some Fourier amplitude couples to a wavevector");
    auto modes = Json::array();
    for (const auto& mode : task.modes) {
        budget.check();
        const auto norm2 = std::inner_product(mode.wavevector.begin(), mode.wavevector.end(),
                                              mode.wavevector.begin(), 0);
        const Rational decay = task.viscosity * norm2;
        modes.push_back({{"k", mode.wavevector}, {"wave", mode.wave},
                         {"amplitude", encode(mode.amplitude)}, {"decay_rate", decay.get_str()}});
    }
    return {{"claim", "EXACT_PERIODIC_SHEAR_SOLUTION"}, {"modes", modes},
            {"viscosity", task.viscosity.get_str()},
            {"solution", "u(t,x) = sum_j A_j * exp(-decay_rate_j * t) * wave_j(k_j dot x)"},
            {"identities", {"div(u) = 0", "(u dot grad)u = 0", "partial_t u = viscosity * laplacian(u)"}},
            {"scope", {{"domain", "(R / 2piZ)^3"}, {"time", "t >= 0"},
                       {"initial_data", "submitted real finite Fourier sum"},
                       {"assumptions", {"constant positive viscosity", "zero forcing", "constant pressure"}}}}};
}

}  // namespace mathphy
