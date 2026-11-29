#include "exact.hpp"

#include <charconv>
#include <fstream>
#include <iostream>
#include <set>

namespace mathphy {
namespace {

constexpr unsigned max_bytes = 2'000'000;
constexpr unsigned max_ms = 600'000;
constexpr int max_depth = 32;

std::string read(const char* path) {
    std::ifstream input(path, std::ios::binary);
    require(input.is_open(), "Cannot open input file");
    std::string bytes(max_bytes + 1, '\0');
    input.read(bytes.data(), bytes.size());
    require(!input.bad() && input.gcount() <= max_bytes, "Input read failed or exceeds 2 MB");
    bytes.resize(input.gcount());
    require(bytes.find(char(0)) == std::string::npos, "NUL byte in JSON");
    return bytes;
}

Json strict_json(std::string_view bytes) {
    std::array<std::set<std::string>, max_depth + 2> keys;
    return Json::parse(bytes, [&](int depth, Json::parse_event_t event, Json& value) {
        require(0 <= depth && depth <= max_depth, "JSON nesting exceeds bounds");
        if (event == Json::parse_event_t::object_start) keys[depth + 1].clear();
        if (event == Json::parse_event_t::key) {
            require(keys[depth].insert(value.get<std::string>()).second, "Duplicate JSON key");
        }
        return true;
    });
}

unsigned milliseconds(std::string_view text) {
    unsigned value{};
    const auto end = text.data() + text.size();
    const auto [next, error] = std::from_chars(text.data(), end, value);
    require(error == std::errc{} && next == end && value >= 1 && value <= max_ms,
            "Budget must be an integer in 1..600000 milliseconds");
    return value;
}

Json capabilities() {
    return {{"version", version}, {"schema", schema}, {"language", "C++20"},
            {"operations", {"relation", "conservation", "discover_invariants", "periodic_shear", "weyl_product", "weyl_powers", "weyl_centralizer"}},
            {"relations", {"eq", "ne", "le", "lt", "ge", "gt"}},
            {"limits", {{"variables", 4}, {"input_degree", max_degree},
                        {"discovery_degree", max_search_degree}, {"weyl_order", 12}, {"weyl_centralizer_degree", 6}, {"milliseconds", max_ms}}}};
}

void emit(const Json& result) {
    std::cout << result.dump(2) << '\n';
}

}  // namespace
}  // namespace mathphy

int main(int argc, char** argv) {
    using namespace mathphy;
    if (argc == 2 && std::string_view(argv[1]) == "--capabilities") {
        emit(capabilities());
        return 0;
    }

    Json result{{"version", version}, {"schema", schema}, {"status", "UNKNOWN"},
                {"verified_claims", Json::array()}, {"attempts", Json::array()}};
    bool auditing = false;
    try {
        const bool solve = argc == 4 && std::string_view(argv[1]) == "solve";
        const bool propose = argc == 4 && std::string_view(argv[1]) == "propose";
        const bool verify = argc == 5 && std::string_view(argv[1]) == "verify";
        require(solve || propose || verify,
                "Usage: drnas-mathphy solve|propose INPUT MS | verify INPUT CERTIFICATE MS");
        const Budget budget(milliseconds(argv[argc - 1]));
        const auto bytes = read(argv[2]);
        const auto hash = sha256(bytes);
        result["request_sha256"] = hash;
        const auto task = parse_task(strict_json(bytes));
        budget.check();
        Json certificate;
        if (verify) {
            auditing = true;
            certificate = strict_json(read(argv[3]));
        } else {
            certificate = search(task, hash, budget, result["attempts"]);
        }
        if (!verify && certificate.is_null()) {
            budget.check();
            result["reason"] = "NO_SCOPED_PROOF";
        } else if (propose) {
            budget.check();
            result["certificate"] = std::move(certificate);
            result["status"] = "CANDIDATE";
        } else {
            auditing = true;
            auto claim = audit(task, hash, certificate, budget);
            result["verified_claims"].push_back(std::move(claim));
            result["certificate"] = std::move(certificate);
            result["status"] = "PASS";
        }
        emit(result);
        return 0;
    } catch (const WeylLimit&) {
        result["reason"] = "WEYL_WORK_LIMIT";
        emit(result);
        return 0;
    } catch (const Timeout&) {
        result["reason"] = "GLOBAL_TIMEOUT";
        emit(result);
        return 4;
    } catch (const std::exception& error) {
        result["reason"] = auditing ? "CERTIFICATE_REJECTED" : "ERROR";
        result["diagnostic"] = error.what();
        emit(result);
        return auditing ? 3 : 2;
    }
}
