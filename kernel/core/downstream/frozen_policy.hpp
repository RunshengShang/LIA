#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <limits>
#include <locale>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>

namespace rawsynteny {

struct FrozenPolicyDistance {
    std::int64_t supported_sites = 0, supported_mismatches = 0;
    std::int64_t all_sites = 0, all_mismatches = 0;
};

struct FrozenPolicyInput {
    std::optional<std::int64_t> query_best_bp, target_best_bp;
    std::int64_t query_bp = 0, target_bp = 0;
    std::int64_t unsupported_rows = 0, one_axis_rows = 0, reciprocal_neighborhood_rows = 0;
    std::int64_t raw_matched_occurrences = 0, selected_paired_bp = 0, input_rows = 0;
    std::optional<FrozenPolicyDistance> distance;
    std::string mode = "one-to-one", tier = "auto";
};

struct FrozenPolicy {
    std::optional<double> query_endpoint_fraction, target_endpoint_fraction,
        observed_mismatch_fraction;
    double joint_endpoint_density = 0, neighborhood_agreement = 0;
    std::string upstream_search_mode, mode;
    double raw_occurrences_per_selected_column = 0;
    std::int64_t sampled_acgt_sites = 0, sampled_mismatches = 0;
    std::string sample_stratum = "unavailable";
    double sparse_weight = 0;
    int max_gap_bp = 100000;
    double mean_raw_paired_columns_per_row = 0;
    bool dense_close_matches = false;
    int skip_cost = 0, weak_floor_bp = 0, one_axis_floor_bp = 0, reciprocal_floor_bp = 0;
    std::array<int, 6> parameters{};
};

inline std::string frozen_search_tier(std::string_view value) {
    std::string lower(value);
    for (char& ch : lower)
        if ('A' <= ch && ch <= 'Z')
            ch = static_cast<char>(ch - 'A' + 'a');
    if (lower == "light" || lower == "lite")
        return "Lite";
    if (lower == "rapid" || lower == "medium")
        return "Medium";
    if (lower == "full" || lower == "high")
        return "High";
    if (lower == "max")
        return "Max";
    if (lower == "auto")
        return "auto";
    throw std::invalid_argument("expected Lite, Medium, High, Max or auto");
}

namespace frozen_policy_detail {

inline int round_half_even(double value) {
    if (!std::isfinite(value) || value < std::numeric_limits<int>::min() ||
        value > std::numeric_limits<int>::max()) {
        throw std::invalid_argument("Frozen policy rounding out of range");
    }
    const auto integer = static_cast<int>(std::floor(value));
    const double fraction = value - integer;
    return integer + int(fraction > 0.5 || (fraction == 0.5 && integer % 2 != 0));
}

// Force intermediate IEEE-754 rounding before the enclosing addition (prevent FMA contraction).
inline double product(double lhs, double rhs) {
    volatile double result = lhs * rhs;
    return result;
}

inline std::optional<double> endpoint_fraction(std::optional<std::int64_t> covered,
                                               std::int64_t length) {
    if (!covered)
        return std::nullopt;
    if (length <= 0 || *covered < 0 || *covered > length) {
        throw std::invalid_argument("Invalid raw endpoint coverage");
    }
    return static_cast<double>(*covered) / static_cast<double>(length);
}

inline void number_or_null(std::ostream& out, std::optional<double> value) {
    if (value)
        out << *value;
    else
        out << "null";
}

inline void quoted(std::ostream& out, std::string_view value) {
    constexpr char HEX[] = "0123456789abcdef";
    out << '"';
    for (unsigned char ch : value) {
        if (ch == '"' || ch == '\\')
            out << '\\' << char(ch);
        else if (ch < 0x20)
            out << "\\u00" << HEX[ch >> 4] << HEX[ch & 0x0f];
        else
            out << char(ch);
    }
    out << '"';
}

}  // namespace frozen_policy_detail

inline FrozenPolicy frozen_policy(const FrozenPolicyInput& input) {
    using frozen_policy_detail::endpoint_fraction;
    using frozen_policy_detail::product;
    using frozen_policy_detail::round_half_even;

    FrozenPolicy result;
    result.query_endpoint_fraction = endpoint_fraction(input.query_best_bp, input.query_bp);
    result.target_endpoint_fraction = endpoint_fraction(input.target_best_bp, input.target_bp);
    int axes = 0;
    double fractions = 1;
    for (auto coverage : {result.query_endpoint_fraction, result.target_endpoint_fraction}) {
        if (coverage) {
            fractions *= *coverage;
            ++axes;
        }
    }
    if (!axes)
        throw std::invalid_argument("Invalid raw endpoint coverage");
    result.joint_endpoint_density = std::pow(fractions, 1.0 / axes);

    const long double zero = input.unsupported_rows;
    const long double one = input.one_axis_rows;
    const long double two = input.reciprocal_neighborhood_rows;
    result.neighborhood_agreement =
        static_cast<double>((one + 2 * two) / (2 * std::max(1.0L, zero + one + two)));
    const double density = result.joint_endpoint_density;
    result.skip_cost = std::max(1, round_half_even(10 * density));
    const double uncovered = 1 - std::min(1.0, 4 * density);
    const double agreement_factor = 1 - result.neighborhood_agreement / 2;
    result.weak_floor_bp = round_half_even(32 + product(48 * uncovered, agreement_factor));

    if (input.distance) {
        const auto& sample = *input.distance;
        const bool supported = sample.supported_sites >= 256;
        result.sample_stratum = supported ? "supported" : "all";
        result.sampled_acgt_sites = supported ? sample.supported_sites : sample.all_sites;
        result.sampled_mismatches = supported ? sample.supported_mismatches : sample.all_mismatches;
        if (result.sampled_mismatches < 0 ||
            result.sampled_mismatches > result.sampled_acgt_sites) {
            throw std::invalid_argument("Invalid mismatch sample");
        }
        if (result.sampled_acgt_sites >= 32) {
            result.observed_mismatch_fraction = static_cast<double>(result.sampled_mismatches) /
                                                static_cast<double>(result.sampled_acgt_sites);
        }
    }
    result.raw_occurrences_per_selected_column =
        static_cast<double>(input.raw_matched_occurrences) /
        static_cast<double>(std::max<std::int64_t>(1, input.selected_paired_bp));
    result.sparse_weight =
        std::max(0.0, std::min(1.0, (4 - result.raw_occurrences_per_selected_column) / 3));
    if (input.distance) {
        const double distance_weight =
            result.observed_mismatch_fraction
                ? std::min(1.0, *result.observed_mismatch_fraction / 0.35)
                : 0.5;
        const double floor_discount = 0.15 + product(0.25, distance_weight);
        result.weak_floor_bp = round_half_even(result.weak_floor_bp *
                                               (1 - product(result.sparse_weight, floor_discount)));
        const double gap_discount = product(result.sparse_weight * 0.60, 1 - distance_weight);
        result.max_gap_bp = round_half_even(100000 * (1 - gap_discount));
    }
    result.mean_raw_paired_columns_per_row =
        static_cast<double>(input.raw_matched_occurrences) /
        static_cast<double>(std::max<std::int64_t>(1, input.input_rows));
    result.dense_close_matches =
        result.observed_mismatch_fraction && result.sampled_acgt_sites >= 256 &&
        *result.observed_mismatch_fraction <= 0.035 && density >= 0.15 &&
        result.mean_raw_paired_columns_per_row >= 256 && result.sample_stratum == "supported";
    if (result.dense_close_matches) {
        result.skip_cost = std::max(1, round_half_even(result.skip_cost / 3.0));
        result.weak_floor_bp = std::min(result.weak_floor_bp, 24);
    }

    result.mode = input.mode;
    result.upstream_search_mode = frozen_search_tier(input.tier);
    result.one_axis_floor_bp = (2 * result.weak_floor_bp + 1) / 3;
    result.reciprocal_floor_bp = (result.weak_floor_bp + 2) / 3;
    result.parameters = {1500, result.skip_cost, result.max_gap_bp, 96, result.weak_floor_bp, 180};
    return result;
}

inline std::string frozen_policy_json(const FrozenPolicy& policy) {
    using frozen_policy_detail::number_or_null;
    using frozen_policy_detail::quoted;
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10) << std::boolalpha;
    out << "{\"query_endpoint_fraction\":";
    number_or_null(out, policy.query_endpoint_fraction);
    out << ",\"target_endpoint_fraction\":";
    number_or_null(out, policy.target_endpoint_fraction);
    out << ",\"joint_endpoint_density\":" << policy.joint_endpoint_density
        << ",\"neighborhood_agreement\":" << policy.neighborhood_agreement
        << ",\"upstream_search_mode\":";
    quoted(out, policy.upstream_search_mode);
    out << ",\"mode\":";
    quoted(out, policy.mode);
    out << ",\"raw_occurrences_per_selected_column\":" << policy.raw_occurrences_per_selected_column
        << ",\"observed_mismatch_fraction\":";
    number_or_null(out, policy.observed_mismatch_fraction);
    out << ",\"sampled_acgt_sites\":" << policy.sampled_acgt_sites
        << ",\"sampled_mismatches\":" << policy.sampled_mismatches << ",\"sample_stratum\":";
    quoted(out, policy.sample_stratum);
    out << ",\"sparse_weight\":" << policy.sparse_weight << ",\"max_gap_bp\":" << policy.max_gap_bp
        << ",\"mean_raw_paired_columns_per_row\":" << policy.mean_raw_paired_columns_per_row
        << ",\"dense_close_matches\":" << policy.dense_close_matches
        << ",\"skip_cost\":" << policy.skip_cost << ",\"weak_floor_bp\":" << policy.weak_floor_bp
        << ",\"one_axis_floor_bp\":" << policy.one_axis_floor_bp
        << ",\"reciprocal_floor_bp\":" << policy.reciprocal_floor_bp << ",\"parameters\":[";
    for (std::size_t i = 0; i < policy.parameters.size(); ++i) {
        if (i)
            out << ',';
        out << policy.parameters[i];
    }
    out << "]}";
    return out.str();
}

inline std::string frozen_policy_json(const FrozenPolicyInput& input) {
    return frozen_policy_json(frozen_policy(input));
}

}  // namespace rawsynteny
