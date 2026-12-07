#pragma once
#include <cstdlib>
#include <stdexcept>
#include <string_view>

namespace lia_search {
inline bool engineering = false, coverage = false;

inline void configure(std::string_view mode) {
    if (mode != "first-pass" && mode != "full")
        throw std::invalid_argument("Expected --search-mode first-pass or full");
    const bool first = mode == "first-pass";
    const char* value = first ? std::getenv("LIA_FIRSTPASS_TUNE") : nullptr;
    const std::string_view policy = value ? value : "control";
    if (policy != "both" && policy != "engine" && policy != "coverage" && policy != "control")
        throw std::invalid_argument("Invalid first-pass experiment");
    engineering = first && (policy == "both" || policy == "engine");
    coverage = first && (policy == "both" || policy == "coverage");
    if (setenv("LIA_DISABLE_BAND_SEARCH", first ? "1" : "0", 1) ||
        (first && (setenv("LIA_OBSERVED_PATHS", "2", 1) || setenv("LIA_EXACT_RECORDS", "1", 1))))
        throw std::runtime_error("Cannot configure search mode");
}
}  // namespace lia_search
