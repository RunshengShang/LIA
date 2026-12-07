#pragma once
#include <algorithm>
#include <charconv>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

namespace lia_sequence_ids {
inline std::string alias(char axis, size_t ordinal) {
    if (!ordinal)
        throw std::invalid_argument("Sequence ordinals start at one");
    constexpr char alphabet[] = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz";
    std::string s;
    size_t n = ordinal - 1;
    do {
        s.push_back(alphabet[n % 62]);
        n /= 62;
    } while (n);
    s.push_back(axis);
    std::reverse(s.begin(), s.end());
    return s;
}
inline std::pair<std::string, std::string> pair(std::string_view name) {
    const auto split = name.find("_t"), dot = name.find('.');
    if (name.empty() || name.front() != 'q' || split == name.npos || dot == name.npos ||
        dot <= split + 2)
        throw std::invalid_argument("Missing batch sequence ordinals in output filename");
    auto number = [](std::string_view s) {
        size_t n = 0;
        auto p = std::from_chars(s.data(), s.data() + s.size(), n);
        if (s.empty() || s.front() == '0' || p.ec != std::errc{} || p.ptr != s.data() + s.size() ||
            n == 0)
            throw std::invalid_argument("Invalid sequence ordinal");
        return n;
    };
    return {alias('q', number(name.substr(1, split - 1))),
            alias('t', number(name.substr(split + 2, dot - split - 2)))};
}
}  // namespace lia_sequence_ids
