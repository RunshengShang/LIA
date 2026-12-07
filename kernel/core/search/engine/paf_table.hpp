#pragma once
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <unordered_set>
namespace lia_paf_table {
inline std::string_view as_general(std::string_view line, std::string_view q, std::string_view t,
                                   std::string_view outq, std::string_view outt, std::string& out) {
    std::array<std::string_view, 12> f;
    auto pop = [&] {
        auto i = line.find('\t');
        auto v = line.substr(0, i);
        line = i == line.npos ? std::string_view{} : line.substr(i + 1);
        return v;
    };
    for (auto& field : f) {
        field = pop();
        if (field.empty())
            throw std::runtime_error("Incomplete PAF row");
    }
    if (f[0] != q || f[5] != t || (f[4] != "+" && f[4] != "-"))
        throw std::runtime_error("PAF differs from pair manifest");
    std::string_view score, cigar;
    while (!line.empty()) {
        auto tag = pop();
        if (tag.substr(0, 5) == "AS:i:")
            score = tag.substr(5);
        if (tag.substr(0, 5) == "cg:Z:")
            cigar = tag.substr(5);
    }
    if (score.empty() || cigar.empty())
        throw std::runtime_error("LIA PAF requires AS and cg");
    out.clear();
    for (auto field : {score, outq, f[2], f[3], f[4], outt, f[7], f[8]}) {
        out += field;
        out += '\t';
    }
    for (char c : cigar) {
        if (c == 'M' || c == 'I' || c == 'D')
            c = char(c - 'A' + 'a');
        else if (c < '0' || c > '9')
            throw std::runtime_error("Unknown native PAF CIGAR operation");
        out += c;
    }
    return out;
}
// Only fill rows need a lookup table. Large fills use the bounded external
// merge path in the workflow driver.
inline int run(int argc, char** argv) {
    if (argc != 7)
        throw std::invalid_argument(
            "Expected original and output axis IDs and optional fill filename");
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    std::cout.exceptions(std::ios::failbit | std::ios::badbit);
    std::string line, row;
    std::unordered_set<std::string> extra;
    uint64_t backbone_rows = 0, fill_rows = 0, duplicate_fill_rows = 0, overlap_rows = 0,
             added_rows = 0, added_bytes = 0;
    auto format = [&] { as_general(line, argv[2], argv[3], argv[4], argv[5], row); };
    std::ifstream fill;
    if (std::string_view(argv[6]) != "-") {
        fill.open(argv[6]);
        if (!fill)
            throw std::runtime_error("Missing gap fill result");
        while (std::getline(fill, line)) {
            format();
            ++fill_rows;
            if (!extra.insert(row).second)
                ++duplicate_fill_rows;
        }
        if (fill.bad())
            throw std::runtime_error("Cannot read gap fill result");
    }
    while (std::getline(std::cin, line)) {
        format();
        ++backbone_rows;
        if (!extra.empty() && extra.erase(row))
            ++overlap_rows;
        std::cout << row << '\n';
    }
    if (std::cin.bad())
        throw std::runtime_error("Cannot read first-pass PAF");
    if (!extra.empty()) {
        fill.clear();
        fill.seekg(0);
        while (std::getline(fill, line)) {
            format();
            if (extra.erase(row)) {
                std::cout << row << '\n';
                ++added_rows;
                added_bytes += row.size() + 1;
            }
        }
        if (fill.bad() || !extra.empty())
            throw std::runtime_error("Incomplete gap fill merge");
    }
    std::cout.flush();
    if (std::getenv("LIA_PAF_TABLE_STATS"))
        std::cerr << "paf_table " << backbone_rows << ' ' << fill_rows << ' ' << duplicate_fill_rows
                  << ' ' << overlap_rows << ' ' << added_rows << ' ' << added_bytes << '\n';
    return 0;
}
}  // namespace lia_paf_table
