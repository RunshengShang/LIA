#pragma once
#include "lite_refine.hpp"
#include <charconv>
#include <string_view>
#include <tuple>
namespace lite {
struct Interval {
    int64_t diagonal;
    int begin, end;
};
struct General {
    std::string_view score, q, t;
    int a, b, c, d;
    bool rev;
    Trace ops;
};
inline int number(std::string_view v) {
    int x = 0;
    auto p = std::from_chars(v.data(), v.data() + v.size(), x);
    if (p.ec != std::errc{} || p.ptr != v.data() + v.size())
        throw std::runtime_error("Invalid temporary coordinate");
    return x;
}
inline General parse(std::string_view line) {
    std::array<std::string_view, 9> field;
    for (int i = 0; i < 8; ++i) {
        size_t tab = line.find('\t');
        if (tab == line.npos)
            throw std::runtime_error("Invalid temporary GENERAL row");
        field[i] = line.substr(0, tab);
        line.remove_prefix(tab + 1);
    }
    if (field[4] != "+" && field[4] != "-")
        throw std::runtime_error("Invalid strand");
    General r{field[0],         field[1],         field[5],
              number(field[2]), number(field[3]), number(field[6]),
              number(field[7]), field[4] == "-",  {}};
    while (!line.empty()) {
        int n = 0;
        auto v = std::from_chars(line.data(), line.data() + line.size(), n);
        if (v.ec != std::errc{} || n <= 0 || v.ptr == line.data() + line.size())
            throw std::runtime_error("Invalid temporary CIGAR");
        char op = *v.ptr;
        if (op != 'm' && op != 'i' && op != 'd')
            throw std::runtime_error("Unexpected temporary CIGAR operation");
        r.ops.push_back({op, n});
        line.remove_prefix(size_t(v.ptr - line.data()) + 1);
    }
    return r;
}
template <class F> void paired(const General& r, F visit) {
    int x = r.rev ? r.b : r.a, y = r.c;
    for (auto s : r.ops) {
        if (s.op == 'm') {
            int64_t diag = r.rev ? int64_t(x) - 1 + y : int64_t(x) - y;
            // Use a disjoint range of keys for each orientation.
            diag = 2 * diag + int(r.rev);
            visit(Interval{diag, r.rev ? x - s.n : x, r.rev ? x : x + s.n});
        }
        if (s.op != 'd')
            x += r.rev ? -s.n : s.n;
        if (s.op != 'i')
            y += s.n;
    }
    if (x != (r.rev ? r.a : r.b) || y != r.d)
        throw std::runtime_error("Temporary CIGAR bounds disagree");
}
inline void transpose(General& r) {
    std::swap(r.q, r.t);
    std::swap(r.a, r.c);
    std::swap(r.b, r.d);
    if (r.rev)
        std::reverse(r.ops.begin(), r.ops.end());
    for (auto& op : r.ops) {
        if (op.op == 'i')
            op.op = 'd';
        else if (op.op == 'd')
            op.op = 'i';
    }
}
inline void join_pair(const fs::path& primary, const fs::path& reciprocal) {
    std::ifstream forward(primary), back(reciprocal);
    if (!forward || !back)
        throw std::runtime_error("Missing alignment pair");
    if (back.peek() == std::ifstream::traits_type::eof())
        return;
    vector<Interval> occupied;
    string line;
    while (std::getline(forward, line))
        paired(parse(line), [&](Interval p) { occupied.push_back(p); });
    if (forward.bad())
        throw std::runtime_error("Reading forward alignments failed");
    forward.close();
    auto less = [](Interval a, Interval b) {
        return std::tie(a.diagonal, a.begin) < std::tie(b.diagonal, b.begin);
    };
    std::sort(occupied.begin(), occupied.end(), less);
    size_t count = 0;
    for (auto p : occupied) {
        if (count && p.diagonal == occupied[count - 1].diagonal &&
            p.begin <= occupied[count - 1].end)
            occupied[count - 1].end = std::max(occupied[count - 1].end, p.end);
        else
            occupied[count++] = p;
    }
    occupied.resize(count);
    std::ofstream out(primary, std::ios::binary | std::ios::app);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    while (std::getline(back, line)) {
        auto r = parse(line);
        transpose(r);
        bool novel = false;
        paired(r, [&](Interval p) {
            if (novel)
                return;
            auto it = std::upper_bound(occupied.begin(), occupied.end(), p, less);
            if (it == occupied.begin()) {
                novel = true;
                return;
            }
            --it;
            novel = it->diagonal != p.diagonal || it->end < p.end;
        });
        if (!novel)
            continue;
        out << r.score << '\t' << r.q << '\t' << r.a << '\t' << r.b << (r.rev ? "\t-\t" : "\t+\t")
            << r.t << '\t' << r.c << '\t' << r.d << '\t';
        for (auto s : r.ops)
            out << s.n << s.op;
        out << '\n';
    }
    out.close();
    if (back.bad())
        throw std::runtime_error("Reading reciprocal alignments failed");
}
}  // namespace lite
