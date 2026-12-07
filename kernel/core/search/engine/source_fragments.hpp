#pragma once
#include <algorithm>
#include <charconv>
#include <cstdint>
#include <map>
#include <stdexcept>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

namespace lia_fragments {
// Both axes increase in the internal traversal. The omitted reverse-target
// length is constant across a chromosome pair and cancels in all comparisons.
using Box = std::tuple<bool, int64_t, int64_t, int64_t, int64_t>;
template <class P> Box box(const P& p) {
    return {p.reverse, p.qs, p.qe, p.reverse ? -int64_t(p.te) : p.ts,
            p.reverse ? -int64_t(p.ts) : p.te};
}
struct Cursor {
    std::string_view cigar;
    char op = 0;
    int left = 0;
    explicit Cursor(std::string_view c) : cigar(c) {
        advance();
    }
    void advance() {
        if (cigar.empty()) {
            op = 0;
            left = 0;
            return;
        }
        auto r = std::from_chars(cigar.data(), cigar.data() + cigar.size(), left);
        if (r.ec != std::errc{} || r.ptr == cigar.data() + cigar.size() || left <= 0)
            throw std::runtime_error("Invalid source fragment");
        op = *r.ptr;
        if (op == 'X' || op == '=')
            op = 'M';
        if (op != 'M' && op != 'I' && op != 'D')
            throw std::runtime_error("Unknown source CIGAR");
        cigar.remove_prefix(size_t(r.ptr - cigar.data() + 1));
    }
    void take(int n) {
        left -= n;
        if (!left)
            advance();
    }
};
template <class P, class Q> bool subpath(const P& a, const Q& b) {
    auto [ra, ax, ae, ay, az] = box(a);
    auto [rb, bx, be, by, bz] = box(b);
    if (ra != rb || ax > bx || ay > by || ae < be || az < bz ||
        (ax == bx && ae == be && ay == by && az == bz))
        return false;
    Cursor parent(a.cigar), child(b.cigar);
    while (ax != bx || ay != by) {
        if (!parent.op || ax > bx || ay > by)
            return false;
        int64_t n = parent.left;
        if (parent.op != 'D')
            n = std::min(n, bx - ax);
        if (parent.op != 'I')
            n = std::min(n, by - ay);
        if (!n)
            return false;
        if (parent.op != 'D')
            ax += n;
        if (parent.op != 'I')
            ay += n;
        parent.take(int(n));
    }
    while (child.op) {
        if (parent.op != child.op)
            return false;
        int n = std::min(parent.left, child.left);
        parent.take(n);
        child.take(n);
    }
    return true;
}
class Certificates {
    std::map<Box, std::vector<Box>> parents;

  public:
    template <class P> void note(const P& child, const P& parent) {
        auto& v = parents[box(child)];
        const auto key = box(parent);
        if (std::find(v.begin(), v.end(), key) == v.end())
            v.push_back(key);
    }
    template <class Paths> size_t resolve(Paths& paths) {
        if (parents.empty())
            return 0;
        std::map<Box, std::vector<size_t>> survivors;
        for (const auto& entry : parents)
            for (const auto& b : entry.second)
                survivors.try_emplace(b);
        for (size_t i = 0; i < paths.size(); ++i) {
            auto found = survivors.find(box(paths[i]));
            if (found != survivors.end())
                found->second.push_back(i);
        }
        std::vector<bool> suppressed(paths.size());
        for (size_t i = 0; i < paths.size(); ++i) {
            auto child = parents.find(box(paths[i]));
            if (child == parents.end())
                continue;
            for (const auto& b : child->second) {
                for (auto j : survivors.at(b))
                    if (subpath(paths[j], paths[i])) {
                        suppressed[i] = true;
                        break;
                    }
                if (suppressed[i])
                    break;
            }
        }
        size_t kept = 0, original = paths.size();
        for (size_t i = 0; i < original; ++i)
            if (!suppressed[i]) {
                if (i != kept)
                    paths[kept] = std::move(paths[i]);
                ++kept;
            }
        paths.resize(kept);
        parents.clear();
        return original - kept;
    }
};
}  // namespace lia_fragments
