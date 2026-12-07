#pragma once
#include <engine/source_fragments.hpp>
#include <numeric>
#include <unordered_map>

namespace lia_catalog {
using i64 = int64_t;
struct Gap {
    i64 x, y;
    int n;
    char op;
    bool rev;
    bool operator==(const Gap& b) const {
        return std::tie(x, y, n, op, rev) == std::tie(b.x, b.y, b.n, b.op, b.rev);
    }
};
struct Hash {
    size_t operator()(const Gap& a) const {
        uint64_t h = uint64_t(a.x) * 0x9e3779b97f4a7c15ULL ^ uint64_t(a.y) * 0xbf58476d1ce4e5b9ULL;
        h ^= uint64_t(a.n) * 0x94d049bb133111ebULL + 2 * unsigned(a.op) + a.rev;
        return h ^ (h >> 32);
    }
};
template <class P, class F> void runs(const P& p, F visit) {
    auto [r, x, e, y, z] = lia_fragments::box(p);
    lia_fragments::Cursor iter(p.cigar);
    while (iter.op) {
        char op = iter.op;
        int n = iter.left;
        iter.advance();
        while (iter.op == op) {
            n += iter.left;
            iter.advance();
        }
        visit(x, y, n, op);
        if (op != 'D')
            x += n;
        if (op != 'I')
            y += n;
    }
    if (e != x || z != y)
        throw std::runtime_error("Invalid path in recovery catalogue");
}
template <class P, class Q> bool same(const P& a, const Q& b) {
    if (lia_fragments::box(a) != lia_fragments::box(b))
        return false;
    lia_fragments::Cursor l(a.cigar), r(b.cigar);
    while (l.op && l.op == r.op) {
        int n = std::min(l.left, r.left);
        l.take(n);
        r.take(n);
    }
    return !l.op && !r.op;
}
struct Span {
    i64 d, lo, hi;
    size_t id;
    bool rev;
    auto track() const {
        return std::tie(rev, d);
    }
};
inline bool before(const Span& a, const Span& b) {
    return std::tie(a.rev, a.d, a.lo, a.hi, a.id) < std::tie(b.rev, b.d, b.lo, b.hi, b.id);
}
// Compare gapped candidates against already kept *whole paths*. A repeated
// splice/indel coordinate alone never licenses deleting a trajectory.
template <class Paths>
void select_block(Paths& paths, size_t from, size_t to, std::vector<bool>& keep) {
    std::vector<size_t> gapped;
    std::vector<Span> plain, shield;
    for (size_t i = from; i < to; ++i) {
        const auto& p = paths[i];
        if (p.cigar.find_first_of("ID") != std::string::npos) {
            gapped.push_back(i);
            continue;
        }
        auto [rev, x, e, y, z] = lia_fragments::box(p);
        if (e - x != z - y || x >= e)
            throw std::runtime_error("Invalid ungapped candidate");
        plain.push_back({y - x, x, e, i, rev});
    }
    auto size = [&](size_t i) {
        auto& p = paths[i];
        return int64_t(p.qe) - p.qs + int64_t(p.te) - p.ts;
    };
    std::stable_sort(gapped.begin(), gapped.end(),
                     [&](auto a, auto b) { return size(a) > size(b); });
    std::unordered_map<Gap, std::vector<size_t>, Hash> index;
    std::vector<Gap> gaps;
    for (auto i : gapped) {
        const auto& p = paths[i];
        gaps.clear();
        runs(p, [&](auto x, auto y, int n, char op) {
            if (op != 'M')
                gaps.push_back({x, y, n, op, p.reverse});
        });
        const std::vector<size_t>* shortlist = nullptr;
        for (const auto& gap : gaps) {
            auto hit = index.find(gap);
            if (hit == index.end()) {
                shortlist = nullptr;
                break;
            }
            if (!shortlist || hit->second.size() < shortlist->size())
                shortlist = &hit->second;
        }
        if (shortlist)
            for (auto j : *shortlist)
                if (same(paths[j], p) || lia_fragments::subpath(paths[j], p)) {
                    keep[i] = false;
                    break;
                }
        if (!keep[i])
            continue;
        for (const auto& gap : gaps)
            index[gap].push_back(i);
        runs(p, [&](auto x, auto y, int n, char op) {
            if (op == 'M')
                shield.push_back({y - x, x, x + n, i, p.reverse});
        });
    }
    std::sort(plain.begin(), plain.end(), before);
    std::sort(shield.begin(), shield.end(), before);
    size_t j = 0;
    bool have = false;
    Span last{};
    for (size_t i = 0; i < plain.size();) {
        Span span = plain[i++];
        while (i < plain.size() && span.track() == plain[i].track() && plain[i].lo < span.hi) {
            span.hi = std::max(span.hi, plain[i].hi);
            keep[plain[i].id] = false;
            ++i;
        }
        while (j < shield.size() &&
               (shield[j].track() < span.track() ||
                (shield[j].track() == span.track() && shield[j].lo <= span.lo))) {
            if (!have || last.track() != shield[j].track() || shield[j].hi > last.hi)
                last = shield[j];
            have = true;
            ++j;
        }
        if (have && last.track() == span.track() && last.lo <= span.lo && last.hi >= span.hi) {
            keep[span.id] = false;
            continue;
        }
        auto& p = paths[span.id];
        if (span.hi == int64_t(p.qe))
            continue;
        p.qe = span.hi;
        if (p.reverse)
            p.ts = -(span.hi + span.d);
        else
            p.te = span.hi + span.d;
        p.cigar = std::to_string(span.hi - span.lo) + "M";
    }
}
template <class Paths> void select(Paths& paths) {
    // Reset the optional discovery index between bounded groups. Missing a
    // cross-group containment can retain surplus evidence, never erase a copy.
    constexpr size_t limit = 65536;
    std::vector<bool> keep(paths.size(), true);
    for (size_t first = 0; first < paths.size(); first += limit)
        select_block(paths, first, std::min(paths.size(), first + limit), keep);
    size_t write = 0;
    for (size_t i = 0; i < paths.size(); ++i)
        if (keep[i]) {
            if (write != i)
                paths[write] = std::move(paths[i]);
            ++write;
        }
    paths.resize(write);
}
// Find fragments produced far apart in discovery order. Sorting the small
// index leaves the edit payload in place until its group is consumed.
template <class Paths> void select_spatial(Paths& paths) {
    struct Place {
        int64_t q, d;
        bool rev;
        size_t row;
        auto group() const {
            return std::tie(rev, q, d);
        }
    };
    std::vector<Place> order;
    order.reserve(paths.size());
    auto bin = [](i64 x) {
        constexpr i64 width = 262144;
        return x >= 0 ? x / width : -((-x + width - 1) / width);
    };
    for (size_t i = 0; i < paths.size(); ++i) {
        auto [rev, x, e, y, z] = lia_fragments::box(paths[i]);
        order.push_back({bin(x), bin(y - x), rev, i});
    }
    std::sort(order.begin(), order.end(), [](const Place& a, const Place& b) {
        return a.group() != b.group() ? a.group() < b.group() : a.row < b.row;
    });
    Paths selected, part;
    for (size_t i = 0; i < order.size();) {
        auto group = order[i];
        size_t start = i;
        do {
            part.push_back(std::move(paths[order[i++].row]));
        } while (i < order.size() && order[i].group() == group.group() && i - start < 65536);
        if (part.size() > 1)
            select(part);
        for (auto& p : part)
            selected.push_back(std::move(p));
        part.clear();
    }
    paths.swap(selected);
}
template <class Paths> void select_spatial_bounded(Paths& paths) {
    constexpr size_t limit = 262144;
    if (paths.size() <= limit) {
        select_spatial(paths);
        return;
    }
    std::vector<typename Paths::value_type> group;
    group.reserve(limit);
    size_t out = 0;
    for (size_t start = 0; start < paths.size(); start += limit) {
        size_t end = std::min(paths.size(), start + limit);
        for (size_t i = start; i < end; ++i)
            group.push_back(std::move(paths[i]));
        select_spatial(group);
        for (auto& p : group)
            paths[out++] = std::move(p);
        group.clear();
    }
    paths.resize(out);
}
}  // namespace lia_catalog
