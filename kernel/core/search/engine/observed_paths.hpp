#pragma once
#include <engine/recovery_catalog.hpp>
#include <memory>
#include <set>
#include <unordered_set>

namespace lia_observed {
using i64 = int64_t;
using Axis = std::tuple<char, i64>;
using Turn = std::tuple<i64, i64, char, char>;
using GapPair = std::tuple<i64, i64, char, int, i64, i64, char, int>;
struct Event {
    i64 x, y, lo, hi;
    Axis axis;
    char op;
    int n;
};
struct Trace {
    std::vector<Event> events;
    std::vector<Turn> turns;
    std::vector<GapPair> neighbors;
    template <class P> void load(const P& p) {
        events.clear();
        turns.clear();
        neighbors.clear();
        char prev = 0;
        int gap = -1;
        lia_catalog::runs(p, [&](i64 x, i64 y, int n, char op) {
            i64 lo = op == 'D' ? y : x, d = op == 'M' ? y - x : op == 'I' ? y : x;
            if (prev)
                turns.emplace_back(x, y, prev, op);
            if (op != 'M') {
                neighbors.emplace_back(x, y, op, n, x, y, op, n);
                if (gap >= 0) {
                    const auto& a = events[gap];
                    neighbors.emplace_back(a.x, a.y, a.op, a.n, x, y, op, n);
                }
                gap = int(events.size());
            }
            events.push_back({x, y, lo, lo + n, {op, d}, op, n});
            prev = op;
        });
    }
};
class Evidence {
    std::map<Axis, std::map<i64, i64>> tracks;
    std::set<Turn> turns;
    std::set<GapPair> neighbors;
    bool contains(const Event& e) const {
        auto hit = tracks.find(e.axis);
        if (hit == tracks.end())
            return false;
        const auto& intervals = hit->second;
        auto it = intervals.upper_bound(e.lo);
        return it != intervals.begin() && std::prev(it)->second >= e.hi;
    }
    void insert(const Event& e) {
        auto& spans = tracks[e.axis];
        i64 lo = e.lo, hi = e.hi;
        auto it = spans.upper_bound(lo);
        if (it != spans.begin()) {
            auto p = std::prev(it);
            if (p->second >= hi)
                return;
            if (p->second > lo) {
                lo = p->first;
                it = spans.erase(p);
            }
        }
        // Keep touching intervals separate until a real source traverses the
        // touching vertex with the same operation on both sides.
        while (it != spans.end() && it->first < hi) {
            hi = std::max(hi, it->second);
            it = spans.erase(it);
        }
        spans.emplace_hint(it, lo, hi);
    }

  public:
    bool retain(const Trace& trace) {
        bool novel = std::any_of(trace.events.begin(), trace.events.end(),
                                 [&](auto& e) { return !contains(e); }) ||
                     std::any_of(trace.turns.begin(), trace.turns.end(),
                                 [&](auto& t) { return !turns.count(t); }) ||
                     std::any_of(trace.neighbors.begin(), trace.neighbors.end(),
                                 [&](auto& g) { return !neighbors.count(g); });
        if (novel) {
            for (auto& e : trace.events)
                insert(e);
            turns.insert(trace.turns.begin(), trace.turns.end());
            neighbors.insert(trace.neighbors.begin(), trace.neighbors.end());
        }
        return novel;
    }
};
// Full keys remain in the containers; a hash collision never certifies
// another coordinate, edit, or pair of gaps.
struct FactHash {
    template <class Key> size_t operator()(const Key& key) const noexcept {
        uint64_t state = 0x9e3779b97f4a7c15ULL;
        auto add = [&](auto v) {
            state = (state ^ uint64_t(v)) * 0xbf58476d1ce4e5b9ULL;
            state ^= state >> 29;
        };
        std::apply([&](auto... values) { (add(values), ...); }, key);
        return size_t(state);
    }
};
class SpanList {
    i64 lo = 0, hi = 0;
    std::unique_ptr<std::map<i64, i64>> many;

  public:
    bool contains(i64 a, i64 b) const {
        if (!many)
            return a >= lo && b <= hi && lo < hi;
        auto it = many->upper_bound(a);
        return it != many->begin() && std::prev(it)->second >= b;
    }
    void add(i64 a, i64 b) {
        if (!many) {
            if (lo == hi) {
                lo = a;
                hi = b;
                return;
            }
            if (a < hi && lo < b) {
                lo = std::min(a, lo);
                hi = std::max(b, hi);
                return;
            }
            many = std::make_unique<std::map<i64, i64>>();
            many->emplace(lo, hi);
        }
        auto it = many->upper_bound(a);
        if (it != many->begin()) {
            auto p = std::prev(it);
            if (p->second >= b)
                return;
            if (p->second > a) {
                a = p->first;
                it = many->erase(p);
            }
        }
        while (it != many->end() && it->first < b) {
            b = std::max(b, it->second);
            it = many->erase(it);
        }
        many->emplace_hint(it, a, b);
    }
};
class IndexedEvidence {
    std::unordered_map<Axis, SpanList, FactHash> tracks;
    std::unordered_set<Turn, FactHash> turns;
    std::unordered_set<GapPair, FactHash> neighbors;

  public:
    bool retain(const Trace& trace) {
        bool novel =
            std::any_of(trace.events.begin(), trace.events.end(),
                        [&](const auto& e) {
                            auto hit = tracks.find(e.axis);
                            return hit == tracks.end() || !hit->second.contains(e.lo, e.hi);
                        }) ||
            std::any_of(trace.turns.begin(), trace.turns.end(),
                        [&](const auto& t) { return !turns.count(t); }) ||
            std::any_of(trace.neighbors.begin(), trace.neighbors.end(),
                        [&](const auto& g) { return !neighbors.count(g); });
        if (novel) {
            for (const auto& e : trace.events)
                tracks[e.axis].add(e.lo, e.hi);
            turns.insert(trace.turns.begin(), trace.turns.end());
            neighbors.insert(trace.neighbors.begin(), trace.neighbors.end());
        }
        return novel;
    }
};
template <class Store, class Paths> void select_with(Paths& paths) {
    struct Position {
        uint64_t tile;
        i64 length;
        size_t i;
    };
    std::vector<Position> order;
    order.reserve(paths.size());
    auto bin = [](i64 x) {
        constexpr int width = 262144;
        return x >= 0 ? x / width : -((-x + width - 1) / width);
    };
    for (size_t i = 0; i < paths.size(); ++i) {
        auto [r, x, e, y, z] = lia_fragments::box(paths[i]);
        // The input coordinates are native chromosome positions. Bias the
        // signed diagonal bin so unsigned ordering matches (strand,qbin,dbin).
        uint64_t tile =
            (uint64_t(r) << 63) | (uint64_t(bin(x)) << 32) | (uint32_t(bin(y - x)) ^ 0x80000000u);
        order.push_back({tile, e - x + z - y, i});
    }
    std::sort(order.begin(), order.end(), [&](const Position& a, const Position& b) {
        if (a.tile != b.tile)
            return a.tile < b.tile;
        return a.length != b.length ? a.length > b.length : a.i < b.i;
    });
    std::vector<bool> keep(paths.size(), true);
    Trace trace;
    for (size_t i = 0; i < order.size();) {
        auto tile = order[i].tile;
        size_t from = i;
        while (i < order.size() && order[i].tile == tile && i - from < 16384)
            ++i;
        if (i - from == 1)
            continue;
        Store known;
        for (size_t j = from; j < i; ++j) {
            auto k = order[j].i;
            trace.load(paths[k]);
            keep[k] = known.retain(trace);
        }
    }
    size_t dest = 0;
    for (size_t i = 0; i < paths.size(); ++i)
        if (keep[i]) {
            if (i != dest)
                paths[dest] = std::move(paths[i]);
            ++dest;
        }
    paths.resize(dest);
}
template <class Paths> void select(Paths& paths) {
    select_with<Evidence>(paths);
}
template <class Paths> void select_indexed(Paths& paths) {
    select_with<IndexedEvidence>(paths);
}
template <class Paths> void select_bounded(Paths& paths, bool indexed = false) {
    constexpr size_t batch = 65536;
    if (paths.size() <= batch) {
        if (indexed)
            select_indexed(paths);
        else
            select(paths);
        return;
    }
    std::vector<typename Paths::value_type> part;
    part.reserve(batch);
    size_t dest = 0;
    for (size_t start = 0; start < paths.size(); start += batch) {
        size_t end = std::min(paths.size(), start + batch);
        for (size_t i = start; i < end; ++i)
            part.push_back(std::move(paths[i]));
        if (indexed)
            select_indexed(part);
        else
            select(part);
        for (auto& p : part)
            paths[dest++] = std::move(p);
        part.clear();
    }
    paths.resize(dest);
}
template <class Paths> void select_by_locus(Paths& paths) {
    if (paths.size() < 2)
        return;
    struct Bucket {
        size_t start = 0, next = 0, count = 0;
    };
    std::unordered_map<uint64_t, Bucket> directory;
    auto key = [](const auto& p) {
        auto [rev, x, e, y, z] = lia_fragments::box(p);
        constexpr i64 width = 262144;
        i64 d = y - x, bin = d >= 0 ? d / width : -((-d + width - 1) / width);
        return (uint64_t(rev) << 63) | (uint64_t(x / width) << 32) | (uint32_t(bin) ^ 0x80000000u);
    };
    auto span = [&](size_t i) {
        auto& p = paths[i];
        return i64(p.qe) - p.qs + i64(p.te) - p.ts;
    };
    std::vector<bool> keep(paths.size(), true);
    Trace trace;
    auto compact = [&] {
        size_t dest = 0;
        for (size_t i = 0; i < paths.size(); ++i)
            if (keep[i]) {
                if (dest != i)
                    paths[dest] = std::move(paths[i]);
                ++dest;
            }
        paths.resize(dest);
    };
    auto sorted_fallback = [&](auto id_type) {
        using Id = decltype(id_type);
        std::vector<Id> ids(paths.size());
        for (size_t i = 0; i < ids.size(); ++i)
            ids[i] = Id(i);
        std::sort(ids.begin(), ids.end(), [&](Id a, Id b) {
            auto x = key(paths[a]), y = key(paths[b]);
            if (x != y)
                return x < y;
            auto u = span(a), v = span(b);
            return u != v ? u > v : a < b;
        });
        for (size_t i = 0; i < ids.size();) {
            auto cell = key(paths[ids[i]]);
            size_t first = i;
            do {
                ++i;
            } while (i < ids.size() && i - first < 16384 && key(paths[ids[i]]) == cell);
            if (i - first == 1)
                continue;
            IndexedEvidence evidence;
            for (size_t j = first; j < i; ++j) {
                auto id = ids[j];
                trace.load(paths[id]);
                keep[id] = evidence.retain(trace);
            }
        }
        compact();
    };
    if (paths.size() > UINT32_MAX) {
        sorted_fallback(size_t{});
        return;
    }
    for (const auto& p : paths) {
        ++directory[key(p)].count;
        if (directory.size() > 262144) {
            decltype(directory){}.swap(directory);
            sorted_fallback(uint32_t{});
            return;
        }
    }
    size_t offset = 0;
    for (auto& [cell, b] : directory) {
        b.start = b.next = offset;
        offset += b.count;
    }
    // Four bytes per input row identify its original position. The large
    // alignment payload stays in place. Independent loci can be visited in
    // any order; final compaction always retains original encounter order.
    std::vector<uint32_t> ids(paths.size());
    for (size_t i = 0; i < paths.size(); ++i)
        ids[directory.at(key(paths[i])).next++] = uint32_t(i);
    for (const auto& item : directory) {
        const auto& b = item.second;
        if (b.count == 1)
            continue;
        auto first = ids.begin() + b.start;
        std::sort(first, first + b.count, [&](uint32_t a, uint32_t c) {
            auto u = span(a), v = span(c);
            return u != v ? u > v : a < c;
        });
        for (size_t k = 0; k < b.count; k += 16384) {
            IndexedEvidence evidence;
            for (size_t j = k; j < std::min(k + 16384, b.count); ++j) {
                auto id = first[j];
                trace.load(paths[id]);
                keep[id] = evidence.retain(trace);
            }
        }
    }
    std::vector<uint32_t>().swap(ids);
    compact();
}
}  // namespace lia_observed
