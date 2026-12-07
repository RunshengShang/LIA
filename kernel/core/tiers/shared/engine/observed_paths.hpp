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
    template <class P> void load(const P& p, bool build_neighbors = true) {
        events.clear();
        turns.clear();
        neighbors.clear();
        char prev = 0;
        int gap = -1;
        lia_catalog::runs(p, [&](i64 x, i64 y, int n, char op) {
            i64 lo = op == 'D' ? y : x, d = op == 'M' ? y - x : op == 'I' ? y : x;
            if (prev)
                turns.emplace_back(x, y, prev, op);
            if (build_neighbors && op != 'M') {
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
    bool add_if_new(i64 a, i64 b) {
        if (!many) {
            if (lo < hi && a >= lo && b <= hi)
                return false;
            if (lo == hi) {
                lo = a;
                hi = b;
                return true;
            }
            if (a < hi && lo < b) {
                lo = std::min(a, lo);
                hi = std::max(b, hi);
                return true;
            }
            many = std::make_unique<std::map<i64, i64>>();
            many->emplace(lo, hi);
        }
        auto it = many->upper_bound(a);
        if (it != many->begin()) {
            auto p = std::prev(it);
            if (p->second >= b)
                return false;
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
        return true;
    }
};
// A source is retained iff at least one original fact is new. Inserting a
// fully known trace changes none of the three registries, so detection and
// insertion can share one traversal without changing the next source's state.
// Exact, insertion-only interning. Entries stay in a contiguous vector; the
// occupied slots contain IDs, so growing the probe table never changes an ID.
template <class Key, class Hash> class FactTable {
    std::vector<Key> keys;
    std::vector<size_t> slots;
    Hash hash;
    size_t locate(const Key& k, size_t code) const {
        size_t slot = code & (slots.size() - 1);
        while (slots[slot] && !(keys[slots[slot] - 1] == k))
            slot = (slot + 1) & (slots.size() - 1);
        return slot;
    }
    void grow() {
        size_t size = slots.empty() ? 16 : slots.size() * 2;
        if (size <= slots.size())
            throw std::length_error("Fact table is too large");
        slots.assign(size, 0);
        for (size_t i = 0; i < keys.size(); ++i)
            slots[locate(keys[i], hash(keys[i]))] = i + 1;
    }

  public:
    const Key& key(size_t id) const {
        return keys[id];
    }
    std::pair<size_t, bool> intern(const Key& k) {
        if (slots.empty())
            grow();
        auto code = hash(k);
        auto slot = locate(k, code);
        if (slots[slot])
            return {slots[slot] - 1, false};
        if (keys.size() + 1 > slots.size() - slots.size() / 4) {
            grow();
            slot = locate(k, code);
        }
        auto id = keys.size();
        keys.push_back(k);
        slots[slot] = id + 1;
        return {id, true};
    }
};
class IndexedEvidence {
    using Gap = std::tuple<i64, i64, char, int>;
    using Link = std::pair<size_t, size_t>;
    struct LinkHash {
        size_t operator()(const Link& p) const noexcept {
            uint64_t a = p.first * UINT64_C(0x9e3779b97f4a7c15);
            uint64_t b = p.second * UINT64_C(0xbf58476d1ce4e5b9);
            uint64_t x = a ^ b;
            return x ^ (x >> 29);
        }
    };
    std::unordered_map<i64, SpanList> tracks;
    FactTable<Turn, FactHash> turns;
    FactTable<Gap, FactHash> gaps;
    FactTable<Link, LinkHash> links;
    // A normalized pair of successive gaps fixes the entire intervening
    // match in oriented coordinates. Remember a previously inserted successor
    // only after checking continuity. A hash collision cannot select it.
    struct Edge {
        size_t id = SIZE_MAX;
        bool contiguous = false;
    };
    std::vector<Edge> successor;
    struct PathState {
        size_t gap = SIZE_MAX;
        i64 end_x = 0, end_y = 0, mx = 0, my = 0;
        int match = 0;
        char previous = 0;
        bool novel = false;
    };
    void flush_match(PathState& s) {
        if (!s.match)
            return;
        s.novel |= tracks[s.my - s.mx].add_if_new(s.mx, s.mx + s.match);
        if (s.previous)
            s.novel |= turns.intern({s.mx, s.my, s.previous, 'M'}).second;
        s.previous = 'M';
        s.match = 0;
    }
    void add(PathState& s, i64 x, i64 y, int n, char op) {
        if (op == 'M') {
            // Normally adjacent matches have already been coalesced by runs().
            flush_match(s);
            s.mx = x;
            s.my = y;
            s.match = n;
            return;
        }
        const Gap key{x, y, op, n};
        const bool contiguous = s.gap != SIZE_MAX && s.previous != 'M' &&
                                (!s.match || (s.mx == s.end_x && s.my == s.end_y)) &&
                                x == s.end_x + s.match && y == s.end_y + s.match;
        size_t cached = contiguous && successor[s.gap].contiguous ? successor[s.gap].id : SIZE_MAX;
        size_t id;
        if (cached != SIZE_MAX && gaps.key(cached) == key) {
            id = cached;
        } else {
            auto result = gaps.intern(key);
            id = result.first;
            flush_match(s);
            if (s.previous)
                s.novel |= turns.intern({x, y, s.previous, op}).second;
            if (result.second) {
                successor.emplace_back();
                s.novel = true;
            }
            if (s.gap != SIZE_MAX && s.gap != id) {
                auto& primary = successor[s.gap];
                if (primary.id == SIZE_MAX) {
                    primary.id = id;
                    s.novel = true;
                }
                if (primary.id == id)
                    primary.contiguous |= contiguous;
                else
                    s.novel |= links.intern({s.gap, id}).second;
            }
        }
        s.match = 0;
        s.previous = op;
        s.gap = id;
        s.end_x = x + (op == 'I' ? n : 0);
        s.end_y = y + (op == 'D' ? n : 0);
    }

    // Within a tile, overlapping paths can contain the same sequence of edits
    // after the same gap. The bytes, entry gap, and final run boundary all
    // have to agree before any of the registry operations may be skipped.
    struct Block {
        size_t entry = SIZE_MAX, exit = SIZE_MAX;
        i64 x = 0, y = 0;
        char op = 0;
        std::string bytes;
    };
    std::vector<Block> blocks;
    template <class Path> bool retain_text(const Path& path) {
        auto [reverse, x, xe, y, ye] = lia_fragments::box(path);
        std::string_view rest = path.cigar, start;
        size_t anchor = SIZE_MAX;
        lia_fragments::Cursor iter(rest);
        PathState state;
        while (iter.op) {
            char op = iter.op;
            int n = 0;
            do {
                if (iter.left > std::numeric_limits<int>::max() - n)
                    throw std::runtime_error("CIGAR run too long");
                n += iter.left;
                rest = iter.cigar;
                iter.advance();
            } while (iter.op == op);
            add(state, x, y, n, op);
            if (op != 'D')
                x += n;
            if (op != 'I')
                y += n;
            if (op == 'M' || (state.gap & 7))
                continue;
            if (blocks.empty())
                blocks.resize(1024);
            if (anchor != SIZE_MAX) {
                size_t length = start.size() - rest.size();
                if (length >= 16 && length <= 384) {
                    auto& slot = blocks[(anchor >> 3) & 1023];
                    slot.bytes.assign(start.data(), length);
                    slot.entry = anchor;
                    slot.exit = state.gap;
                    slot.x = x;
                    slot.y = y;
                    slot.op = op;
                }
            }
            for (;;) {
                const auto& slot = blocks[(state.gap >> 3) & 1023];
                if (slot.entry != state.gap || rest.size() < slot.bytes.size() ||
                    rest.compare(0, slot.bytes.size(), slot.bytes) != 0)
                    break;
                auto tail = rest.substr(slot.bytes.size());
                lia_fragments::Cursor after(tail);
                if (after.op == slot.op)
                    break;
                x = state.end_x = slot.x;
                y = state.end_y = slot.y;
                state.gap = slot.exit;
                state.previous = slot.op;
                rest = tail;
                iter = after;
            }
            anchor = state.gap;
            start = rest;
        }
        if (x != xe || y != ye)
            throw std::runtime_error("Invalid path in recovery catalogue");
        flush_match(state);
        return state.novel;
    }

  public:
    template <class Path> bool retain_path(const Path& path) {
        if constexpr (std::is_convertible_v<decltype(path.cigar), std::string_view>) {
            if (path.cigar.size() >= 128)
                return retain_text(path);
        }
        PathState state;
        lia_catalog::runs(path, [&](i64 x, i64 y, int n, char op) { add(state, x, y, n, op); });
        flush_match(state);
        return state.novel;
    }
    bool retain(const Trace& trace) {
        PathState state;
        for (const auto& e : trace.events)
            add(state, e.x, e.y, e.n, e.op);
        flush_match(state);
        return state.novel;
    }
};

template <class Store, class Paths> void select_with(Paths& paths, unsigned threads = 1) {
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
    std::vector<std::pair<size_t, size_t>> batch;
    size_t in_batch = 0;
    auto flush = [&] {
        lia_elastic::chunks(batch.size(), std::min(threads, 2u), [&](size_t i) {
            Store known;
            Trace trace;
            auto [from, end] = batch[i];
            for (size_t j = from; j < end; ++j) {
                if constexpr (std::is_same_v<Store, IndexedEvidence>) {
                    order[j].length = known.retain_path(paths[order[j].i]);
                } else {
                    trace.load(paths[order[j].i]);
                    order[j].length = known.retain(trace);
                }
            }
        });
        for (auto [from, end] : batch)
            for (size_t j = from; j < end; ++j)
                keep[order[j].i] = order[j].length;
        batch.clear();
        in_batch = 0;
    };
    for (size_t i = 0; i < order.size();) {
        const auto tile = order[i].tile;
        size_t from = i;
        while (i < order.size() && order[i].tile == tile && i - from < 16384)
            ++i;
        if (i - from == 1)
            continue;
        if (in_batch + i - from > 16384)
            flush();
        batch.emplace_back(from, i);
        in_batch += i - from;
        if (batch.size() == 12)
            flush();
    }
    flush();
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
template <class Paths> void select_indexed(Paths& paths, unsigned threads = 1) {
    select_with<IndexedEvidence>(paths, threads);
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
                keep[id] = evidence.retain_path(paths[id]);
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
                keep[id] = evidence.retain_path(paths[id]);
            }
        }
    }
    std::vector<uint32_t>().swap(ids);
    compact();
}
}  // namespace lia_observed
