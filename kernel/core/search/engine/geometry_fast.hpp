#pragma once
// Explicit traversal and final unique-serial sort preserve all decision order.
struct IdentityHash {
    std::size_t operator()(const Identity& key) const noexcept {
        std::uint64_t h = 1469598103934665603ULL;
        for (auto x : key) {
            std::uint64_t z = std::uint64_t(x);
            z ^= z >> 30;
            z *= 0xbf58476d1ce4e5b9ULL;
            z ^= z >> 27;
            z *= 0x94d049bb133111ebULL;
            z ^= z >> 31;
            h = (h ^ z) * 1099511628211ULL;
        }
        return h;
    }
};
#include <cstdlib>
#include <memory>
// Stable LSD sorting of the full key; equal hits are deduplicated later.
// Histogram/scratch memory is bounded by this invocation's admitted hit count.
inline void geometry_radix_sort(std::vector<__uint128_t>& values, unsigned first_bit = 0) {
    if (values.size() < 2048) {
        if (first_bit)
            std::stable_sort(values.begin(), values.end(),
                             [&](auto a, auto b) { return (a >> first_bit) < (b >> first_bit); });
        else
            std::sort(values.begin(), values.end());
        return;
    }
    __uint128_t varying = 0;
    for (auto v : values)
        varying |= v ^ values.front();
    if (!varying)
        return;
    std::vector<__uint128_t> scratch(values.size());
    std::array<std::size_t, 2048> positions;
    for (unsigned shift = first_bit; shift < 128; shift += 11) {
        if (!((varying >> shift) & 2047))
            continue;
        positions.fill(0);
        for (auto v : values)
            ++positions[std::size_t((v >> shift) & 2047)];
        std::size_t offset = 0;
        for (auto& n : positions) {
            auto size = n;
            n = offset;
            offset += size;
        }
        for (auto v : values)
            scratch[positions[std::size_t((v >> shift) & 2047)]++] = v;
        values.swap(scratch);
    }
}

// The owner keeps the PairIndex immutable until both dependent jobs have joined.
// Full input/budget fields prevent accidental reuse for a different invocation.
struct GeometrySharedHits {
    const PairIndex* index = nullptr;
    i64 qlen = 0, tlen = 0, maxocc = 0, maxhits = 0;
    bool indexed_query = false;
    std::array<i64, 3> counts{};
    std::vector<__uint128_t> hits;
    bool matches(const PairIndex& source, i64 q, i64 t, bool iq, i64 occ, i64 limit) const {
        return index == &source && qlen == q && tlen == t && indexed_query == iq && maxocc == occ &&
               maxhits == limit;
    }
};
static std::unique_ptr<GeometrySharedHits> prepare_geometry_hits(PairIndex& index, i64 qlen,
                                                                 i64 tlen, bool indexed_query,
                                                                 i64 maxocc, i64 maxhits) {
    if (qlen < 0 || tlen < 0 || qlen > INT32_MAX || tlen > INT32_MAX ||
        std::getenv("LIA_NO_PACKED_GEOMETRY") || std::getenv("LIA_NO_SHARED_GEOMETRY"))
        return {};
    auto result = std::make_unique<GeometrySharedHits>();
    result->index = &index;
    result->qlen = qlen;
    result->tlen = tlen;
    result->indexed_query = indexed_query;
    result->maxocc = maxocc;
    result->maxhits = maxhits;
    auto bits = [](u64 n) {
        int width = 1;
        while ((u64(1) << width) <= n)
            ++width;
        return width;
    };
    const int qb = bits(qlen), tb = bits(tlen), db = bits(u64(qlen) + u64(tlen));
    const int qshift = 21 + tb, gshift = qshift + qb;
    using Packed = __uint128_t;
    auto& flat = result->hits;
    auto& counts = result->counts;
    flat.reserve(std::min<i64>(maxhits, 1000000));
    for (const auto& r : index.rows) {
        __uint128_t product = __uint128_t(r.own_count) * r.other_count;
        require(product <= u64(std::numeric_limits<i64>::max()), "hit product overflow");
        i64 total = i64(product);
        if (std::max(r.own_count, r.other_count) > u64(maxocc)) {
            counts[0] += total;
            continue;
        }
        i64 available = std::min(total, maxhits - counts[1]);
        counts[2] += total - available;
        for (i64 n = 0; n < available; ++n) {
            u64 pair =
                available > 1 ? u64(__uint128_t(n) * u64(total - 1) / u64(available - 1)) : 0;
            const Occ &own = index.position(r.own_offset + pair / r.other_count),
                      &other = index.position(r.other_offset + pair % r.other_count);
            const Occ &q = indexed_query ? own : other, &t = indexed_query ? other : own;
            i64 qs = q.strand ? qlen - q.end : q.start, ts = t.strand ? tlen - t.end : t.start;
            if (qs < 0 || ts < 0 || qs > qlen || ts > tlen || r.key >= (u64(1) << 21) ||
                q.strand < 0 || q.strand > 1 || t.strand < 0 || t.strand > 1 || q.frame < 0 ||
                q.frame > 2 || t.frame < 0 || t.frame > 2)
                return {};
            const u64 frame = ((q.strand * 2 + t.strand) * 3 + q.frame) * 3 + t.frame;
            const u64 encoded = (frame << db) | u64(tlen);
            flat.push_back((Packed(encoded) << gshift) | (Packed(qs) << qshift) |
                           (Packed(ts) << 21) | r.key);
            ++counts[1];
        }
    }
    geometry_radix_sort(flat);
    return result;
}

// In mode2, each deduplicated right Hit is visited once and yields at most
// one corridor. Its complete (q,t,key) plus the frame group is part of
// Identity. Therefore no two emitted mode2 identities can be equal, even
// after eviction. Other modes keep the original map and duplicate policy.
struct GeometryFrontier {
    struct Item {
        Priority priority;
        Identity identity;
        Proposal proposal;
    };
    struct Greater {
        bool operator()(const Item& a, const Item& b) const {
            return std::tie(a.priority, a.identity) > std::tie(b.priority, b.identity);
        }
    };
    std::vector<Item> values;
    std::size_t limit;
    explicit GeometryFrontier(std::size_t cap) : limit(cap) {
    }
    bool offer(const Priority& priority, const Identity& identity, const Proposal& proposal) {
        if (!limit)
            return true;
        Item item{priority, identity, proposal};
        if (values.size() == limit) {
            if (!Greater{}(item, values.front()))
                return true;
            std::pop_heap(values.begin(), values.end(), Greater{});
            values.back() = std::move(item);
            std::push_heap(values.begin(), values.end(), Greater{});
            return true;
        }
        values.push_back(std::move(item));
        std::push_heap(values.begin(), values.end(), Greater{});
        return false;
    }
};

static Geometry* make_geometry_generic(PairIndex& index, i64 qlen, i64 tlen, bool indexed_query,
                                       int mode, i64 maxocc, i64 maxhits, i64 maxchecks,
                                       i64 maxcorridors, i64 distance, i64 band) {
    auto result = new Geometry();
    const bool use_frontier =
        mode == 2 && maxcorridors >= 0 && std::getenv("LIA_NO_GEOMETRY_FRONTIER") == nullptr;
    GeometryFrontier frontier(use_frontier ? std::size_t(maxcorridors) : 0);
    try {
        // excluded frequency, hits, excluded hit budget, checks, unvisited
        // groups, raw corridors, duplicate corridors, corridor cap exclusions.
        auto& counts = result->counts;
        // Group strand/frame fields have 36 lexicographic combinations.
        // Main inputs are bounded to INT32 coordinates; this encoding retains
        // a much larger signed diagonal range and validates it explicitly.
        constexpr std::uint64_t diag_mask = (std::uint64_t(1) << 57) - 1;
        constexpr i64 diag_bias = i64(1) << 56;
        auto encode = [](const Group& g) {
            if (g[0] < 0 || g[0] > 1 || g[1] < 0 || g[1] > 1 || g[2] < 0 || g[2] > 2 || g[3] < 0 ||
                g[3] > 2 || g[4] < -diag_bias || g[4] >= diag_bias)
                throw std::invalid_argument("Geometry group encoding range");
            const std::uint64_t frame = ((g[0] * 2 + g[1]) * 3 + g[2]) * 3 + g[3];
            return (frame << 57) | std::uint64_t(g[4] + diag_bias);
        };
        auto decode = [](std::uint64_t key) {
            i64 frame = key >> 57;
            Group g{};
            g[3] = frame % 3;
            frame /= 3;
            g[2] = frame % 3;
            frame /= 3;
            g[1] = frame % 2;
            g[0] = frame / 2;
            g[4] = i64(key & diag_mask) - diag_bias;
            return g;
        };
        struct GroupHit {
            std::uint64_t group;
            Hit hit;
        };
        std::vector<GroupHit> flat;
        flat.reserve(std::min<i64>(maxhits, 1000000));
        for (const auto& r : index.rows) {
            __uint128_t product = __uint128_t(r.own_count) * r.other_count;
            require(product <= u64(std::numeric_limits<i64>::max()), "hit product overflow");
            i64 total = i64(product);
            if (std::max(r.own_count, r.other_count) > u64(maxocc)) {
                counts[0] += total;
                continue;
            }
            i64 available = std::min(total, maxhits - counts[1]);
            counts[2] += total - available;
            for (i64 n = 0; n < available; ++n) {
                u64 pair =
                    available > 1 ? u64(__uint128_t(n) * u64(total - 1) / u64(available - 1)) : 0;
                const Occ &own = index.position(r.own_offset + pair / r.other_count),
                          &other = index.position(r.other_offset + pair % r.other_count);
                const Occ &q = indexed_query ? own : other, &t = indexed_query ? other : own;
                i64 qs = q.strand ? qlen - q.end : q.start, ts = t.strand ? tlen - t.end : t.start;
                Group g = {q.strand, t.strand, q.frame, t.frame, mode ? 0 : qs - ts};
                flat.push_back({encode(g), {qs, ts, r.key}});
                ++counts[1];
            }
        }
        std::unordered_map<Identity, Proposal, IdentityHash> proposals;
        if (!use_frontier)
            proposals.reserve(mode == 2 ? maxcorridors + 1
                                        : std::min<i64>(counts[1] / 4 + 1, 262144));
        using HeapItem = std::pair<Priority, Identity>;
        std::priority_queue<HeapItem, std::vector<HeapItem>, std::greater<HeapItem>> retained;
        u64 serial = 0;
        i64 gi = 0, width = 3 * band + 1;
        std::sort(flat.begin(), flat.end(), [](const GroupHit& a, const GroupHit& b) {
            return a.group != b.group ? a.group < b.group : a.hit < b.hit;
        });
        i64 group_count = 0;
        for (std::size_t i = 0; i < flat.size(); ++i)
            if (i == 0 || flat[i].group != flat[i - 1].group)
                ++group_count;
        std::vector<Hit> hits;
        for (std::size_t start = 0; start < flat.size();) {
            auto encoded = flat[start].group;
            auto g = decode(encoded);
            hits.clear();
            do {
                hits.push_back(flat[start++].hit);
            } while (start < flat.size() && flat[start].group == encoded);
            // The preceding flat sort already orders every group by Hit.
            hits.erase(std::unique(hits.begin(), hits.end()), hits.end());
            std::unordered_map<i64, std::vector<Hit>> buckets;
            if (mode == 2)
                for (const auto& h : hits)
                    buckets[floor_div(h.q - h.t, width)].push_back(h);
            for (i64 right_index = 0; right_index < i64(hits.size()); ++right_index) {
                const Hit& right = hits[right_index];
                i64 plain = right_index - 1;
                struct Cursor {
                    const std::vector<Hit>* items = nullptr;
                    i64 low = 0, pos = -1;
                };
                Cursor cursors[3];
                if (mode == 2) {
                    i64 bucket = floor_div(right.q - right.t, width);
                    for (int i = 0; i < 3; ++i) {
                        auto it = buckets.find(bucket + i - 1);
                        if (it == buckets.end())
                            continue;
                        const auto& v = it->second;
                        i64 lo = std::lower_bound(v.begin(), v.end(), right.q - 3 * distance,
                                                  [](const Hit& h, i64 x) { return h.q < x; }) -
                                 v.begin();
                        i64 hi = std::upper_bound(v.begin(), v.end(), right.q - 21,
                                                  [](i64 x, const Hit& h) { return x < h.q; }) -
                                 v.begin();
                        cursors[i] = {&v, lo, hi - 1};
                    }
                }
                while (true) {
                    const Hit* lp = nullptr;
                    if (mode == 2) {
                        int best = -1;
                        for (int i = 0; i < 3; ++i)
                            if (cursors[i].items && cursors[i].pos >= cursors[i].low) {
                                const Hit& h = (*cursors[i].items)[cursors[i].pos];
                                if (best < 0 || (*cursors[best].items)[cursors[best].pos] < h)
                                    best = i;
                            }
                        if (best < 0)
                            break;
                        lp = &(*cursors[best].items)[cursors[best].pos--];
                    } else {
                        if (plain < 0)
                            break;
                        lp = &hits[plain--];
                    }
                    const Hit& left = *lp;
                    i64 d = right.q - left.q;
                    if (d > 3 * distance)
                        break;
                    if (counts[3] >= maxchecks)
                        break;
                    ++counts[3];
                    if (d < 21 || right.t - left.t < 21)
                        continue;
                    i64 td = right.t - left.t;
                    if (mode && (td > 3 * distance || d == td || std::abs(d - td) > 3 * band))
                        continue;
                    constexpr u64 keymask = (u64(1) << 20) - 1;
                    if ((left.key & keymask) == (right.key & keymask))
                        continue;
                    Identity id{};
                    std::copy(g.begin(), g.begin() + 4, id.begin());
                    if (mode) {
                        id[4] = left.q;
                        id[5] = right.q;
                        id[6] = left.t;
                        id[7] = right.t;
                        id[8] = left.key >> 20;
                        id[9] = left.key & keymask;
                        id[10] = right.key >> 20;
                        id[11] = right.key & keymask;
                    } else {
                        id[4] = g[4];
                        id[5] = left.q;
                        id[6] = right.q + 21;
                    }

                    ++counts[5];
                    if (use_frontier) {
                        const i64 diag = left.q - left.t;
                        Priority priority = {right.q - left.q,
                                             -g[0],
                                             -g[1],
                                             -g[2],
                                             -g[3],
                                             -diag,
                                             -left.q,
                                             -left.t,
                                             -i64(left.key >> 20),
                                             -i64(right.key >> 20),
                                             -i64(left.key & keymask),
                                             -i64(right.key & keymask)};
                        // Assign serial even to an immediately rejected item.
                        // It affects later deterministic output ties.
                        Proposal proposal{g[0],         g[1],   g[2],         g[3],
                                          diag,         left.q, right.q + 21, left.t,
                                          right.t + 21, left,   right,        serial++};
                        counts[7] += frontier.offer(priority, id, proposal);
                        break;
                    }

                    if (proposals.find(id) != proposals.end())
                        ++counts[6];
                    else if (mode == 1 && i64(proposals.size()) >= maxcorridors)
                        ++counts[7];
                    else {
                        i64 diag = mode ? left.q - left.t : g[4];
                        proposals.emplace(id, Proposal{g[0], g[1], g[2], g[3], diag, left.q,
                                                       right.q + 21, left.t, right.t + 21, left,
                                                       right, serial++});
                        if (mode == 2) {
                            Priority priority = {right.q - left.q,
                                                 -g[0],
                                                 -g[1],
                                                 -g[2],
                                                 -g[3],
                                                 -diag,
                                                 -left.q,
                                                 -left.t,
                                                 -i64(left.key >> 20),
                                                 -i64(right.key >> 20),
                                                 -i64(left.key & keymask),
                                                 -i64(right.key & keymask)};
                            retained.push({priority, id});
                            if (i64(retained.size()) > maxcorridors) {
                                proposals.erase(retained.top().second);
                                retained.pop();
                                ++counts[7];
                            }
                        }
                    }
                    // The nearest admissible disjoint witness ends this visit,
                    // including duplicates and excluded corridors.
                    break;
                }
                if (counts[3] >= maxchecks)
                    break;
            }
            if (counts[3] >= maxchecks) {
                counts[4] = group_count - gi - 1;
                break;
            }
            ++gi;
        }
        if (use_frontier)
            for (const auto& item : frontier.values)
                result->proposals.push_back(item.proposal);
        else
            for (auto& kv : proposals)
                result->proposals.push_back(kv.second);
        std::sort(result->proposals.begin(), result->proposals.end(),
                  [](const Proposal& x, const Proposal& y) {
                      return std::make_tuple(-(x.qe - x.qs), x.a, x.b, x.qf, x.tf, x.diag, x.qs,
                                             x.serial) < std::make_tuple(-(y.qe - y.qs), y.a, y.b,
                                                                         y.qf, y.tf, y.diag, y.qs,
                                                                         y.serial);
                  });
        if (i64(result->proposals.size()) > maxcorridors) {
            counts[7] += i64(result->proposals.size()) - maxcorridors;
            result->proposals.resize(size_t(maxcorridors));
        }
    } catch (...) {
        delete result;
        throw;
    }
    return result;
}

#include <engine/diagonal_buckets.inc>

static Geometry* make_geometry_packed(PairIndex& index, i64 qlen, i64 tlen, bool indexed_query,
                                      int mode, i64 maxocc, i64 maxhits, i64 maxchecks,
                                      i64 maxcorridors, i64 distance, i64 band,
                                      const GeometrySharedHits* shared) {
    auto result = new Geometry();
    const bool use_frontier =
        mode == 2 && maxcorridors >= 0 && std::getenv("LIA_NO_GEOMETRY_FRONTIER") == nullptr;
    GeometryFrontier frontier(use_frontier ? std::size_t(maxcorridors) : 0);
    try {
        // excluded frequency, hits, excluded hit budget, checks, unvisited
        // groups, raw corridors, duplicate corridors, corridor cap exclusions.
        auto& counts = result->counts;
        // Variable-width fields preserve lexicographic (group,q,t,key) order.
        // Main coordinates are nonnegative INT32 and spaced keys have 21 bits.
        auto bits = [](u64 n) {
            int width = 1;
            while ((u64(1) << width) <= n)
                ++width;
            return width;
        };
        const int qb = bits(qlen), tb = bits(tlen), db = bits(u64(qlen) + u64(tlen));
        const int qshift = 21 + tb, gshift = qshift + qb;
        const u64 qmask = (u64(1) << qb) - 1, tmask = (u64(1) << tb) - 1,
                  dmask = (u64(1) << db) - 1;
        using Packed = __uint128_t;
        std::vector<Packed> owned;
        const std::vector<Packed>* flat_ptr = &owned;
        bool presorted = false;
        auto group = [&](Packed p) { return u64(p >> gshift); };
        auto hit = [&](Packed p) {
            return Hit{i64(u64(p >> qshift) & qmask), i64(u64(p >> 21) & tmask),
                       u64(p) & ((u64(1) << 21) - 1)};
        };
        auto decode = [&](u64 key) {
            i64 frame = key >> db;
            Group g{};
            g[3] = frame % 3;
            frame /= 3;
            g[2] = frame % 3;
            frame /= 3;
            g[1] = frame % 2;
            g[0] = frame / 2;
            g[4] = i64(key & dmask) - tlen;
            return g;
        };
        if (shared && shared->matches(index, qlen, tlen, indexed_query, maxocc, maxhits)) {
            std::copy(shared->counts.begin(), shared->counts.end(), counts);
            if (mode)
                flat_ptr = &shared->hits;
            else {
                owned = shared->hits;
                const Packed low_mask = (Packed(1) << gshift) - 1;
                for (auto& v : owned) {
                    const auto h = hit(v);
                    const u64 frame = group(v) >> db;
                    v = (Packed((frame << db) | u64(h.q - h.t + tlen)) << gshift) | (v & low_mask);
                }
                // Within each original frame, lower (q,t,key) fields are
                // already sorted. Stable group-only passes preserve that order.
                geometry_radix_sort(owned, gshift);
            }
            presorted = true;
        } else {
            owned.reserve(std::min<i64>(maxhits, 1000000));
            for (const auto& r : index.rows) {
                __uint128_t product = __uint128_t(r.own_count) * r.other_count;
                require(product <= u64(std::numeric_limits<i64>::max()), "hit product overflow");
                i64 total = i64(product);
                if (std::max(r.own_count, r.other_count) > u64(maxocc)) {
                    counts[0] += total;
                    continue;
                }
                i64 available = std::min(total, maxhits - counts[1]);
                counts[2] += total - available;
                for (i64 n = 0; n < available; ++n) {
                    u64 pair = available > 1
                                   ? u64(__uint128_t(n) * u64(total - 1) / u64(available - 1))
                                   : 0;
                    const Occ &own = index.position(r.own_offset + pair / r.other_count),
                              &other = index.position(r.other_offset + pair % r.other_count);
                    const Occ &q = indexed_query ? own : other, &t = indexed_query ? other : own;
                    i64 qs = q.strand ? qlen - q.end : q.start,
                        ts = t.strand ? tlen - t.end : t.start;
                    Group g = {q.strand, t.strand, q.frame, t.frame, mode ? 0 : qs - ts};
                    if (qs < 0 || ts < 0 || qs > qlen || ts > tlen || r.key >= (u64(1) << 21) ||
                        g[0] < 0 || g[0] > 1 || g[1] < 0 || g[1] > 1 || g[2] < 0 || g[2] > 2 ||
                        g[3] < 0 || g[3] > 2) {
                        delete result;
                        result = nullptr;
                        return make_geometry_generic(index, qlen, tlen, indexed_query, mode, maxocc,
                                                     maxhits, maxchecks, maxcorridors, distance,
                                                     band);
                    }
                    const u64 frame = ((g[0] * 2 + g[1]) * 3 + g[2]) * 3 + g[3];
                    const u64 encoded = (frame << db) | u64(g[4] + tlen);
                    owned.push_back((Packed(encoded) << gshift) | (Packed(qs) << qshift) |
                                    (Packed(ts) << 21) | r.key);
                    ++counts[1];
                }
            }
        }
        if (!presorted)
            geometry_radix_sort(owned);
        const auto& flat = *flat_ptr;
        std::unordered_map<Identity, Proposal, IdentityHash> proposals;
        if (!use_frontier)
            proposals.reserve(mode == 2 ? maxcorridors + 1
                                        : std::min<i64>(counts[1] / 4 + 1, 262144));
        using HeapItem = std::pair<Priority, Identity>;
        std::priority_queue<HeapItem, std::vector<HeapItem>, std::greater<HeapItem>> retained;
        u64 serial = 0;
        i64 gi = 0, width = 3 * band + 1;
        i64 group_count = 0;
        for (std::size_t i = 0; i < flat.size(); ++i)
            if (i == 0 || group(flat[i]) != group(flat[i - 1]))
                ++group_count;
        std::vector<Hit> hits;
        DenseDiagonalBuckets dense;
        const bool try_dense = mode == 2 && std::getenv("LIA_NO_DENSE_NEAR_BUCKETS") == nullptr;
        for (std::size_t start = 0; start < flat.size();) {
            auto encoded = group(flat[start]);
            auto g = decode(encoded);
            hits.clear();
            do {
                hits.push_back(hit(flat[start++]));
            } while (start < flat.size() && group(flat[start]) == encoded);
            // The preceding flat sort already orders every group by Hit.
            hits.erase(std::unique(hits.begin(), hits.end()), hits.end());
            const bool use_dense = try_dense && dense.prepare(hits, width);
            std::unordered_map<i64, std::vector<Hit>> buckets;
            if (mode == 2 && !use_dense)
                for (const auto& h : hits)
                    buckets[floor_div(h.q - h.t, width)].push_back(h);
            for (i64 right_index = 0; right_index < i64(hits.size()); ++right_index) {
                const Hit& right = hits[right_index];
                i64 plain = right_index - 1;
                struct Cursor {
                    const Hit* items = nullptr;
                    i64 low = 0, pos = -1;
                };
                Cursor cursors[3];
                if (use_dense) {
                    const auto bin = dense.bins[right_index];
                    for (int i = 0; i < 3; ++i) {
                        const auto begin = dense.boundaries[bin + i - 1],
                                   end = dense.boundaries[bin + i];
                        if (begin == end)
                            continue;
                        const Hit* data = dense.values.data();
                        const auto hi =
                            std::upper_bound(data + begin, data + end, right.q - 21,
                                             [](i64 x, const Hit& h) { return x < h.q; });
                        cursors[i] = {data + begin, 0, hi - (data + begin) - 1};
                    }
                } else if (mode == 2) {
                    i64 bucket = floor_div(right.q - right.t, width);
                    for (int i = 0; i < 3; ++i) {
                        auto it = buckets.find(bucket + i - 1);
                        if (it == buckets.end())
                            continue;
                        const auto& v = it->second;
                        i64 lo = std::lower_bound(v.begin(), v.end(), right.q - 3 * distance,
                                                  [](const Hit& h, i64 x) { return h.q < x; }) -
                                 v.begin();
                        i64 hi = std::upper_bound(v.begin(), v.end(), right.q - 21,
                                                  [](i64 x, const Hit& h) { return x < h.q; }) -
                                 v.begin();
                        cursors[i] = {v.data(), lo, hi - 1};
                    }
                }
                // The reverse merge is ordered by decreasing q. The existing
                // distance break stops the dense scan before counting a check
                // outside the allowed query interval.
                while (true) {
                    const Hit* lp = nullptr;
                    if (mode == 2) {
                        int best = -1;
                        for (int i = 0; i < 3; ++i)
                            if (cursors[i].items && cursors[i].pos >= cursors[i].low) {
                                const Hit& h = cursors[i].items[cursors[i].pos];
                                if (best < 0 || cursors[best].items[cursors[best].pos] < h)
                                    best = i;
                            }
                        if (best < 0)
                            break;
                        lp = &cursors[best].items[cursors[best].pos--];
                    } else {
                        if (plain < 0)
                            break;
                        lp = &hits[plain--];
                    }
                    const Hit& left = *lp;
                    i64 d = right.q - left.q;
                    if (d > 3 * distance)
                        break;
                    if (counts[3] >= maxchecks)
                        break;
                    ++counts[3];
                    if (d < 21 || right.t - left.t < 21)
                        continue;
                    i64 td = right.t - left.t;
                    if (mode && (td > 3 * distance || d == td || std::abs(d - td) > 3 * band))
                        continue;
                    constexpr u64 keymask = (u64(1) << 20) - 1;
                    if ((left.key & keymask) == (right.key & keymask))
                        continue;
                    Identity id{};
                    std::copy(g.begin(), g.begin() + 4, id.begin());
                    if (mode) {
                        id[4] = left.q;
                        id[5] = right.q;
                        id[6] = left.t;
                        id[7] = right.t;
                        id[8] = left.key >> 20;
                        id[9] = left.key & keymask;
                        id[10] = right.key >> 20;
                        id[11] = right.key & keymask;
                    } else {
                        id[4] = g[4];
                        id[5] = left.q;
                        id[6] = right.q + 21;
                    }

                    ++counts[5];
                    if (use_frontier) {
                        const i64 diag = left.q - left.t;
                        Priority priority = {right.q - left.q,
                                             -g[0],
                                             -g[1],
                                             -g[2],
                                             -g[3],
                                             -diag,
                                             -left.q,
                                             -left.t,
                                             -i64(left.key >> 20),
                                             -i64(right.key >> 20),
                                             -i64(left.key & keymask),
                                             -i64(right.key & keymask)};
                        // Assign serial even to an immediately rejected item.
                        // It affects later deterministic output ties.
                        Proposal proposal{g[0],         g[1],   g[2],         g[3],
                                          diag,         left.q, right.q + 21, left.t,
                                          right.t + 21, left,   right,        serial++};
                        counts[7] += frontier.offer(priority, id, proposal);
                        break;
                    }

                    if (proposals.find(id) != proposals.end())
                        ++counts[6];
                    else if (mode == 1 && i64(proposals.size()) >= maxcorridors)
                        ++counts[7];
                    else {
                        i64 diag = mode ? left.q - left.t : g[4];
                        proposals.emplace(id, Proposal{g[0], g[1], g[2], g[3], diag, left.q,
                                                       right.q + 21, left.t, right.t + 21, left,
                                                       right, serial++});
                        if (mode == 2) {
                            Priority priority = {right.q - left.q,
                                                 -g[0],
                                                 -g[1],
                                                 -g[2],
                                                 -g[3],
                                                 -diag,
                                                 -left.q,
                                                 -left.t,
                                                 -i64(left.key >> 20),
                                                 -i64(right.key >> 20),
                                                 -i64(left.key & keymask),
                                                 -i64(right.key & keymask)};
                            retained.push({priority, id});
                            if (i64(retained.size()) > maxcorridors) {
                                proposals.erase(retained.top().second);
                                retained.pop();
                                ++counts[7];
                            }
                        }
                    }
                    // The nearest admissible disjoint witness ends this visit,
                    // including duplicates and excluded corridors.
                    break;
                }
                if (counts[3] >= maxchecks)
                    break;
            }
            if (counts[3] >= maxchecks) {
                counts[4] = group_count - gi - 1;
                break;
            }
            ++gi;
        }
        if (use_frontier)
            for (const auto& item : frontier.values)
                result->proposals.push_back(item.proposal);
        else
            for (auto& kv : proposals)
                result->proposals.push_back(kv.second);
        std::sort(result->proposals.begin(), result->proposals.end(),
                  [](const Proposal& x, const Proposal& y) {
                      return std::make_tuple(-(x.qe - x.qs), x.a, x.b, x.qf, x.tf, x.diag, x.qs,
                                             x.serial) < std::make_tuple(-(y.qe - y.qs), y.a, y.b,
                                                                         y.qf, y.tf, y.diag, y.qs,
                                                                         y.serial);
                  });
        if (i64(result->proposals.size()) > maxcorridors) {
            counts[7] += i64(result->proposals.size()) - maxcorridors;
            result->proposals.resize(size_t(maxcorridors));
        }
    } catch (...) {
        delete result;
        throw;
    }
    return result;
}

static Geometry* make_geometry_fast(PairIndex& index, i64 qlen, i64 tlen, bool indexed_query,
                                    int mode, i64 maxocc, i64 maxhits, i64 maxchecks,
                                    i64 maxcorridors, i64 distance, i64 band,
                                    const GeometrySharedHits* shared = nullptr) {
    if (qlen < 0 || tlen < 0 || qlen > INT32_MAX || tlen > INT32_MAX ||
        std::getenv("LIA_NO_PACKED_GEOMETRY"))
        return make_geometry_generic(index, qlen, tlen, indexed_query, mode, maxocc, maxhits,
                                     maxchecks, maxcorridors, distance, band);
    return make_geometry_packed(index, qlen, tlen, indexed_query, mode, maxocc, maxhits, maxchecks,
                                maxcorridors, distance, band, shared);
}
