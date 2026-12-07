#pragma once
#include <deque>
#include <unordered_set>

extern "C" int lia_sensitive_chains(const int64_t*, const int64_t*, const int64_t*, const int64_t*,
                                    const double*, const uint8_t*, int32_t, int64_t, int64_t,
                                    int64_t, int64_t, int64_t, int64_t, int64_t, int64_t, int32_t*,
                                    int32_t, int32_t*, int32_t, int32_t*);

namespace standalone::dna {
using Anchors = std::vector<DNAAnchor>;
using Chains = std::vector<Anchors>;
using Spans = std::vector<DNASpan>;
struct Config {
    i64 k = 15, window = 10, max_anchors = 100000, max_gap = 100000, max_chains = 8,
        min_anchors = 2;
};
struct Counters {
    i64 seeds = 0, filtered = 0, hits = 0, anchors = 0, chains = 0, blocks = 0, calls = 0,
        refined = 0, skipped = 0;
};
struct Evidence {
    Spans repeats[2], barriers[2];
    std::vector<DNAVote> votes;
    i64 repeat_keys = 0;
    bool short_rejected = false, extreme = false, extreme_rejected = false, sparse_rejected = false;
};
struct Block {
    i64 qs = 0, qe = 0, ts = 0, te = 0;
    bool reverse = false;
    double confidence = 0;
    std::string id;
    Anchors anchors;
};
struct BlockResult {
    std::vector<Block> blocks;
    Config config;
    Counters counts;
    Evidence evidence;
};
inline i64 axis(const DNAAnchor& a, i64 n, i64 k) {
    return a.strand == 1 ? a.t : n - a.t - k;
}
inline auto anchor_identity(const DNAAnchor& a) {
    return std::make_tuple(a.q, a.t, a.strand, a.weight, a.key, a.span);
}
inline auto anchor_key(const DNAAnchor& a) {
    return std::make_tuple(a.q, a.t, a.strand != 1, a.key);
}
inline bool equal(const DNAAnchor& a, const DNAAnchor& b) {
    return anchor_identity(a) == anchor_identity(b);
}
inline Anchors unique_anchors(Anchors a) {
    std::set<decltype(anchor_identity(a.front()))> seen;
    Anchors result;
    for (auto v : a)
        if (seen.insert(anchor_identity(v)).second)
            result.push_back(v);
    return result;
}
inline Spans coalesce(Spans spans) {
    std::sort(spans.begin(), spans.end(),
              [](auto a, auto b) { return std::tie(a.start, a.end) < std::tie(b.start, b.end); });
    Spans result;
    for (auto p : spans) {
        if (p.end <= p.start)
            continue;
        if (!result.empty() && p.start <= result.back().end)
            result.back().end = std::max(result.back().end, p.end);
        else
            result.push_back(p);
    }
    return result;
}
inline i64 coverage(Spans spans) {
    i64 n = 0;
    for (auto p : coalesce(std::move(spans)))
        n += p.end - p.start;
    return n;
}
inline bool overlaps(i64 a, i64 b, const Spans& spans) {
    if (b <= a)
        return false;
    auto i =
        std::lower_bound(spans.begin(), spans.end(), a, [](auto s, i64 p) { return s.end <= p; });
    return i != spans.end() && i->start < b;
}
inline Spans barriers(const std::string& s) {
    Spans out;
    for (i64 i = 0; i < i64(s.size());) {
        if (base(s[i]) >= 0) {
            ++i;
            continue;
        }
        auto start = i;
        while (i < i64(s.size()) && base(s[i]) < 0)
            ++i;
        out.push_back({start, i});
    }
    return out;
}
inline void seed_counts(Counters& c, const DNAResult& r) {
    c.seeds += r.stats[0];
    c.filtered += r.stats[1];
    c.hits += r.stats[2];
}
inline Evidence seed_evidence(const DNAResult& r) {
    Evidence e;
    e.repeats[0] = r.repeats[0];
    e.repeats[1] = r.repeats[1];
    e.votes = r.votes;
    e.repeat_keys = r.stats[3];
    return e;
}
inline void merge(Evidence& e, const DNAResult& r) {
    for (int a = 0; a < 2; ++a) {
        e.repeats[a].insert(e.repeats[a].end(), r.repeats[a].begin(), r.repeats[a].end());
        e.repeats[a] = coalesce(std::move(e.repeats[a]));
    }
    e.repeat_keys += r.stats[3];
    e.votes.insert(e.votes.end(), r.votes.begin(), r.votes.end());
    e.extreme = true;
}
inline std::unique_ptr<DNAResult> seed(const std::string& q, const std::string& t, Config c,
                                       bool rescue = false) {
    std::vector<double> terms(c.k + 1), spaced(11);
    for (i64 i = 1; i <= c.k; ++i) {
        double f = double(i) / c.k;
        terms[i] = f * std::log2(f);
    }
    for (int i = 1; i <= 10; ++i) {
        double f = double(i) / 10;
        spaced[i] = f * std::log2(f);
    }
    return std::unique_ptr<DNAResult>(dna_frontend(q.data(), q.size(), t.data(), t.size(), c.k,
                                                   c.window, 22, 32, 128, c.max_anchors, rescue,
                                                   1.5, terms.data(), spaced.data()));
}
inline void sort_chain_anchors(Anchors& a, i64 n, Config c) {
    std::stable_sort(a.begin(), a.end(), [&](auto x, auto y) {
        return std::make_tuple(x.q, axis(x, n, c.k), x.t, x.key) <
               std::make_tuple(y.q, axis(y, n, c.k), y.t, y.key);
    });
}
inline Anchors chain_sorted(const Anchors& a, i64 n, Config c) {
    if (a.empty())
        return {};
    std::vector<i64> q(a.size()), t(a.size()), parents(a.size()), lengths(a.size());
    std::vector<double> weights(a.size()), scores(a.size());
    for (std::size_t i = 0; i < a.size(); ++i) {
        q[i] = a[i].q;
        t[i] = axis(a[i], n, c.k);
        weights[i] = a[i].weight;
    }
    if (lia_chain(q.data(), t.data(), weights.data(), a.size(), c.k, 64, c.max_gap, scores.data(),
                  parents.data(), lengths.data()) < 0)
        throw std::runtime_error(lia_error());
    i64 best = 0;
    for (i64 i = 1; i < i64(a.size()); ++i)
        if (std::make_tuple(scores[i], lengths[i], -a[i].q, -a[i].t) >
            std::make_tuple(scores[best], lengths[best], -a[best].q, -a[best].t))
            best = i;
    Anchors out;
    for (; best >= 0; best = parents[best])
        out.push_back(a[best]);
    std::reverse(out.begin(), out.end());
    return out;
}
inline Anchors chain(Anchors a, i64 n, Config c) {
    sort_chain_anchors(a, n, c);
    return chain_sorted(a, n, c);
}
inline std::pair<Chains, i64> extract_resorting(Anchors a, i64 n, Config c) {
    Chains result;
    i64 evaluations = 0;
    for (i64 i = 0; i < c.max_chains && i64(a.size()) >= c.min_anchors; ++i) {
        auto path = chain(a, n, c);
        ++evaluations;
        if (i64(path.size()) < c.min_anchors)
            break;
        result.push_back(path);
        std::set<decltype(anchor_identity(a.front()))> used;
        for (auto v : path)
            used.insert(anchor_identity(v));
        auto old = a.size();
        a.erase(std::remove_if(a.begin(), a.end(),
                               [&](auto v) { return used.count(anchor_identity(v)); }),
                a.end());
        if (old == a.size())
            break;
    }
    return {result, evaluations};
}
inline std::pair<Chains, i64> extract(Anchors a, i64 n, Config c) {
    if (std::getenv("LIA_NO_ORDERED_DNA_CHAINS"))
        return extract_resorting(std::move(a), n, c);
    Chains result;
    i64 evaluations = 0;
    if (c.max_chains <= 0 || i64(a.size()) < c.min_anchors)
        return {std::move(result), evaluations};
    sort_chain_anchors(a, n, c);
    for (i64 iteration = 0; iteration < c.max_chains && i64(a.size()) >= c.min_anchors;
         ++iteration) {
        auto path = chain_sorted(a, n, c);
        ++evaluations;
        if (i64(path.size()) < c.min_anchors)
            break;
        // Strict query coordinates give each chain at most one anchor per
        // query position. Remove every identical occurrence in a stable scan.
        auto candidate = path.begin();
        auto end = std::remove_if(a.begin(), a.end(), [&](const auto& anchor) {
            while (candidate != path.end() && candidate->q < anchor.q)
                ++candidate;
            return candidate != path.end() && equal(*candidate, anchor);
        });
        const bool consumed = end != a.end();
        a.erase(end, a.end());
        result.push_back(std::move(path));
        if (!consumed)
            break;
    }
    return {std::move(result), evaluations};
}
inline bool coherent(const Anchors& a, i64 nq, i64 nt, Config c) {
    Chains paths;
    for (int strand : {1, -1}) {
        Anchors subset;
        for (auto v : a)
            if (v.strand == strand)
                subset.push_back(v);
        if (!subset.empty())
            paths.push_back(chain(std::move(subset), nt, c));
    }
    auto rank = [](const Anchors& v) {
        std::set<u64> keys;
        double w = 0;
        for (auto a : v) {
            keys.insert(a.key);
            w += a.weight;
        }
        return std::make_tuple(v.size(), keys.size(), w);
    };
    std::stable_sort(paths.begin(), paths.end(),
                     [&](auto& x, auto& y) { return rank(x) > rank(y); });
    if (paths.empty() || paths[0].size() < std::size_t(std::max<i64>(3, c.min_anchors)))
        return false;
    const auto& p = paths[0];
    i64 qs = INT64_MAX, qe = 0, ts = INT64_MAX, te = 0;
    for (auto v : p) {
        qs = std::min(qs, v.q);
        qe = std::max(qe, v.q + c.k);
        ts = std::min(ts, v.t);
        te = std::max(te, v.t + c.k);
    }
    return std::min(double(qe - qs) / std::max<i64>(1, nq),
                    double(te - ts) / std::max<i64>(1, nt)) >= .5 &&
           double(p.size() * c.k) / std::max({c.k, qe - qs, te - ts}) >= .2 &&
           double(p.size()) / a.size() >= .25 &&
           (paths.size() < 2 || p.size() >= 2 * paths[1].size());
}
inline Chains sensitive(const Anchors& a, i64 n, Config c) {
    if (a.empty())
        return {};
    std::vector<int64_t> q, t, key, span;
    std::vector<double> weight;
    std::vector<uint8_t> strand;
    for (auto v : a) {
        q.push_back(v.q);
        t.push_back(v.t);
        key.push_back(v.key);
        span.push_back(v.span);
        weight.push_back(v.weight);
        strand.push_back(v.strand != 1);
    }
    std::vector<int32_t> offsets(a.size() + 2), flat(2 * a.size() + 2);
    int32_t size = 0;
    auto count = lia_sensitive_chains(
        q.data(), t.data(), key.data(), span.data(), weight.data(), strand.data(), a.size(), n, c.k,
        512, 50, 128, 64, 256, 3, offsets.data(), offsets.size(), flat.data(), flat.size(), &size);
    if (count < 0)
        throw std::runtime_error("Native sensitive chain failure: " + std::to_string(count));
    Chains out;
    for (int i = 0; i < count; ++i) {
        Anchors p;
        for (auto j = offsets[i]; j < offsets[i + 1]; ++j)
            p.push_back(a[flat[j]]);
        out.push_back(std::move(p));
    }
    return out;
}
inline i64 floordiv(i64 v, i64 d) {
    return v / d - (v % d < 0);
}
inline Chains microchains(const Anchors& anchors, i64 n, Config c) {
    struct Region {
        i64 q, t;
        int strand;
        Anchors anchors;
    };
    std::vector<Region> regions;
    const i64 radius = c.k, cell = 2 * c.k, max_regions = std::min<i64>(c.max_anchors, 4096);
    for (int strand : {1, -1}) {
        Anchors ordered;
        for (auto a : anchors)
            if (a.strand == strand)
                ordered.push_back(a);
        auto key = [&](auto a) { return std::make_tuple(a.q, axis(a, n, c.k), a.key); };
        std::stable_sort(ordered.begin(), ordered.end(),
                         [&](auto a, auto b) { return key(a) < key(b); });
        using Bin = std::pair<i64, i64>;
        std::map<Bin, Anchors> spaced;
        for (auto a : ordered)
            if (a.key & (u64(1) << (2 * c.k))) {
                auto& bucket = spaced[{floordiv(a.q, radius), floordiv(axis(a, n, c.k), radius)}];
                if (bucket.size() < 64)
                    bucket.push_back(a);
            }
        std::vector<Bin> centers;
        Chains groups;
        std::map<Bin, std::vector<std::size_t>> bins;
        for (auto a : ordered) {
            if (a.key & (u64(1) << (2 * c.k)))
                continue;
            i64 at = axis(a, n, c.k);
            std::optional<DNAAnchor> match;
            std::pair<i64, u64> best;
            for (i64 dq = -1; dq <= 1; ++dq)
                for (i64 dt = -1; dt <= 1; ++dt) {
                    auto found =
                        spaced.find({floordiv(a.q, radius) + dq, floordiv(at, radius) + dt});
                    if (found == spaced.end())
                        continue;
                    for (auto b : found->second)
                        if (std::abs(a.q - b.q) < radius &&
                            std::abs(at - axis(b, n, c.k)) < radius) {
                            auto rank =
                                std::make_pair(std::abs(a.q - b.q) + std::abs(at - axis(b, n, c.k)),
                                               dna_rank(b.key));
                            if (!match || rank < best) {
                                match = b;
                                best = rank;
                            }
                        }
                }
            if (!match)
                continue;
            auto b = *match;
            Bin center = {floordiv(a.q + b.q, 2), floordiv(at + axis(b, n, c.k), 2)},
                bin = {floordiv(center.first, cell), floordiv(center.second, cell)};
            std::optional<std::size_t> group;
            for (i64 dq = -1; dq <= 1 && !group; ++dq)
                for (i64 dt = -1; dt <= 1 && !group; ++dt) {
                    auto found = bins.find({bin.first + dq, bin.second + dt});
                    if (found == bins.end())
                        continue;
                    auto& bucket = found->second;
                    for (auto j = bucket.size() > 64 ? bucket.size() - 64 : 0; j < bucket.size();
                         ++j) {
                        auto index = bucket[j];
                        auto previous = centers[index];
                        if (std::abs(center.first - previous.first) < cell &&
                            std::abs(center.second - previous.second) < cell) {
                            group = index;
                            break;
                        }
                    }
                }
            if (!group) {
                if (i64(groups.size()) >= max_regions)
                    continue;
                group = groups.size();
                centers.push_back(center);
                groups.emplace_back();
                bins[bin].push_back(*group);
            }
            auto& g = groups[*group];
            for (auto v : {a, b})
                if (std::none_of(g.begin(), g.end(), [&](auto w) { return equal(v, w); }))
                    g.push_back(v);
        }
        for (std::size_t i = 0; i < groups.size(); ++i)
            regions.push_back({centers[i].first, centers[i].second, strand, std::move(groups[i])});
    }
    struct Candidate {
        i64 size, distance;
        std::size_t left, right;
        Anchors path;
    };
    std::vector<Candidate> candidates;
    i64 comparisons = 0;
    for (std::size_t i = 0; i < regions.size() && comparisons <= 200000; ++i)
        for (auto j = i + 1; j < std::min(regions.size(), i + 65); ++j) {
            auto& a = regions[i];
            auto& b = regions[j];
            if (a.strand != b.strand)
                continue;
            if (++comparisons > 200000)
                break;
            i64 dq = b.q - a.q, dt = b.t - a.t;
            if (dq < 2 * c.k || dq > 512 || dt <= 0 || dt > 2048)
                continue;
            auto path = a.anchors;
            path.insert(path.end(), b.anchors.begin(), b.anchors.end());
            path = unique_anchors(std::move(path));
            std::stable_sort(path.begin(), path.end(), [&](auto x, auto y) {
                return std::make_tuple(x.q, axis(x, n, c.k), x.key) <
                       std::make_tuple(y.q, axis(y, n, c.k), y.key);
            });
            candidates.push_back({-i64(path.size()), dq + dt, i, j, std::move(path)});
        }
    std::sort(candidates.begin(), candidates.end(), [](auto& a, auto& b) {
        return std::tie(a.size, a.distance, a.left, a.right) <
               std::tie(b.size, b.distance, b.left, b.right);
    });
    std::set<std::size_t> used;
    Chains out;
    for (auto& v : candidates) {
        if (used.count(v.left) || used.count(v.right))
            continue;
        used.insert(v.left);
        used.insert(v.right);
        out.push_back(std::move(v.path));
        if (out.size() >= 256)
            break;
    }
    return out;
}
inline std::vector<Block> make_blocks(const Anchors& a, i64 nq, i64 nt, Config c, bool sparse,
                                      const Evidence& e) {
    if (a.empty())
        return {};
    Chains groups{{a[0]}};
    i64 bridge = std::min<i64>(512, std::max<i64>(50, c.k + 2 * c.window));
    if (sparse)
        bridge = std::min<i64>(512, std::max(bridge, 20 * c.k));
    for (std::size_t i = 1; i < a.size(); ++i) {
        auto x = groups.back().back(), y = a[i];
        i64 dq = y.q - x.q, dt = axis(y, nt, c.k) - axis(x, nt, c.k);
        if (dq > 0 && dt > 0 && dq <= bridge && dt <= bridge && std::abs(dq - dt) <= 128 &&
            std::abs(dq - dt) < 50 && !overlaps(x.q + c.k, y.q, e.barriers[0]) &&
            !overlaps(std::min(x.t, y.t) + c.k, std::max(x.t, y.t), e.barriers[1]))
            groups.back().push_back(y);
        else
            groups.push_back({y});
    }
    std::vector<Block> out;
    for (auto& group : groups) {
        if (i64(group.size()) < c.min_anchors)
            continue;
        Block b;
        b.qs = b.ts = INT64_MAX;
        b.reverse = group[0].strand != 1;
        double weight = 0;
        for (auto a : group) {
            b.qs = std::min(b.qs, a.q);
            b.qe = std::max(b.qe, a.q + c.k);
            b.ts = std::min(b.ts, a.t);
            b.te = std::max(b.te, a.t + c.k);
            weight += a.weight;
        }
        auto terminal = [&](i64 q, i64 t) {
            return std::max(q, t) <= std::max(c.k, 2 * c.window) && std::abs(q - t) <= 128;
        };
        if (!b.reverse) {
            if (terminal(b.qs, b.ts) && !overlaps(0, b.qs, e.barriers[0]) &&
                !overlaps(0, b.ts, e.barriers[1]))
                b.qs = b.ts = 0;
            if (terminal(nq - b.qe, nt - b.te) && !overlaps(b.qe, nq, e.barriers[0]) &&
                !overlaps(b.te, nt, e.barriers[1])) {
                b.qe = nq;
                b.te = nt;
            }
        } else {
            if (terminal(b.qs, nt - b.te) && !overlaps(0, b.qs, e.barriers[0]) &&
                !overlaps(b.te, nt, e.barriers[1])) {
                b.qs = 0;
                b.te = nt;
            }
            if (terminal(nq - b.qe, b.ts) && !overlaps(b.qe, nq, e.barriers[0]) &&
                !overlaps(0, b.ts, e.barriers[1])) {
                b.qe = nq;
                b.ts = 0;
            }
        }
        double density =
            std::min(1., double(group.size() * c.k) / std::max({c.k, b.qe - b.qs, b.te - b.ts}));
        b.confidence =
            std::min(.995, .45 + .35 * density + .20 * std::min(1., weight / group.size()));
        b.anchors = std::move(group);
        out.push_back(std::move(b));
    }
    return out;
}
inline Block expand(Block b, i64 nq, i64 nt, const Evidence& e) {
    i64 left = std::min({i64(128), b.qs, b.reverse ? nt - b.te : b.ts}),
        right = std::min({i64(128), nq - b.qe, b.reverse ? b.ts : nt - b.te});
    if (overlaps(b.qs - left, b.qs, e.barriers[0]) ||
        overlaps(b.reverse ? b.te : b.ts - left, b.reverse ? b.te + left : b.ts, e.barriers[1]))
        left = 0;
    if (overlaps(b.qe, b.qe + right, e.barriers[0]) ||
        overlaps(b.reverse ? b.ts - right : b.te, b.reverse ? b.ts : b.te + right, e.barriers[1]))
        right = 0;
    b.qs -= left;
    b.qe += right;
    b.ts -= b.reverse ? right : left;
    b.te += b.reverse ? left : right;
    b.confidence = std::min(b.confidence, .90);
    return b;
}
inline Block exact_edges(Block b, const std::string& q, const std::string& t, const Evidence& e) {
    auto match = [&](i64 i, i64 j) {
        return base(q[i]) >= 0 && base(t[j]) >= 0 && !overlaps(i, i + 1, e.repeats[0]) &&
               !overlaps(j, j + 1, e.repeats[1]) && q[i] == (b.reverse ? complement(t[j]) : t[j]);
    };
    while (b.qs > 0 && (b.reverse ? b.te < i64(t.size()) : b.ts > 0) &&
           match(b.qs - 1, b.reverse ? b.te : b.ts - 1)) {
        --b.qs;
        if (b.reverse)
            ++b.te;
        else
            --b.ts;
    }
    while (b.qe < i64(q.size()) && (b.reverse ? b.ts > 0 : b.te < i64(t.size())) &&
           match(b.qe, b.reverse ? b.ts - 1 : b.te)) {
        ++b.qe;
        if (b.reverse)
            --b.ts;
        else
            ++b.te;
    }
    return b;
}
inline auto geometry(const Block& b) {
    return std::make_tuple(b.qs, b.qe, b.ts, b.te, b.reverse);
}
inline auto strength(const Block& b) {
    i64 span = std::min(b.qe - b.qs, b.te - b.ts);
    double weight = 0;
    for (auto a : b.anchors)
        weight += a.weight;
    return std::make_tuple(span * b.confidence + weight, i64(b.anchors.size()), span);
}
inline bool rank_before(const Block& a, const Block& b) {
    auto sa = strength(a), sb = strength(b);
    if (sa != sb)
        return sa > sb;
    return std::tie(a.qs, a.ts, a.reverse) < std::tie(b.qs, b.ts, b.reverse);
}
inline std::vector<Block> unique_blocks(std::vector<Block> blocks) {
    std::vector<Block> out;
    std::map<decltype(geometry(Block{})), std::size_t> found;
    auto greater = [](const Block& a, const Block& b) {
        if (strength(a) != strength(b))
            return strength(a) > strength(b);
        return std::lexicographical_compare(
            b.anchors.begin(), b.anchors.end(), a.anchors.begin(), a.anchors.end(),
            [](auto x, auto y) { return anchor_key(x) < anchor_key(y); });
    };
    for (auto& b : blocks) {
        auto [i, new_item] = found.emplace(geometry(b), out.size());
        if (new_item)
            out.push_back(std::move(b));
        else if (greater(b, out[i->second]))
            out[i->second] = std::move(b);
    }
    std::stable_sort(out.begin(), out.end(), rank_before);
    if (out.size() > 1024)
        out.resize(1024);
    return out;
}
inline std::vector<Block> consolidate(std::vector<Block> blocks, Config c) {
    std::stable_sort(blocks.begin(), blocks.end(), rank_before);
    std::vector<Block> selected, out;
    i64 comparisons = 0;
    bool exhausted = false;
    auto overlap = [](i64 a, i64 b, i64 c, i64 d) {
        return std::max<i64>(0, std::min(b, d) - std::max(a, c));
    };
    for (auto& b : blocks) {
        if (comparisons >= 200000)
            break;
        bool rejected = false;
        for (auto& p : selected) {
            if (comparisons >= 200000) {
                exhausted = true;
                break;
            }
            ++comparisons;
            i64 qo = overlap(b.qs, b.qe, p.qs, p.qe), to = overlap(b.ts, b.te, p.ts, p.te);
            if (b.reverse == p.reverse) {
                if (double(qo) / std::max<i64>(1, std::min(b.qe - b.qs, p.qe - p.qs)) >= .8 &&
                    double(to) / std::max<i64>(1, std::min(b.te - b.ts, p.te - p.ts)) >= .8) {
                    rejected = true;
                    break;
                }
            } else if (qo >= c.k && to >= c.k) {
                rejected = true;
                break;
            }
        }
        if (exhausted)
            break;
        if (!rejected)
            selected.push_back(std::move(b));
    }
    std::stable_sort(selected.begin(), selected.end(),
                     [](auto& a, auto& b) { return geometry(a) < geometry(b); });
    for (auto& b : selected) {
        if (!out.empty() && comparisons < 200000) {
            ++comparisons;
            auto& p = out.back();
            if (!p.reverse && !b.reverse && overlap(b.qs, b.qe, p.qs, p.qe) > 0 &&
                overlap(b.ts, b.te, p.ts, p.te) > 0 &&
                std::abs((b.qs - b.ts) - (p.qs - p.ts)) <= 128 &&
                std::abs((b.qe - b.te) - (p.qe - p.te)) <= 128) {
                p.qs = std::min(p.qs, b.qs);
                p.qe = std::max(p.qe, b.qe);
                p.ts = std::min(p.ts, b.ts);
                p.te = std::max(p.te, b.te);
                p.confidence = std::max(p.confidence, b.confidence);
                p.anchors.insert(p.anchors.end(), b.anchors.begin(), b.anchors.end());
                p.anchors = unique_anchors(std::move(p.anchors));
                std::stable_sort(p.anchors.begin(), p.anchors.end(),
                                 [](auto a, auto b) { return anchor_key(a) < anchor_key(b); });
                continue;
            }
        }
        out.push_back(std::move(b));
    }
    return out;
}
inline BlockResult discover_blocks(const std::string& q, const std::string& t,
                                   const DNAResult& primary) {
    BlockResult r;
    auto& c = r.config;
    auto& e = r.evidence;
    auto& counts = r.counts;
    seed_counts(counts, primary);
    auto anchors = primary.anchors;
    e = seed_evidence(primary);
    i64 nq = q.size(), nt = t.size();
    if (anchors.empty() && std::max(nq, nt) <= 4096) {
        Config rescue = c;
        rescue.k = 7;
        rescue.window = 1;
        auto found = seed(q, t, rescue);
        seed_counts(counts, *found);
        if (!found->anchors.empty() && coherent(found->anchors, nq, nt, rescue)) {
            anchors = found->anchors;
            e = seed_evidence(*found);
            c = rescue;
        } else if (!found->anchors.empty())
            e.short_rejected = true;
    }
    Config sc;
    sc.k = 10;
    sc.window = 6;
    sc.max_anchors = 50000;
    sc.max_gap = 512;
    sc.max_chains = 256;
    sc.min_anchors = 3;
    Chains local, micro;
    Spans spans;
    for (auto a : anchors)
        spans.push_back({a.q, std::min(nq, a.q + c.k)});
    if (nq <= 0 || double(coverage(spans)) / nq < .2) {
        auto found = seed(q, t, sc, true);
        seed_counts(counts, *found);
        local = sensitive(found->anchors, nt, sc);
        micro = microchains(found->anchors, nt, sc);
        if (local.empty())
            local = micro;
        if (!local.empty())
            merge(e, *found);
        else if (!found->anchors.empty())
            e.extreme_rejected = true;
    }
    e.barriers[0] = barriers(q);
    e.barriers[1] = barriers(t);
    counts.anchors = anchors.size();
    for (auto& p : local)
        counts.anchors += p.size();
    std::vector<Block> blocks;
    auto append = [&](const Anchors& p, Config config, bool sparse) {
        auto bs = make_blocks(p, nq, nt, config, sparse, e);
        for (auto& b : bs)
            blocks.push_back(sparse ? expand(std::move(b), nq, nt, e) : std::move(b));
    };
    for (int strand : {1, -1}) {
        Anchors subset;
        for (auto a : anchors)
            if (a.strand == strand)
                subset.push_back(a);
        auto [paths, ev] = extract(std::move(subset), nt, c);
        counts.chains += ev;
        for (auto& p : paths)
            append(p, c, false);
    }
    counts.chains += local.size() + micro.size();
    for (auto& p : local)
        append(p, sc, true);
    sc.min_anchors = 2;
    for (auto& p : micro)
        append(p, sc, true);
    blocks = unique_blocks(std::move(blocks));
    for (auto& b : blocks)
        b = exact_edges(std::move(b), q, t, e);
    blocks = consolidate(unique_blocks(std::move(blocks)), c);
    if (!blocks.empty() && std::min(nq, nt) > 0 &&
        double(std::max(nq, nt)) / std::min(nq, nt) < 2.5) {
        Spans qs, ts;
        for (auto& b : blocks) {
            qs.push_back({b.qs, b.qe});
            ts.push_back({b.ts, b.te});
        }
        if (std::min(double(coverage(qs)) / nq, double(coverage(ts)) / nt) < .2) {
            e.sparse_rejected = true;
            blocks.clear();
        }
    }
    std::stable_sort(blocks.begin(), blocks.end(),
                     [](auto& a, auto& b) { return geometry(a) < geometry(b); });
    if (blocks.size() > 256)
        blocks.resize(256);
    for (std::size_t i = 0; i < blocks.size(); ++i) {
        std::ostringstream id;
        id << "minimizer-b" << std::setfill('0') << std::setw(4) << i + 1;
        blocks[i].id = id.str();
    }
    counts.blocks = blocks.size();
    r.blocks = std::move(blocks);
    return r;
}
inline void anchor_json(Json& j, const DNAAnchor& a) {
    j.object();
    j.number("query_pos", a.q);
    j.number("target_pos", a.t);
    j.string("strand", a.strand == 1 ? "+" : "-");
    j.key("weight");
    j.real(a.weight);
    j.number("key", a.key);
    j.number("span", a.span);
    j.end();
}
inline void blocks_json(Json& j, const BlockResult& r) {
    j.object();
    j.number("working_k", r.config.k);
    j.number("working_window", r.config.window);
    j.key("blocks");
    j.array();
    for (auto& b : r.blocks) {
        j.object();
        j.key("block");
        j.object();
        j.number("query_start", b.qs);
        j.number("query_end", b.qe);
        j.number("target_start", b.ts);
        j.number("target_end", b.te);
        j.string("strand", b.reverse ? "-" : "+");
        j.key("confidence");
        j.real(b.confidence);
        j.string("block_id", b.id);
        j.end();
        j.key("anchors");
        j.array();
        for (auto a : b.anchors)
            anchor_json(j, a);
        j.end();
        j.end();
    }
    j.end();
    j.key("counters");
    j.object();
    j.number("seeds_discovered", r.counts.seeds);
    j.number("seeds_filtered", r.counts.filtered);
    j.number("candidate_hits", r.counts.hits);
    j.number("anchors_retained", r.counts.anchors);
    j.number("chains_evaluated", r.counts.chains);
    j.number("structural_blocks", r.counts.blocks);
    j.end();
    j.end();
}
}  // namespace standalone::dna
