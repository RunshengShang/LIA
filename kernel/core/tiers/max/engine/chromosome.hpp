#pragma once
#include <engine/exact_joins.hpp>
// Coarse, strand-aware spaced seeds nominate chromosome segments. Dense local
// DNA seeds and the existing reciprocal exon graph then resolve each segment.
namespace standalone::chromosome {
constexpr int tile_size = 16384;
struct Tile {
    int qbin, tbin;
    bool reverse;
    bool operator<(const Tile& other) const {
        return std::tie(qbin, tbin, reverse) < std::tie(other.qbin, other.tbin, other.reverse);
    }
};
struct Support {
    int weight = 0, last = -1000000, sites = 0, diagonal = 0, strongest = 0;
};
inline int base(char c) {
    switch (c) {
    case 'A':
        return 0;
    case 'C':
        return 1;
    case 'G':
        return 2;
    case 'T':
        return 3;
    default:
        return -1;
    }
}
inline uint32_t spaced_key(uint64_t word) {
    return (word & 255) | ((word >> 2) & 0xff00) | ((word >> 6) & 0x3f0000) |
           ((word >> 12) & 0xfc00000);
}
template <class F> inline void scan(std::string_view s, int span, int stride, F consume) {
    uint64_t word = 0;
    int valid = 0;
    for (int i = 0; i < int(s.size()); ++i) {
        int b = base(s[i]);
        if (b < 0) {
            valid = 0;
            word = 0;
            continue;
        }
        word = (word << 2) | unsigned(b);
        ++valid;
        int pos = i + 1 - span;
        if (valid >= span && pos % stride == 0)
            consume(pos, span == 20 ? spaced_key(word) : uint32_t(word & ((1u << (2 * span)) - 1)));
    }
}
inline int sub(char a, char b) {
    return a == b && base(a) >= 0 ? 2 : -3;
}
#if defined(__SSE2__)
#include <engine/flank_blocks.hpp>
#endif
struct Segment {
    int q, t, length, score;
};
struct OrientedSegment {
    Segment segment;
    bool reverse;
};
inline Segment ungapped(std::string_view q, std::string_view t, int x, int y, int k,
                        bool exact = false) {
    int score = 2 * k;
    if (!exact && k == 20) {
        for (int i : {3, 4, 5, 9, 10, 15})
            score -= 5 * (q[x + i] != t[y + i]);
    } else if (!exact) {
        score = 0;
        for (int i = 0; i < k; ++i)
            score += sub(q[x + i], t[y + i]);
    }
    auto flank = [&](int i, int j, int step) {
        int sum = 0, best = 0, extent = 0;
        int n = 1;
#if defined(__SSE2__)
        const int available =
            step > 0 ? std::min(int(q.size()) - i, int(t.size()) - j) : std::min(i, j) + 1;
        while (available - n + 1 >= 8) {
            int shift = step < 0 ? -7 : 0;
            auto mask = flank_mask(q.data() + i + shift, t.data() + j + shift);
            const auto& block = flank_blocks[step < 0][mask];
            bool stop = sum + block.lowest < best - 14 || block.drawdown > 14;
            if (sum + block.highest > best) {
                best = sum + block.highest;
                extent = n - 1 + block.earliest;
            }
            if (stop)
                return std::make_pair(best, extent);
            sum += block.sum;
            i += 8 * step;
            j += 8 * step;
            n += 8;
        }
#endif
        for (; i >= 0 && j >= 0 && i < int(q.size()) && j < int(t.size());
             i += step, j += step, ++n) {
            sum += sub(q[i], t[j]);
            if (sum > best) {
                best = sum;
                extent = n;
            }
            if (sum < best - 14)
                break;
        }
        return std::make_pair(best, extent);
    };
    auto l = flank(x - 1, y - 1, -1), r = flank(x + k, y + k, 1);
    return {x - l.second, y - l.second, k + l.second + r.second, score + l.first + r.first};
}
struct WordIndex {
    std::vector<int> head, next;
    std::vector<uint32_t> keys;
    std::vector<unsigned char> counts;
    int stride;
    unsigned mask;
    WordIndex(std::string_view q, int span, int step, unsigned bits)
        : head(1u << bits, -1), next(q.size() / step + 1, -1), keys(next.size()),
          counts(head.size()), stride(step), mask(head.size() - 1) {
        scan(q, span, step, [&](int x, uint32_t key) {
            unsigned bucket = hash(key);
            int slot = x / step;
            next[slot] = head[bucket];
            head[bucket] = slot;
            keys[slot] = key;
            if (counts[bucket] < 255)
                ++counts[bucket];
        });
    }
    unsigned hash(uint32_t key) const {
        return ((key ^ (key >> 13)) * 2654435761u) & mask;
    }
};
#include <engine/seed_runs.hpp>
#include <engine/coarse_buckets.hpp>
struct RunViews {
    const SeedRuns *forward_q, *reverse_q, *forward_t, *reverse_t;
    const SeedRuns& operator[](size_t i) const {
        const SeedRuns* spans[] = {forward_q, reverse_q, forward_t, reverse_t};
        return *spans[i];
    }
};
#include <engine/tile_votes.hpp>
inline std::map<Tile, Support>
discover(const std::string& q, const std::string& t, const std::string& rc, const SeedViews& masks,
         const RunViews* runs, size_t& total, std::vector<OrientedSegment>* segments = nullptr,
         std::optional<CoarseBuckets>* cached = nullptr, unsigned threads = 1) {
    unsigned bits = 12;
    while (bits < 24 && (1u << bits) < q.size() / 4)
        ++bits;
    std::optional<CoarseBuckets> local_index;
    auto& storage = cached ? *cached : local_index;
    if (!storage)
        storage.emplace(masks.q, bits, runs ? &(*runs)[0] : nullptr);
    const auto& index = *storage;
    std::array<std::map<Tile, Support>, 2> result;
    std::array<size_t, 2> counts{};
    std::vector<OrientedSegment> reverse_hits;
    lia_parallel::strands(threads, [&](bool rev) {
        TileVoteAccumulator votes(q.size(), t.size());
        const auto& s = rev ? rc : t;
        std::unordered_map<int, int> covered;
        index.visit(rev ? masks.tr : masks.t, runs ? &(*runs)[2 + rev] : nullptr,
                    [&](int x, int y) {
                        int diag = y - x;
                        auto seen = covered.find(diag);
                        if (seen != covered.end() && seen->second >= y + 20)
                            return;
                        auto h = ungapped(q, s, x, y, 20);
                        if (h.score < 48)
                            return;
                        covered[diag] = h.t + h.length;
                        if (segments)
                            (rev ? reverse_hits : *segments).push_back({h, rev});
                        int mid = h.length / 2;
                        auto& v = votes[{(h.q + mid) / tile_size, (h.t + mid) / tile_size, rev}];
                        if (h.t + mid - v.last < 28)
                            return;
                        v.last = h.t + mid;
                        v.weight += std::min(180, h.score);
                        ++v.sites;
                        if (h.score > v.strongest) {
                            v.strongest = h.score;
                            v.diagonal = diag;
                        }
                    });
        result[rev] = votes.qualifying(counts[rev]);
    });
    if (segments)
        segments->insert(segments->end(), reverse_hits.begin(), reverse_hits.end());
    total = counts[0] + counts[1];
    result[0].merge(result[1]);
    return std::move(result[0]);
}
// Place each query tile using collinear evidence from independent neighbouring
// tiles. A single repeat can create many local votes but rarely preserves the
// same offset across chromosome neighbourhoods on both axes.
inline uint64_t location(int q, int t, bool reverse) {
    return (uint64_t(uint32_t(q)) << 32) | (uint64_t(uint32_t(t)) << 1) | unsigned(reverse);
}
inline std::map<int, std::pair<Tile, Support>> corridors(const std::map<Tile, Support>& votes,
                                                         int length) {
    std::unordered_map<uint64_t, int> weights;
    for (const auto& [k, v] : votes)
        if (v.sites >= 2 || v.strongest >= 90)
            weights.emplace(location(k.qbin, k.tbin, k.reverse), v.weight);
    struct Placement {
        Tile tile{};
        int score = 0;
    };
    std::map<int, Placement> qbest, tbest;
    auto physical = [&](Tile k) {
        int middle = std::min(length - 1, k.tbin * tile_size + tile_size / 2);
        return (k.reverse ? length - 1 - middle : middle) / tile_size;
    };
    for (const auto& [k, v] : votes) {
        if (v.sites < 2 && v.strongest < 90)
            continue;
        int score = v.weight, neighbours = 0;
        for (int offset : {-4, -2, -1, 1, 2, 4}) {
            if (k.qbin + offset < 0)
                continue;
            int weight = 0;
            for (int shift = -1; shift <= 1; ++shift) {
                int target = k.tbin + offset + shift;
                if (target < 0)
                    continue;
                auto it = weights.find(location(k.qbin + offset, target, k.reverse));
                if (it != weights.end())
                    weight = std::max(weight, it->second);
            }
            neighbours += weight > 0;
            score += weight / (1 + std::abs(offset) / 2);
        }
        if (neighbours < 2 && v.sites < 4)
            continue;
        auto& q = qbest[k.qbin];
        auto& t = tbest[physical(k)];
        if (score > q.score)
            q = {k, score};
        if (score > t.score)
            t = {k, score};
    }
    std::map<int, std::pair<Tile, Support>> selected;
    for (const auto& [i, p] : qbest) {
        const Tile k = p.tile;
        auto other = tbest.at(physical(k)).tile;
        if (k.reverse != other.reverse || std::abs(k.qbin - other.qbin) > 1)
            continue;
        selected.emplace(i, std::make_pair(k, votes.at(k)));
    }
    auto result = selected;
    // Fill gaps bracketed by consistent placements, distributing the work by
    // local span instead of capping the total number of windows per chromosome.
    if (!selected.empty())
        for (auto prev = selected.begin(), it = std::next(prev); it != selected.end();
             prev = it++) {
            auto [a, left] = prev->second;
            auto [b, right] = it->second;
            int distance = b.qbin - a.qbin;
            if (a.reverse != b.reverse || distance < 2 || distance > 16 ||
                std::abs(right.diagonal - left.diagonal) > distance * tile_size / 3)
                continue;
            for (int k = 1; k < distance; ++k) {
                Support middle;
                middle.diagonal =
                    left.diagonal + int(int64_t(right.diagonal - left.diagonal) * k / distance);
                Tile tile{a.qbin + k, a.tbin + k, a.reverse};
                result.emplace(tile.qbin, std::make_pair(tile, middle));
            }
        }
    return result;
}
struct Match {
    int q, t;
    bool rev;
    int merit;
    std::string ops;
    bool codon_supported = false;
};
inline void local_dna(std::string_view q, std::string_view t, int qo, int to, bool rev,
                      std::vector<Match>& matches, SeedWindow seed, int k = 9,
                      bool residual = false) {
    unsigned bits = 16;
    if (residual) {
        bits = 8;
        while (bits < 16 && (1u << bits) < q.size() * 4)
            ++bits;
    }
    WordIndex index(seed.q, k, 2, bits);
    std::vector<int> covered(q.size() + t.size() + 1, -1);
    std::vector<Segment> seeds;
    scan(seed.t, k, 1, [&](int y, uint32_t key) {
        unsigned b = index.hash(key);
        if (index.counts[b] > 20)
            return;
        for (int slot = index.head[b]; slot >= 0; slot = index.next[slot]) {
            if (index.keys[slot] != key)
                continue;
            int x = slot * 2, diag = y - x;
            int& last = covered[int(q.size()) + diag];
            if (last >= y + k)
                continue;
            auto h = ungapped(q, t, x, y, k, true);
            if (h.score < (residual && k == 7 ? 25 : 32))
                continue;
            last = h.t + h.length;
            seeds.push_back(h);
        }
    });
    std::sort(seeds.begin(), seeds.end(), [](const auto& a, const auto& b) {
        return std::tie(a.score, a.length, a.q, a.t) > std::tie(b.score, b.length, b.q, b.t);
    });
    std::vector<int> paired(q.size(), -1);
    lia_fill_budget::Window fill_budget(q.size(), t.size());
    for (const auto& h : seeds) {
        int mid = h.length / 2;
        if (paired[h.q + mid] == h.t + mid)
            continue;
        if (!fill_budget.allow())
            break;
        auto l = collinear::flank(q.substr(0, h.q), t.substr(0, h.t), true);
        auto r = collinear::flank(q.substr(h.q + h.length), t.substr(h.t + h.length), false);
        int x = h.q - l.nq, y = h.t - l.nt;
        std::string ops = l.ops + std::string(h.length, 'M') + r.ops;
        int score = 0;
        char prev = 0;
        for (char op : ops) {
            if (op == 'M' || op == '=' || op == 'X') {
                score += sub(q[x], t[y]);
                ++x;
                ++y;
            } else {
                score -= prev == op ? 1 : 7;
                x += op == 'I';
                y += op == 'D';
            }
            prev = op;
        }
        // Evaluate the returned trace in the same substitution model that
        // extended it. A transition-rich flank can otherwise cancel its seed.
        int hoxd = l.score + r.score;
        for (int i = 0; i < h.length; ++i)
            hoxd += competitive::substitution(q[h.q + i], t[h.t + i]);
        if (hoxd < (residual && k == 7 ? 1850 : 2600) && score < (residual && k == 7 ? 35 : 46))
            continue;
        score = std::max(score, hoxd / 42);
        x = h.q - l.nq;
        y = h.t - l.nt;
        matches.push_back({qo + x, to + y, rev, score, std::move(ops)});
        for (char op : matches.back().ops) {
            if (op != 'I' && op != 'D')
                paired[x] = y;
            x += op != 'D';
            y += op != 'I';
        }
    }
}
#include <engine/alternate.hpp>
#include <engine/firstpass_select.hpp>
inline RelationPaths select(std::vector<Match>& hits, int nq, int nt, std::vector<bool> qu = {},
                            std::vector<bool> tu = {}) {
    if (hits.empty())
        return {};
    qu.resize(nq);
    tu.resize(nt);
    RelationPaths paths;
    auto choose = [&](const Match& h, std::string& ops) {
        bool clipped = false;
        int x = h.q, y = h.t, bq = -1, bt = -1, lastq = 0, lastt = 0;
        auto finish = [&]() {
            if (bq >= 0) {
                while (!ops.empty() && (ops.back() == 'I' || ops.back() == 'D'))
                    ops.pop_back();
                int minimum = h.codon_supported ? 1 : 12;
                if (lastq - bq >= minimum && lastt - bt >= minimum) {
                    int u = bq, v = bt;
                    for (char op : ops) {
                        if (op != 'D' && op != 'I') {
                            qu[u] = true;
                            tu[h.rev ? nt - 1 - v : v] = true;
                        }
                        u += op != 'D';
                        v += op != 'I';
                    }
                    paths.push_back({bq, lastq, h.rev ? nt - lastt : bt, h.rev ? nt - bt : lastt,
                                     h.rev, cigar(ops), "tile-" + std::to_string(paths.size())});
                }
            }
            ops.clear();
            bq = -1;
        };
        for (char op : h.ops) {
            if (op == 'I' || op == 'D') {
                if (bq >= 0)
                    ops += op;
                x += op == 'I';
                y += op == 'D';
                continue;
            }
            int ty = h.rev ? nt - 1 - y : y;
            if (qu[x] || tu[ty]) {
                clipped = true;
                finish();
            } else {
                if (bq < 0) {
                    bq = x;
                    bt = y;
                }
                ops += 'M';
                lastq = x + 1;
                lastt = y + 1;
            }
            ++x;
            ++y;
        }
        finish();
        if (clipped && active_alternates)
            active_alternates->consider(h);
    };
    std::string ops;
    visit_firstpass_hits(hits, [&](const Match& h) { choose(h, ops); });
    return paths;
}
#include <engine/chromosome_bridges.hpp>
#include <engine/translated_islands.hpp>
#include <engine/residual_intervals.hpp>
#include <engine/corridor_rescue.hpp>
#include <engine/open_regions.hpp>
// Short conserved islands need not define the best chromosome-scale placement.
// Let an island compete on both physical axes at its own scale before extension.
inline int island_refinement(const std::string& q, const std::string& t, const std::string& rc,
                             std::vector<OrientedSegment>& candidates,
                             const std::vector<Rectangle>& rectangles, std::vector<Match>& hits,
                             std::vector<Rectangle>& secondary) {
    constexpr int bin = 96;
    constexpr int cell = 384;
    std::vector<int> query_peak(q.size() / bin + 1), target_peak(t.size() / bin + 1);
    std::unordered_map<uint64_t, int> fine;
    std::map<std::pair<int, bool>, std::vector<Rectangle>> local;
    for (const auto& r : rectangles)
        for (int k = r.qs / tile_size; k <= (r.qe - 1) / tile_size; ++k)
            local[{k, r.rev}].push_back(r);
    auto physical = [&](const OrientedSegment& s) {
        int y = s.segment.t + s.segment.length / 2;
        return s.reverse ? int(t.size()) - 1 - y : y;
    };
    for (const auto& s : candidates) {
        const auto& h = s.segment;
        int& a = query_peak[(h.q + h.length / 2) / bin];
        int& b = target_peak[physical(s) / bin];
        a = std::max(a, h.score);
        b = std::max(b, h.score);
        int& evidence =
            fine[location((h.q + h.length / 2) / cell, (h.t + h.length / 2) / cell, s.reverse)];
        evidence = std::max(evidence, h.score);
    }
    struct Cluster {
        unsigned query_cells = 0, target_cells = 0;
        int diagonal = 0, score = 0;
    };
    std::map<std::tuple<int, int, bool>, Cluster> clusters;
    int extended = 0;
    for (const auto& s : candidates) {
        const auto& h = s.segment;
        int x = h.q + h.length / 2, y = h.t + h.length / 2;
        int peak = std::max(query_peak[x / bin], target_peak[physical(s) / bin]);
        if (h.score * 2 < peak)
            continue;
        auto scope = local.find({x / tile_size, s.reverse});
        if (scope != local.end() &&
            std::any_of(scope->second.begin(), scope->second.end(), [&](const Rectangle& r) {
                return r.qs <= x && x < r.qe && r.ts <= y && y < r.te;
            }))
            continue;
        int support = 0, left = 0, right = 0;
        for (int offset : {-4, -2, -1, 1, 2, 4}) {
            if (x / cell + offset < 0)
                continue;
            int best = 0;
            for (int drift = -1; drift <= 1; ++drift) {
                int target = y / cell + offset + drift;
                if (target < 0 || target == y / cell)
                    continue;
                auto it = fine.find(location(x / cell + offset, target, s.reverse));
                if (it != fine.end())
                    best = std::max(best, it->second);
            }
            if (best >= 55) {
                support += std::min(100, best);
                if (offset < 0)
                    ++left;
                else
                    ++right;
            }
        }
        bool linked = (left && right) || std::max(left, right) >= 2;
        if (!linked && (h.score < 58 || h.score * 10 < 9 * peak))
            continue;
        if (linked && h.score * 3 >= 2 * peak) {
            auto& cluster = clusters[{x / 4096, (y - x) / 4096, s.reverse}];
            cluster.query_cells |= 1u << ((x % 4096) / 384);
            cluster.target_cells |= 1u << ((y / cell) % 16);
            if (h.score > cluster.score) {
                cluster.score = h.score;
                cluster.diagonal = y - x;
            }
        }
        auto qa = std::string_view(q), ta = std::string_view(s.reverse ? rc : t);
        auto l = collinear::flank(qa.substr(0, h.q), ta.substr(0, h.t), true);
        auto r = collinear::flank(qa.substr(h.q + h.length), ta.substr(h.t + h.length), false);
        hits.push_back({h.q - l.nq, h.t - l.nt, s.reverse, h.score + std::min(90, support / 5),
                        l.ops + std::string(h.length, 'M') + r.ops});
        ++extended;
    }
    for (const auto& [key, cluster] : clusters) {
        if (__builtin_popcount(cluster.query_cells) < 3 ||
            __builtin_popcount(cluster.target_cells) < 3)
            continue;
        auto [qb, db, rev] = key;
        int qs = std::max(0, qb * 4096 - 768), qe = std::min(int(q.size()), (qb + 1) * 4096 + 768);
        int ts = std::max(0, qs + cluster.diagonal - 2048),
            te = std::min(int(t.size()), qe + cluster.diagonal + 2048);
        if (qs < qe && ts < te)
            secondary.push_back({qs, qe, ts, te, rev});
    }
    return extended;
}
#include <engine/supported_bands.hpp>
#include <engine/firstpass_bridges.hpp>
#include <engine/fixed_extension.hpp>
#include <engine/anchored_windows.hpp>
struct BatchPair {
    const std::string &qr, &tr;
    const RunViews* runs;
    std::optional<CoarseBuckets>& nucleotide_index;
    std::optional<QueryPeptides>& peptide_index;
    TargetSamples* target_samples;
    bool last_target;
    bool lazy_qrc = false;
};
inline Value align(const std::string& q, const std::string& t, unsigned threads, Timings& timings,
                   const SeedViews& masks, RelationPaths& output_paths,
                   BatchPair* batch = nullptr) {
    std::string local_rc, local_qr;
    if (!batch) {
        local_rc = competitive::revcomp(t);
        local_qr = competitive::revcomp(q);
    }
    const auto& rc = batch ? batch->tr : local_rc;
    const auto& qr = batch ? batch->qr : local_qr;
    std::optional<std::array<SeedRuns, 4>> owned_runs;
    std::optional<RunViews> local_views;
    const RunViews* runs = batch ? batch->runs : nullptr;
    timings.run("seed_run_index", [&] {
        if (!batch && !std::getenv("LIA_REFERENCE_SCAN")) {
            SeedRuns qrun(masks.q), trun(masks.t);
            auto qr = qrun.reflected(q.size()), tr = trun.reflected(t.size());
            auto& axes = owned_runs.emplace(std::array<SeedRuns, 4>{
                std::move(qrun), std::move(qr), std::move(trun), std::move(tr)});
            local_views.emplace(RunViews{&axes[0], &axes[1], &axes[2], &axes[3]});
            runs = &*local_views;
        }
    });
    AlternatePlacements alternate{q, t, rc, {}, {}};
    AlternateScope alternate_scope(alternate);
    size_t raw_tile_count = 0;
    std::map<Tile, Support> votes;
    std::vector<OrientedSegment> islands;
    timings.run("chromosome_seed_map", [&] {
        votes = discover(q, t, rc, masks, runs, raw_tile_count, &islands,
                         batch ? &batch->nucleotide_index : nullptr, threads);
    });
    if (batch && batch->last_target)
        batch->nucleotide_index.reset();
    std::map<int, std::pair<Tile, Support>> regions;
    timings.run("reciprocal_tile_chaining", [&] { regions = corridors(votes, t.size()); });
    std::vector<Match> hits;
    int windows = 0, exon_windows = 0;
    auto rectangles = neighbourhoods(regions, q.size(), t.size());
    votes.clear();
    regions.clear();
    auto refine = [&](const Rectangle& rect, std::vector<Match>& hits) {
        SeedViews private_masks(masks.q, masks.t, masks.tr, masks.qr);
        private_masks.packed_q = masks.packed_q;
        private_masks.packed_t = masks.packed_t;
        const auto [qs, qe, ts, te, rev] = rect;
        const auto& target = rev ? rc : t;
        auto seed = private_masks.window(qs, qe - qs, ts, te - ts, rev);
        auto qa = q.substr(qs, qe - qs), ta = target.substr(ts, te - ts);
        timings.run("local_nucleotide_refinement",
                    [&] { local_dna(qa, ta, qs, ts, rev, hits, seed); });
        timings.run("regional_peptide_graph", [&] {
            protein_splice::OrfMemo memo(qa, ta);
            auto graph = exon_graph::regional_model(qa, ta, seed);
            for (const auto& node : graph.nodes) {
                if (node.syn < 2 || node.identical < 8)
                    continue;
                auto points = node.pairs;
                std::sort(points.begin(), points.end());
                for (const auto& path : competitive_paths(points)) {
                    if (path.reverse)
                        continue;
                    int count = 0;
                    std::string ops;
                    for (char c : path.cigar) {
                        if (c >= '0' && c <= '9') {
                            count = 10 * count + c - '0';
                        } else {
                            ops.append(count, c);
                            count = 0;
                        }
                    }
                    hits.push_back({int(qs + path.qs), int(ts + path.ts), rev,
                                    145 + node.score + std::min(40, 2 * node.syn), std::move(ops),
                                    true});
                }
            }
        });
    };
    lia_parallel::windows(rectangles, threads, hits, refine);
    int extended_islands = 0;
    std::vector<Rectangle> secondary;
    timings.run("reciprocal_island_refinement", [&] {
        extended_islands = island_refinement(q, t, rc, islands, rectangles, hits, secondary);
    });
    std::vector<OrientedSegment>().swap(islands);
    lia_parallel::windows(secondary, threads, hits, refine);
    windows = rectangles.size() + secondary.size();

    std::array<RelationPaths, 2> short_peptides;
    timings.run("translated_island_search", [&] {
        exon_windows = translated_islands(q, t, rc, hits, short_peptides, qr, masks, runs,
                                          batch ? &batch->peptide_index : nullptr,
                                          batch ? batch->target_samples : nullptr, threads,
                                          batch && batch->lazy_qrc);
    });
    RelationPaths paths;
    timings.run("capacity_one_selection", [&] { paths = select(hits, q.size(), t.size()); });
    if (batch && batch->last_target)
        batch->peptide_index.reset();
    std::vector<Match>().swap(hits);
    int bridge_bp = 0;
    timings.run("anchored_gap_alignment", [&] { bridge_bp = fill_bridges(paths, q, t, rc); });
    int residual_windows = 0;
    timings.run("residual_interval_alignment",
                [&] { residual_windows = residual_intervals(paths, q, t, rc, masks); });
    size_t open_region_blocks = 0;
    timings.run("open_region_search", [&] {
        open_region_blocks = open_region_search(paths, q, t, rc, rectangles, secondary, masks, qr,
                                                threads, batch && batch->lazy_qrc);
    });
    auto result = Value::object({
        {"seed_scan", runs ? "clear_runs" : "reference"},
        {"seed_mask", "uppercase_acgt_only"},
        {"open_region_blocks", open_region_blocks},
        {"residual_windows", residual_windows},
        {"bridge_bp", bridge_bp},
        {"schema_version", "lia-native-complete-1"},
        {"algorithm_variant", "LIA1.0.0"},
        {"complete_alignment", true},
        {"algorithm_frozen", true},
        {"execution_route", "chromosome_local_refinement"},
        {"threads", threads},
        {"lengths", Value::object({{"query", q.size()}, {"target", t.size()}})},
        {"candidate_tiles", raw_tile_count},
        {"refined_tiles", windows},
        {"translated_islands", exon_windows},
        {"refined_islands", extended_islands},
        {"secondary_regions", secondary.size()},
    });
    for (auto& p : alternate.paths)
        paths.push_back(std::move(p));
    RelationPaths{}.swap(alternate.paths);
    alternate.seen.clear();
    const bool audit_rescue = native_alignment::mode != native_alignment::Mode::legacy &&
                              std::getenv("LIA_COMPARISON_METADATA");
    if (native_alignment::mode == native_alignment::Mode::band) {
        const size_t initial = paths.size();
        native_alignment::BandCounts counts;
        native_alignment::CountBands collect(audit_rescue ? &counts : nullptr);
        timings.run("supported_band_search",
                    [&] { supported_band_search(paths, q, t, rc, threads); });
        if (audit_rescue) {
            size_t reverse = 0;
            for (size_t i = initial; i < paths.size(); ++i)
                reverse += paths[i].reverse;
            result["window_rescue"] =
                Value::object({{"stage", "native_supported_band"},
                               {"input_rows", initial},
                               {"windows_forward", counts.windows[0]},
                               {"windows_reverse", counts.windows[1]},
                               {"proposals_forward", counts.proposals[0]},
                               {"proposals_reverse", counts.proposals[1]},
                               {"accepted_forward", paths.size() - initial - reverse},
                               {"accepted_reverse", reverse}});
        }
    }
#if LIA_HAVE_ANCHORED_WINDOWS
    else if (native_alignment::mode == native_alignment::Mode::windows) {
        timings.run("double_anchor_windows", [&] {
            auto info = anchored_windows::apply(paths, q, t, rc);
            if (audit_rescue) {
                info["stage"] = "paired_gap_windows";
                result["window_rescue"] = std::move(info);
            }
        });
    }
#endif
    else if (native_alignment::mode == native_alignment::Mode::legacy) {
        if (const char* disable = std::getenv("LIA_DISABLE_BAND_SEARCH");
            !disable || *disable != '1')
            timings.run("supported_band_search",
                        [&] { supported_band_search(paths, q, t, rc, threads); });
    }
    timings.run("two_sided_gap_refinement", [&] { gap_refinement::refine(paths, q, t, rc); });
    timings.run("copy_flank_refinement", [&] { lia_flanks::refine(paths, q, t, rc); });
    timings.run("exact_anchored_joins", [&] {
        exact_joins::recover(paths, q, t, rc, [&](bool rev, int x, int y, int n) {
            auto mask = masks.window(x, n, y, n, rev);
            return mask.q.find_first_not_of("ACGT") == std::string_view::npos &&
                   mask.t.find_first_not_of("ACGT") == std::string_view::npos;
        });
    });
    if (const char* v = std::getenv("LIA_OBSERVED_PATHS"))
        timings.run("observed_path_selection", [&] {
            if (*v == '3')
                lia_observed::select_by_locus(paths);
            else if (*v == '2')
                lia_observed::select_indexed(paths, threads);
            else
                lia_observed::select(paths);
        });
    // Strong paths have completed competition and refinement. Append the verified
    // candidates in strand order before the existing geometry/CIGAR duplicate check.
    for (auto& strand : short_peptides)
        for (auto& path : strand)
            paths.push_back(std::move(path));
    const size_t final_duplicates = lia_exact_records::select(paths, threads);
    if (audit_rescue)
        result["duplicates_removed_by_final_exact_selection"] = final_duplicates;
    if (lia_search::coverage)
        timings.run("anchored_firstpass_extension",
                    [&] { firstpass_bridges::extend(paths, q, t, rc); });
#if LIA_HAVE_FIXED_EXTENSION
    if (native_alignment::mode == native_alignment::Mode::fixed) {
        timings.run("fixed_extension_end_extension", [&] {
            auto info = fixed_extension::apply(paths, q, t, rc, masks);
            if (audit_rescue) {
                info["stage"] = "fixed_after_selection";
                result["window_rescue"] = std::move(info);
            }
        });
    }
#endif
    if (audit_rescue && native_alignment::mode == native_alignment::Mode::none)
        result["window_rescue"] = Value::object({{"stage", "none"}, {"rows", paths.size()}});
    output_paths = std::move(paths);
    return result;
}
}  // namespace standalone::chromosome
