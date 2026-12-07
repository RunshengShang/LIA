#pragma once
#include <engine/codon_bridge.hpp>
#include <engine/quality_gate.hpp>
#include <engine/ordered_first.hpp>
#include <cstdlib>
#include <iterator>
namespace standalone {
struct LocalHit {
    i64 qs, qe, ts, te, score;
    std::string ops;
};
struct Multiple {
    std::vector<LocalHit> hits;
    i64 cells = 0, unsearched = 0;
};
inline LocalHit first_rectangle(std::string_view q, std::string_view t) {
    int ends[5];
    std::string ops(q.size() + t.size() + 1, 0);
    int n = region_sw(q.data(), q.size(), t.data(), t.size(), 1, ends, ops.data(), ops.size());
    if (n < 0)
        throw std::runtime_error("Regional alignment failed");
    ops.resize(n);
    return {ends[0], ends[1], ends[2], ends[3], ends[4], std::move(ops)};
}
inline Multiple multiple(std::string_view q, std::string_view t, i64 max_hits, i64 budget,
                         std::optional<LocalHit> first = std::nullopt) {
    Multiple out;
    using Rectangle = std::array<i64, 4>;
    std::deque<Rectangle> pending{{0, i64(q.size()), 0, i64(t.size())}};
    std::set<Rectangle> seen;
    i64 skipped = 0;
    while (!pending.empty() && i64(out.hits.size()) < max_hits) {
        auto r = pending.front();
        pending.pop_front();
        auto [a, b, c, d] = r;
        if (std::min(b - a, d - c) < 1 || !seen.insert(r).second)
            continue;
        i64 needed = (b - a) * (d - c);
        if (needed > budget - out.cells) {
            ++skipped;
            continue;
        }
        auto hit =
            first ? std::move(*first) : first_rectangle(q.substr(a, b - a), t.substr(c, d - c));
        first.reset();
        out.cells += needed;
        if (hit.score <= 0)
            continue;
        i64 qs = a + hit.qs, qe = a + hit.qe, ts = c + hit.ts, te = c + hit.te;
        out.hits.push_back({qs, qe, ts, te, hit.score, std::move(hit.ops)});
        pending.push_back({a, qs, c, d});
        pending.push_back({qe, b, c, d});
        pending.push_back({qs, qe, c, ts});
        pending.push_back({qs, qe, te, d});
    }
    out.unsearched = skipped + pending.size();
    return out;
}
struct Region {
    i64 qs, qe, ts, te;
    bool reverse;
};
inline auto region_key(const Region& p) {
    return std::make_tuple(p.qs, p.qe, p.ts, p.te, p.reverse);
}
inline i64 area(const Region& p) {
    return (p.qe - p.qs) * (p.te - p.ts);
}
struct SearchResult {
    RelationPaths raw;
    std::map<std::string, i64> counts;
};
inline SearchResult regional_search(std::string q, std::string t, const RelationPaths& sources,
                                    unsigned threads = 1) {
    for (char& c : q)
        c = upper(c);
    for (char& c : t)
        c = upper(c);
    SearchResult out;
    auto& counts = out.counts;
    counts["source_paths"] = sources.size();
    counts["supported_sources"] = 0;
    std::vector<Region> proposals;
    std::set<decltype(region_key(Region{}))> seen;
    auto add = [&](i64 a, i64 b, i64 c, i64 d, bool reverse) {
        a = std::max<i64>(0, a);
        b = std::min<i64>(q.size(), b);
        c = std::max<i64>(0, c);
        d = std::min<i64>(t.size(), d);
        if (std::min(b - a, d - c) < 16)
            return;
        Region r{a, b, c, d, reverse};
        if (seen.insert(region_key(r)).second)
            proposals.push_back(r);
    };
    RelationPaths supported;
    lia_native::GammaCache gamma;
    for (auto& p : sources) {
        auto e = lia_native::score_evidence(q, t, evidence_path(p), gamma);
        if (!e.valid || e.weighted < std::log(100.))
            continue;
        ++counts["supported_sources"];
        supported.push_back(p);
        for (int direction : {-1, 1}) {
            i64 qb = direction == -1 ? p.qs : p.qe, td = p.reverse ? -direction : direction,
                tb = td == -1 ? p.ts : p.te;
            for (auto [qr, tr] :
                 {std::pair<i64, i64>{512, 512}, {512, 1024}, {1024, 512}, {1024, 1024}})
                add(direction == -1 ? qb - qr : qb - 64, direction == -1 ? qb + 64 : qb + qr,
                    td == -1 ? tb - tr : tb - 64, td == -1 ? tb + 64 : tb + tr, p.reverse);
        }
    }
    std::stable_sort(supported.begin(), supported.end(), [](auto& a, auto& b) {
        return std::tie(a.reverse, a.qs, a.ts) < std::tie(b.reverse, b.qs, b.ts);
    });
    for (std::size_t i = 1; i < supported.size(); ++i) {
        auto& l = supported[i - 1];
        auto& r = supported[i];
        if (l.reverse != r.reverse)
            continue;
        i64 qa = l.qe, qb = r.qs, ta = l.reverse ? r.te : l.te, tb = l.reverse ? l.ts : r.ts;
        if (0 < qb - qa && qb - qa <= 1024 && 0 < tb - ta && tb - ta <= 2048)
            add(qa - 64, qb + 64, ta - 64, tb + 64, l.reverse);
    }
    if (q.size() * t.size() <= 4000000)
        for (bool reverse : {false, true})
            add(0, q.size(), 0, t.size(), reverse);
    std::stable_sort(proposals.begin(), proposals.end(), [](auto a, auto b) {
        return std::make_tuple(a.ts, a.reverse, a.qe - a.qs, a.te - a.ts) <
               std::make_tuple(b.ts, b.reverse, b.qe - b.qs, b.te - b.ts);
    });
    std::map<i64, std::vector<Region>> buckets;
    for (auto p : proposals)
        buckets[(p.qs + p.qe) / 1024].push_back(p);
    std::vector<i64> keys;
    for (auto& [key, rows] : buckets)
        keys.push_back(key);
    if (keys.size() > 384) {
        std::vector<i64> selected;
        for (std::size_t i = 0; i < 384; ++i)
            selected.push_back(keys[i * (keys.size() - 1) / 383]);
        keys = std::move(selected);
    }
    std::vector<Region> regions;
    for (std::size_t depth = 0; regions.size() < 384; ++depth) {
        bool any = false;
        for (auto key : keys)
            if (depth < buckets[key].size()) {
                any = true;
                regions.push_back(buckets[key][depth]);
                if (regions.size() == 384)
                    break;
            }
        if (!any)
            break;
    }
    counts["proposed_regions"] = proposals.size();
    counts["admitted_regions"] = regions.size();
    counts["unscheduled_regions"] = proposals.size() - regions.size();
    counts["dp_cells"] = counts["raw_paths"] = counts["unsearched_rectangles"] = 0;
    const auto reverse_target = dna::reverse_complement(t);
    auto target_view = [&](const Region& r) {
        return std::string_view(r.reverse ? reverse_target : t)
            .substr(r.reverse ? i64(t.size()) - r.te : r.ts, r.te - r.ts);
    };
    OrderedFirst<LocalHit> batch(regions.size(), threads);
    for (std::size_t i = 0; i < regions.size(); ++i) {
        batch.prepare(
            i, 400000000 - counts["dp_cells"], [&](auto j) { return area(regions[j]); },
            [&](auto) { return i64(4000000); },
            [&](auto j) {
                auto r = regions[j];
                return first_rectangle(std::string_view(q).substr(r.qs, r.qe - r.qs),
                                       target_view(r));
            });
        auto r = regions[i];
        i64 remaining = 400000000 - counts["dp_cells"],
            grant = std::min(
                {i64(4000000), remaining, std::max(area(r), remaining / i64(regions.size() - i))});
        if (area(r) > grant)
            continue;
        auto result = multiple(std::string_view(q).substr(r.qs, r.qe - r.qs), target_view(r), 6,
                               grant, batch.take(i));
        counts["dp_cells"] += result.cells;
        counts["unsearched_rectangles"] += result.unsearched;
        for (std::size_t j = 0; j < result.hits.size(); ++j) {
            auto& h = result.hits[j];
            out.raw.push_back({r.qs + h.qs, r.qs + h.qe, r.reverse ? r.te - h.te : r.ts + h.ts,
                               r.reverse ? r.te - h.ts : r.ts + h.te, r.reverse, cigar(h.ops),
                               "region-" + std::to_string(i) + "-" + std::to_string(j)});
            ++counts["raw_paths"];
        }
    }
    // current_full_worker consumes this raw audit pool and the fixed novelty
    // gate below. Its unused standalone regional acceptance pass is omitted.
    return out;
}
inline SearchResult coarse_search(const std::string& q, const std::string& t,
                                  const RelationPaths& paths, unsigned threads = 1) {
    std::map<decltype(region_key(Region{})), Region> regions;
    auto add = [&](i64 a, i64 b, i64 c, i64 d, bool s) {
        Region r{std::max<i64>(0, a), std::min<i64>(q.size(), b), std::max<i64>(0, c),
                 std::min<i64>(t.size(), d), s};
        if (r.qs < r.qe && r.ts < r.te)
            regions.emplace(region_key(r), r);
    };
    for (bool s : {false, true}) {
        RelationPaths anchors;
        for (auto& p : paths)
            if (p.reverse == s && std::min(p.qe - p.qs, p.te - p.ts) >= 128)
                anchors.push_back(p);
        std::stable_sort(anchors.begin(), anchors.end(),
                         [](auto& a, auto& b) { return a.qs < b.qs; });
        auto orient = [&](auto& p) {
            return s ? std::make_pair(i64(t.size()) - p.te, i64(t.size()) - p.ts)
                     : std::make_pair(p.ts, p.te);
        };
        for (std::size_t i = 1; i < anchors.size(); ++i) {
            auto& l = anchors[i - 1];
            auto& r = anchors[i];
            auto [la, lb] = orient(l);
            auto [ra, rb] = orient(r);
            i64 qa = l.qe, qb = r.qs;
            if (32 <= qb - qa && qb - qa <= 16384 && 32 <= ra - lb && ra - lb <= 16384)
                add(qa - 64, qb + 64, lb - 64, ra + 64, s);
        }
        for (auto& p : anchors) {
            auto [ta, tb] = orient(p);
            for (auto [x, y, d] : {std::array<i64, 3>{p.qs, ta, -1}, {p.qe, tb, 1}})
                for (i64 offset : {2048, 6144})
                    add(d < 0 ? x - offset - 2048 : x + offset,
                        d < 0 ? x - offset : x + offset + 2048, d < 0 ? y - 8192 : y - 64,
                        d < 0 ? y + 64 : y + 8192, s);
        }
    }
    std::vector<Region> ordered;
    for (auto& [key, r] : regions)
        ordered.push_back(r);
    std::sort(ordered.begin(), ordered.end(), [](auto a, auto b) {
        return std::make_tuple(area(a), region_key(a)) < std::make_tuple(area(b), region_key(b));
    });
    SearchResult out;
    auto& counts = out.counts;
    counts = {{"proposed", i64(regions.size())}, {"searched", 0}, {"cells", 0}, {"paths", 0}};
    auto reverse = dna::reverse_complement(t);
    OrderedFirst<LocalHit> batch(ordered.size(), threads);
    for (std::size_t index = 0; index < ordered.size(); ++index) {
        batch.prepare(
            index, 256000000 - counts["cells"], [&](auto j) { return area(ordered[j]); },
            [&](auto j) { return std::min(i64(32000000), area(ordered[j]) * 2); },
            [&](auto j) {
                auto r = ordered[j];
                return first_rectangle(
                    std::string_view(q).substr(r.qs, r.qe - r.qs),
                    std::string_view(r.reverse ? reverse : t).substr(r.ts, r.te - r.ts));
            });
        auto r = ordered[index];
        i64 size = area(r);
        if (size > 32000000 || counts["cells"] + size > 256000000)
            continue;
        auto result = multiple(std::string_view(q).substr(r.qs, r.qe - r.qs),
                               std::string_view(r.reverse ? reverse : t).substr(r.ts, r.te - r.ts),
                               3, std::min({i64(32000000), 256000000 - counts["cells"], size * 2}),
                               batch.take(index));
        counts["cells"] += result.cells;
        ++counts["searched"];
        for (auto& h : result.hits) {
            out.raw.push_back({r.qs + h.qs, r.qs + h.qe,
                               r.reverse ? i64(t.size()) - r.ts - h.te : r.ts + h.ts,
                               r.reverse ? i64(t.size()) - r.ts - h.ts : r.ts + h.te, r.reverse,
                               cigar(h.ops), "coarse-gap-" + std::to_string(counts["paths"]++)});
        }
    }
    return out;
}
#include <engine/seeded_rectangles.hpp>
inline SearchResult gap_search(const std::string& q, const std::string& t,
                               const RelationPaths& paths, unsigned threads = 1) {
    std::map<decltype(region_key(Region{})), Region> regions;
    auto add = [&](i64 a, i64 b, i64 c, i64 d, bool s) {
        Region r{std::max<i64>(0, a), std::min<i64>(q.size(), b), std::max<i64>(0, c),
                 std::min<i64>(t.size(), d), s};
        if (std::min(r.qe - r.qs, r.te - r.ts) >= 16)
            regions.emplace(region_key(r), r);
    };
    for (bool s : {false, true}) {
        RelationPaths anchors;
        for (auto& p : paths)
            if (p.reverse == s && p.qe - p.qs >= 32)
                anchors.push_back(p);
        std::stable_sort(anchors.begin(), anchors.end(), [](auto& a, auto& b) {
            return std::tie(a.qs, a.qe) < std::tie(b.qs, b.qe);
        });
        auto orient = [&](auto& p) {
            return s ? std::make_pair(i64(t.size()) - p.te, i64(t.size()) - p.ts)
                     : std::make_pair(p.ts, p.te);
        };
        if (anchors.empty())
            continue;
        for (std::size_t i = 0; i <= anchors.size(); ++i) {
            const RelationPath* l = i ? &anchors[i - 1] : nullptr;
            const RelationPath* r = i < anchors.size() ? &anchors[i] : nullptr;
            i64 a = l ? l->qe : 0, b = r ? r->qs : q.size();
            if (b - a < 16)
                continue;
            std::vector<i64> query_flanks;
            for (i64 x = a; x < std::min(b, a + 16384); x += 512)
                query_flanks.push_back(x);
            // A long structural/nonhomology gap is not globally aligned. Its right
            // homologous flank still needs the same bounded search as the left.
            if (b - a > 16384)
                for (i64 x = std::max(a + 16384, b - 16384); x < b; x += 512)
                    query_flanks.push_back(x);
            for (i64 x : query_flanks) {
                i64 lo = std::max(a, x - 64), hi = std::min(b, x + 768);
                if (l) {
                    i64 tb = orient(*l).second, center = tb + lo - a;
                    add(lo - 32, hi + 32, center - 512, center + hi - lo + 1024, s);
                }
                if (r) {
                    i64 tb = orient(*r).first, center = tb - b + hi;
                    add(lo - 32, hi + 32, center - hi + lo - 1024, center + 512, s);
                }
                if (l && r) {
                    i64 tl = orient(*l).second, tr = orient(*r).first;
                    if (0 < tr - tl && tr - tl <= 32768) {
                        i64 center = tl + (tr - tl) * (lo - a) / std::max<i64>(1, b - a);
                        add(lo - 32, hi + 32, center - 512,
                            center + (hi - lo) * std::max<i64>(1, (tr - tl) / (b - a)) + 1024, s);
                    }
                }
            }
        }
    }
    std::vector<Region> ordered;
    for (auto& [key, r] : regions)
        ordered.push_back(r);
    std::sort(ordered.begin(), ordered.end(), [](auto a, auto b) {
        return std::make_tuple(area(a), region_key(a)) < std::make_tuple(area(b), region_key(b));
    });
    std::map<i64, std::vector<Region>> buckets;
    for (auto r : ordered)
        buckets[(r.qs + r.qe) / 2048].push_back(r);
    std::vector<Region> pending;
    bool any = true;
    for (std::size_t depth = 0; any; ++depth) {
        any = false;
        for (auto& [key, rows] : buckets)
            if (depth < rows.size()) {
                any = true;
                pending.push_back(rows[depth]);
            }
    }
    SearchResult out;
    pending = seeded_rectangles(pending, q, t);
    auto& counts = out.counts;
    counts = {{"proposed", i64(pending.size())}, {"searched", 0}, {"cells", 0}, {"paths", 0}};
    const auto reverse = dna::reverse_complement(t);
    constexpr i64 budget = 48000000, rectangle_limit = 8000000;
    auto size = [&](auto j) { return area(pending[j]); };
    auto full_grant = [&](auto j) { return std::min(rectangle_limit, size(j) * 2); };
    auto query_view = [&](const Region& r) {
        return std::string_view(q).substr(r.qs, r.qe - r.qs);
    };
    auto target_view = [&](const Region& r) {
        return std::string_view(r.reverse ? reverse : t).substr(r.ts, r.te - r.ts);
    };
    std::optional<OrderedFirst<Multiple>> full;
    std::optional<OrderedFirst<LocalHit>> first;
    if (std::getenv("LIA_NO_FULL_GAP_BATCHES") == nullptr)
        full.emplace(pending.size(), threads);
    else
        first.emplace(pending.size(), threads);
    for (std::size_t index = 0; index < pending.size(); ++index) {
        const i64 remaining = budget - counts["cells"];
        if (full) {
            // Only schedule a complete search if all earlier jobs could spend
            // their full grants and this job would still get its own full grant.
            if (full_grant(index) <= remaining)
                full->prepare(
                    index, remaining, [&](auto j) { return std::max(size(j), full_grant(j)); },
                    full_grant,
                    [&](auto j) {
                        const auto& r = pending[j];
                        return multiple(query_view(r), target_view(r), 3, full_grant(j));
                    });
        } else {
            first->prepare(index, remaining, size, full_grant, [&](auto j) {
                const auto& r = pending[j];
                return first_rectangle(query_view(r), target_view(r));
            });
        }
        if (size(index) > rectangle_limit || size(index) > remaining)
            continue;
        const auto& r = pending[index];
        const auto grant = std::min(remaining, full_grant(index));
        auto prepared = full ? full->take(index) : std::optional<Multiple>{};
        auto result = prepared ? std::move(*prepared)
                               : multiple(query_view(r), target_view(r), 3, grant,
                                          first ? first->take(index) : std::optional<LocalHit>{});
        counts["cells"] += result.cells;
        ++counts["searched"];
        for (auto& h : result.hits) {
            out.raw.push_back({r.qs + h.qs, r.qs + h.qe,
                               r.reverse ? i64(t.size()) - r.ts - h.te : r.ts + h.ts,
                               r.reverse ? i64(t.size()) - r.ts - h.ts : r.ts + h.te, r.reverse,
                               cigar(h.ops), "unexplained-" + std::to_string(counts["paths"]++)});
        }
    }
    return out;
}
inline RelationPaths deduplicate(const RelationPaths& paths) {
    std::map<decltype(path_key(RelationPath{})), std::size_t> seen;
    RelationPaths out;
    for (auto& p : paths) {
        auto [it, fresh] = seen.emplace(path_key(p), out.size());
        if (fresh)
            out.push_back(p);
        else
            out[it->second] = p;
    }
    return out;
}
inline RelationPaths novel_gate(const std::string& q, const std::string& t,
                                const RelationPaths& old, const RelationPaths& candidates,
                                bool continuous = false, Value* independent_report = nullptr,
                                bool capture_audit = true) {
    const auto raw = deduplicate(candidates);
    std::vector<lia_native::Path> old_paths, raw_paths;
    for (auto& p : old)
        old_paths.push_back(evidence_path(p));
    for (auto& p : raw)
        raw_paths.push_back(evidence_path(p));
    const double match = std::log(4 * .65), mismatch = std::log(4 * .35 / 3),
                 threshold = std::log(double(2 * q.size() * t.size()));
    auto hits = lia_native::discover_novel(q, t, old_paths, raw_paths, continuous, match, mismatch,
                                           threshold, std::log(2.), std::log(16.));
    RelationPaths accepted;
    for (auto& hit : hits)
        for (auto& p : hit.parts)
            accepted.push_back({p.qs, p.qe, p.ts, p.te, p.reverse, p.cigar, ""});
    if (independent_report)
        accepted = qualify_novel(q, t, old, accepted, *independent_report, capture_audit);
    accepted = deduplicate(accepted);
    for (std::size_t i = 0; i < accepted.size(); ++i)
        accepted[i].id =
            std::string(continuous ? "continuous-novel-" : "novel-likelihood-") + std::to_string(i);
    return accepted;
}
template <class Range> inline RelationPaths compressed(const Range& pairs) {
    RelationPaths paths;
    for (auto p : compress_pairs(pairs))
        paths.push_back({p.qs, p.qe, p.ts, p.te, p.strand != 1, std::to_string(p.qe - p.qs) + "M",
                         "structural-representative-" + std::to_string(paths.size())});
    return paths;
}
inline std::set<Pair> pair_set(const RelationPaths& paths) {
    std::set<Pair> pairs;
    for (auto& p : paths) {
        auto hint = pairs.end();
        dna::runs(p, [&](i64 q, i64 v, i64 n, char op) {
            if (op == 'I' || op == 'D')
                return;
            for (i64 i = 0; i < n; ++i) {
                hint =
                    pairs.insert(hint, {q + i, p.reverse ? -v - 1 - i : v + i, p.reverse ? 1 : 0});
                ++hint;
            }
        });
    }
    return pairs;
}
class FrozenSelection {
    std::vector<Pair> pairs_;
    std::unordered_set<i64> used_query_, used_target_;
    RelationPaths paths_;

  public:
    explicit FrozenSelection(const RelationPaths& old) {
        for (const auto& path : old) {
            dna::runs(path, [&](i64 query, i64 target, i64 length, char op) {
                if (op == 'I' || op == 'D')
                    return;
                for (i64 offset = 0; offset < length; ++offset)
                    pairs_.push_back({query + offset,
                                      path.reverse ? -target - 1 - offset : target + offset,
                                      path.reverse ? 1 : 0});
            });
        }
        std::sort(pairs_.begin(), pairs_.end());
        pairs_.erase(std::unique(pairs_.begin(), pairs_.end()), pairs_.end());
        used_query_.reserve(pairs_.size());
        used_target_.reserve(pairs_.size());
        for (const auto& pair : pairs_) {
            used_query_.insert(pair.q);
            used_target_.insert(pair.t);
        }
        paths_ = compressed(pairs_);
    }

    RelationPaths append(const RelationPaths& extras) {
        std::vector<Pair> pending;
        std::unordered_set<i64> pending_query, pending_target;
        for (const auto& path : extras) {
            dna::runs(path, [&](i64 query, i64 target, i64 length, char op) {
                if (op == 'I' || op == 'D')
                    return;
                for (i64 offset = 0; offset < length; ++offset) {
                    const i64 x = query + offset,
                              y = path.reverse ? -target - 1 - offset : target + offset;
                    if (used_query_.count(x) || used_target_.count(y) || pending_query.count(x) ||
                        pending_target.count(y))
                        continue;
                    pending.push_back({x, y, path.reverse ? 1 : 0});
                    pending_query.insert(x);
                    pending_target.insert(y);
                }
            });
        }
        if (pending.empty())
            return paths_;

        std::sort(pending.begin(), pending.end());
        std::vector<Pair> merged;
        merged.reserve(pairs_.size() + pending.size());
        std::merge(pairs_.begin(), pairs_.end(), pending.begin(), pending.end(),
                   std::back_inserter(merged));
        auto updated = compressed(merged);
        // Parse and compress the complete append before changing persistent state.
        used_query_.reserve(used_query_.size() + pending_query.size());
        used_target_.reserve(used_target_.size() + pending_target.size());
        used_query_.merge(pending_query);
        used_target_.merge(pending_target);
        pairs_.swap(merged);
        paths_ = std::move(updated);
        return paths_;
    }
};

inline RelationPaths frozen_append(const RelationPaths& old, const RelationPaths& extras) {
    FrozenSelection selected(old);
    return selected.append(extras);
}
}  // namespace standalone
