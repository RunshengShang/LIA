#pragma once
#include <engine/regional.hpp>
#include <chrono>
#include <cstdlib>
#include <optional>

extern "C" int lia_anchored_dp(const char*, int, const char*, int, int, int*, char*, int);

namespace standalone {
namespace rescue {
inline const bool reuse_anchor_tables = std::getenv("LIA_NO_EXACT_PIPELINE") == nullptr;
struct Config {
    i64 anchor_min = 24;
    double anchor_identity = .70;
    i64 flank = 24, boundary_pairs = 8, max_gap = 4096, max_neighbors = 8, extension_radius = 768;
    i64 min_novel_slots = 2, max_window_cells = 4000000, max_cells = 128000000, max_regions = 2048;
    i64 minimum_gain = 4, fragmentation_cost = 4;
    double entropy_min = 1.2;
};
inline Value config_value(const Config& c) {
    return Value::object({{"anchor_min", c.anchor_min},
                          {"anchor_identity", c.anchor_identity},
                          {"flank", c.flank},
                          {"boundary_pairs", c.boundary_pairs},
                          {"max_gap", c.max_gap},
                          {"max_neighbors", c.max_neighbors},
                          {"extension_radius", c.extension_radius},
                          {"min_novel_slots", c.min_novel_slots},
                          {"max_window_cells", c.max_window_cells},
                          {"max_cells", c.max_cells},
                          {"max_regions", c.max_regions},
                          {"minimum_gain", c.minimum_gain},
                          {"fragmentation_cost", c.fragmentation_cost},
                          {"entropy_min", c.entropy_min}});
}
inline int sub(char a, char b) {
    if (base(a) < 0 || base(b) < 0)
        return -1000000;
    if (a == b)
        return 2;
    return ((a == 'A' && b == 'G') || (a == 'G' && b == 'A') || (a == 'C' && b == 'T') ||
            (a == 'T' && b == 'C'))
               ? -1
               : -2;
}
inline double entropy(std::string_view sequence) {
    // Counter keeps first-occurrence order. Retain it for literal anchor slices.
    std::array<i64, 256> counts{};
    std::vector<unsigned char> order;
    for (unsigned char c : sequence) {
        if (!counts[c])
            order.push_back(c);
        ++counts[c];
    }
    double result = 0.;
    for (auto c : order) {
        double p = double(counts[c]) / sequence.size();
        result -= p * std::log2(p);
    }
    return result;
}
struct Anchor {
    i64 a, b, c, d;
    bool reverse;
};
inline auto anchor_key(const Anchor& a) {
    return std::make_tuple(a.a, a.b, a.c, a.d, a.reverse);
}
inline std::vector<Anchor> anchors_oriented(const std::string& q, const std::string& t,
                                            const std::string& rev, const RelationPaths& paths,
                                            const Config& config) {
    const i64 nt = t.size();
    std::map<decltype(anchor_key(Anchor{})), Anchor> found;
    for (const auto& p : paths) {
        const i64 n = p.qe - p.qs;
        if (n < config.anchor_min || n != p.te - p.ts ||
            p.cigar.find_first_of("ID") != std::string::npos)
            continue;
        const i64 c = p.reverse ? nt - p.te : p.ts, d = p.reverse ? nt - p.ts : p.te;
        std::string_view qs = std::string_view(q).substr(p.qs, n),
                         ts = std::string_view(p.reverse ? rev : t).substr(c, d - c);
        i64 matching = 0;
        for (i64 i = 0; i < n; ++i)
            matching += qs[i] == ts[i] && base(qs[i]) >= 0;
        if (double(matching) / n < config.anchor_identity || entropy(qs) < config.entropy_min)
            continue;
        Anchor a{p.qs, p.qe, c, d, p.reverse};
        found.emplace(anchor_key(a), a);
    }
    std::vector<Anchor> result;
    for (const auto& [key, a] : found)
        result.push_back(a);
    return result;
}
inline std::vector<Anchor> anchors(const std::string& q, const std::string& t,
                                   const RelationPaths& paths, const Config& config = {}) {
    return anchors_oriented(q, t, dna::reverse_complement(t), paths, config);
}

struct Window {
    i64 a = 0, b = 0, c = 0, d = 0;
    bool reverse = false;
    std::string mode;
    std::vector<std::pair<i64, i64>> boundary;
    i64 rank = 0, novel_slots = 0, cells = 0;
};
inline auto window_key(const Window& w) {
    return std::make_tuple(w.a, w.b, w.c, w.d, w.reverse, w.mode);
}
inline Value window_coordinates(const Window& w) {
    return Value::array({w.a, w.b, w.c, w.d, w.reverse ? "-" : "+"});
}
inline Value window_value(const Window& w) {
    auto boundary = Value::array();
    for (auto [x, y] : w.boundary)
        boundary.push(Value::array({x, y}));
    return Value::object({{"window", window_coordinates(w)},
                          {"mode", w.mode},
                          {"boundary", std::move(boundary)},
                          {"rank", w.rank},
                          {"novel_slots", w.novel_slots},
                          {"cells", w.cells}});
}
template <class ForEach>
inline std::pair<std::vector<Window>, std::size_t>
nominate_from_pairs(const std::string& q, const std::string& t, ForEach for_each,
                    const RelationPaths& paths, const Config& config,
                    const std::vector<Anchor>* prepared_anchors) {
    std::vector<Anchor> owned_anchors;
    if (!prepared_anchors)
        owned_anchors = anchors(q, t, paths, config);
    const auto& aa = prepared_anchors ? *prepared_anchors : owned_anchors;
    const i64 nq = q.size(), nt = t.size();
    std::vector<i64> qfree(nq + 1), tfree(nt + 1);
    for_each([&](Pair p) {
        qfree[p.q + 1] = 1;
        tfree[p.t + 1] = 1;
    });
    for (i64 i = 0; i < nq; ++i)
        qfree[i + 1] = qfree[i] + !qfree[i + 1];
    for (i64 i = 0; i < nt; ++i)
        tfree[i + 1] = tfree[i] + !tfree[i + 1];
    std::map<decltype(window_key(Window{})), Window> windows;
    auto add = [&](i64 a, i64 b, i64 c, i64 d, bool s, const std::string& mode,
                   const std::vector<std::pair<i64, i64>>& boundary, i64 rank) {
        if (std::min(a, c) < 0 || b > nq || d > nt || std::min(b - a, d - c) < 16)
            return;
        const i64 cells = (b - a) * (d - c);
        if (cells > config.max_window_cells)
            return;
        const i64 novelty =
            qfree[b] - qfree[a] + (s ? tfree[nt - c] - tfree[nt - d] : tfree[d] - tfree[c]);
        if (novelty < config.min_novel_slots)
            return;
        Window w{a, b, c, d, s, mode, boundary, rank, novelty, cells};
        windows[window_key(w)] = std::move(w);
    };
    for (bool s : {false, true}) {
        std::vector<Anchor> oriented;
        for (auto a : aa)
            if (a.reverse == s)
                oriented.push_back(a);
        for (std::size_t i = 0; i < oriented.size(); ++i) {
            const auto left = oriented[i];
            const auto [a, b, c, d, reverse] = left;
            (void)reverse;
            const i64 flank = std::min(config.flank, b - a), k = config.boundary_pairs;
            std::vector<std::pair<i64, i64>> endpairs, startpairs;
            for (i64 j = 0; j < k; ++j) {
                endpairs.emplace_back(b - k + j, d - k + j);
                startpairs.emplace_back(a + j, c + j);
            }
            for (std::size_t j = i + 1; j < oriented.size() && j <= i + config.max_neighbors; ++j) {
                const auto right = oriented[j];
                const i64 e = right.a, f = right.b, g = right.c;
                const i64 dq = e - b, dt = g - d;
                if (dq > config.max_gap)
                    break;
                if (std::min(dq, dt) < 0 || std::max(dq, dt) > config.max_gap || dq + dt < 4)
                    continue;
                if (std::max(dq, dt) > 8 * std::max<i64>(32, std::min(dq, dt)))
                    continue;
                const i64 rf = std::min(config.flank, f - e);
                auto boundary = endpairs;
                for (i64 z = 0; z < k; ++z)
                    boundary.emplace_back(e + z, g + z);
                add(b - flank, e + rf, d - flank, g + rf, s, "bridge", boundary, 0);
            }
            for (i64 r : std::set<i64>{64, 256, config.extension_radius}) {
                add(b - flank, std::min(nq, b + r), d - flank, std::min(nt, d + r), s, "right",
                    endpairs, 1);
                add(std::max<i64>(0, a - r), a + flank, std::max<i64>(0, c - r), c + flank, s,
                    "left", startpairs, 1);
            }
        }
    }
    std::map<i64, std::vector<Window>> buckets;
    for (const auto& [key, w] : windows)
        buckets[(w.a + w.b) / 4096].push_back(w);
    for (auto& [key, v] : buckets)
        std::sort(v.begin(), v.end(), [](const Window& a, const Window& b) {
            const double ar = double(a.cells) / std::max<i64>(1, a.novel_slots),
                         br = double(b.cells) / std::max<i64>(1, b.novel_slots);
            return std::make_tuple(ar, a.rank, window_key(a)) <
                   std::make_tuple(br, b.rank, window_key(b));
        });
    std::vector<Window> ordered;
    for (std::size_t level = 0;; ++level) {
        bool any = false;
        for (auto& [key, v] : buckets)
            if (level < v.size()) {
                ordered.push_back(v[level]);
                any = true;
            }
        if (!any)
            break;
    }
    return {std::move(ordered), aa.size()};
}
struct Hit {
    i64 query_end = 0, target_end = 0, score = 0, cells = 0;
    std::string ops;
};
inline Hit fixed_alignment(const std::string& q, const std::string& target, const Window& w) {
    auto qs = q.substr(w.a, w.b - w.a), ts = target.substr(w.c, w.d - w.c);
    i64 left = 0, right = 0, lt = 0;
    if (w.boundary.empty())
        throw std::invalid_argument("Fixed alignment requires anchor boundary pairs");
    if (w.mode == "bridge") {
        std::size_t k = w.boundary.size() / 2;
        if (!k || k == w.boundary.size())
            throw std::invalid_argument("Invalid bridge boundary");
        left = w.boundary[k - 1].first + 1 - w.a;
        lt = w.boundary[k - 1].second + 1 - w.c;
        right = w.b - w.boundary[k].first;
        const i64 rt = w.d - w.boundary[k].second;
        if (left != lt || right != rt)
            throw std::invalid_argument("Inconsistent bridge anchors");
    } else if (w.mode == "right") {
        left = w.boundary.back().first + 1 - w.a;
        lt = w.boundary.back().second + 1 - w.c;
        if (left != lt)
            throw std::invalid_argument("Inconsistent right anchor");
    } else {
        std::reverse(qs.begin(), qs.end());
        std::reverse(ts.begin(), ts.end());
        left = w.b - w.boundary.front().first;
        lt = w.d - w.boundary.front().second;
        if (left != lt)
            throw std::invalid_argument("Inconsistent left anchor");
    }
    if (left < 0 || right < 0 || left + right > i64(qs.size()) || left + right > i64(ts.size()))
        throw std::invalid_argument("Fixed anchor outside window");
    auto literal = [](std::string_view a, std::string_view b) {
        if (a.size() != b.size())
            throw std::invalid_argument("Anchor lengths disagree");
        std::string out;
        out.reserve(a.size());
        for (std::size_t i = 0; i < a.size(); ++i)
            out += base(a[i]) >= 0 && base(b[i]) >= 0 ? (a[i] == b[i] ? '=' : 'X') : 'M';
        return out;
    };
    const i64 nq = qs.size() - left - right, nt = ts.size() - left - right;
    Hit h;
    if (nq && nt) {
        if (nq > INT32_MAX || nt > INT32_MAX || nq + nt + 1 > INT32_MAX)
            throw std::length_error("Fixed alignment window exceeds native ABI");
        int ends[5];
        h.ops.resize(nq + nt + 1);
        int n = lia_anchored_dp(qs.data() + left, nq, ts.data() + left, nt, w.mode != "bridge",
                                ends, h.ops.data(), h.ops.size());
        if (n < 0)
            throw std::runtime_error("Anchored DP failed: " + std::to_string(n));
        h.ops.resize(n);
        h.query_end = ends[1];
        h.target_end = ends[3];
        h.score = ends[4];
        h.cells = nq * nt;
    } else if (w.mode == "bridge") {
        h.query_end = nq;
        h.target_end = nt;
        h.score = nq + nt ? -(nq + nt + 3) : 0;
        h.ops = std::string(nq, 'I') + std::string(nt, 'D');
    }
    auto prefix =
        literal(std::string_view(qs).substr(0, left), std::string_view(ts).substr(0, left));
    auto suffix = right ? literal(std::string_view(qs).substr(qs.size() - right),
                                  std::string_view(ts).substr(ts.size() - right))
                        : std::string();
    i64 flank_score = 0;
    for (i64 i = 0; i < left; ++i)
        flank_score += sub(qs[i], ts[i]);
    for (i64 i = 0; i < right; ++i)
        flank_score += sub(qs[qs.size() - right + i], ts[ts.size() - right + i]);
    h.query_end += left + right;
    h.target_end += left + right;
    h.score += flank_score;
    h.ops = prefix + h.ops + suffix;
    return h;
}
inline std::optional<RelationPath> path(const Window& w, const Hit& h, i64 nt) {
    i64 qs, qe, ts, te;
    auto ops = h.ops;
    if (w.mode == "left") {
        qs = w.b - h.query_end;
        qe = w.b;
        ts = w.d - h.target_end;
        te = w.d;
        std::reverse(ops.begin(), ops.end());
    } else {
        qs = w.a;
        qe = w.a + h.query_end;
        ts = w.c;
        te = w.c + h.target_end;
    }
    if (qs == qe || ts == te)
        return std::nullopt;
    return RelationPath{qs,        qe,         w.reverse ? nt - te : ts, w.reverse ? nt - ts : te,
                        w.reverse, cigar(ops), "anchor-guided"};
}
class FixedAlignmentCache {
    using Key = std::pair<decltype(window_key(Window{})), std::vector<std::pair<i64, i64>>>;
    std::map<Key, Hit> cache;
    i64 hits = 0, misses = 0, retained = 0;

  public:
    Hit align(const std::string& q, const std::string& target, const Window& w) {
        Key key{window_key(w), w.boundary};
        auto it = cache.find(key);
        if (it != cache.end()) {
            ++hits;
            return it->second;
        }
        ++misses;
        auto result = fixed_alignment(q, target, w);
        if (retained + i64(result.ops.size()) <= 8 * 1024 * 1024) {
            retained += result.ops.size();
            cache.emplace(std::move(key), result);
        }
        return result;
    }
    Value audit() const {
        return Value::object(
            {{"hits", hits}, {"misses", misses}, {"retained_operation_bytes", retained}});
    }
};
inline std::pair<std::vector<Window>, std::size_t>
nominate(const std::string& q, const std::string& t, const std::set<Pair>& selected,
         const RelationPaths& paths, const Config& config = {},
         const std::vector<Anchor>* prepared_anchors = nullptr) {
    return nominate_from_pairs(
        q, t,
        [&](auto visit) {
            for (auto p : selected)
                visit(p);
        },
        paths, config, prepared_anchors);
}

using PairIndex = std::unordered_map<i64, Pair>;
#include <engine/dense_rescue_matching.inc>
struct Constrained {
    std::set<Pair> candidate, added, removed;
    std::string mode = "full_exchange";
    std::vector<std::string> reasons;
};
template <class Matching>
inline Constrained constrain_exchange(std::set<Pair> candidate, const Matching& selected,
                                      const Window& w, i64 nt) {
    Constrained out;
    out.candidate = std::move(candidate);
    std::unordered_set<i64> cq, ct;
    for (auto p : out.candidate) {
        cq.insert(p.q);
        ct.insert(p.t);
        if (!selected.contains(p))
            out.added.insert(p);
    }
    for (auto p : out.added) {
        const auto byq = selected.query(p.q), byt = selected.target(p.t);
        if (byq.q >= 0 && !out.candidate.count(byq))
            out.removed.insert(byq);
        if (byt.q >= 0 && !out.candidate.count(byt))
            out.removed.insert(byt);
    }
    bool loses = false, protected_removed = false, external = false;
    for (auto p : out.removed) {
        loses |= !cq.count(p.q) || !ct.count(p.t);
        protected_removed |= selected.protected_pair(p);
        const i64 y = w.reverse ? nt - 1 - p.t : p.t;
        external |= w.mode != "bridge" &&
                    (p.strand != w.reverse || !(w.a <= p.q && p.q < w.b && w.c <= y && y < w.d));
    }
    if (loses)
        out.reasons.push_back("occupied_slot");
    if (protected_removed)
        out.reasons.push_back("protected_anchor");
    if (external)
        out.reasons.push_back("external_mapping");
    if (!out.reasons.empty()) {
        out.mode = "preserve_existing_mask";
        out.added.clear();
        out.removed.clear();
        for (auto it = out.candidate.begin(); it != out.candidate.end();) {
            if (selected.contains(*it)) {
                ++it;
                continue;
            }
            if (selected.query(it->q).q < 0 && selected.target(it->t).q < 0) {
                out.added.insert(*it);
                ++it;
            } else
                it = out.candidate.erase(it);
        }
    }
    return out;
}
}  // namespace rescue

struct AnchorRescue {
    RelationPaths paths, accepted;
    Value audit;
};
template <class Matching>
inline AnchorRescue anchor_rescue_with(std::string q, std::string t, const RelationPaths& paths,
                                       rescue::FixedAlignmentCache* cache,
                                       const rescue::Config& config, bool independent) {
    const auto start = std::chrono::steady_clock::now();
    for (char& c : q)
        c = upper(c);
    for (char& c : t)
        c = upper(c);
    const i64 nt = t.size();
    const auto rev = dna::reverse_complement(t);
    Matching selected(q.size(), t.size(), paths);
    std::vector<rescue::Anchor> prepared_anchors;
    if (rescue::reuse_anchor_tables)
        prepared_anchors = rescue::anchors_oriented(q, t, rev, paths, config);
    auto [proposals, nanchors] = rescue::nominate_from_pairs(
        q, t, [&](auto visit) { selected.for_each(visit); }, paths, config,
        rescue::reuse_anchor_tables ? &prepared_anchors : nullptr);
    if (!rescue::reuse_anchor_tables)
        prepared_anchors = rescue::anchors(q, t, paths, config);
    selected.protect(prepared_anchors, nt);
    std::map<std::string, i64> counts{{"anchors", nanchors}, {"proposed", i64(proposals.size())}};
    auto audit = Value::array();
    AnchorRescue out;
    auto count = [&](const std::string& key) {
        auto it = counts.find(key);
        return it == counts.end() ? i64(0) : it->second;
    };
    std::set<decltype(path_key(RelationPath{}))> seen;
    quality::Guard novel_evidence(q, t, {});
    auto predecessor = [](Pair p) {
        --p.q;
        p.t -= p.strand ? -1 : 1;
        return p;
    };
    auto successor = [](Pair p) {
        ++p.q;
        p.t += p.strand ? -1 : 1;
        return p;
    };
    auto score = [&](Pair p) { return rescue::sub(q[p.q], p.strand ? rev[nt - 1 - p.t] : t[p.t]); };
    for (const auto& w : proposals) {
        if (count("searched") >= config.max_regions ||
            count("cells") + w.cells > config.max_cells) {
            ++counts["unscheduled_budget"];
            continue;
        }
        std::set<Pair> required;
        for (auto [x, y] : w.boundary)
            required.insert({x, w.reverse ? nt - 1 - y : y, w.reverse});
        bool stale = false;
        for (auto p : required)
            if (!selected.contains(p)) {
                stale = true;
                break;
            }
        if (stale) {
            ++counts["stale_anchor"];
            continue;
        }
        auto h = cache ? cache->align(q, w.reverse ? rev : t, w)
                       : rescue::fixed_alignment(q, w.reverse ? rev : t, w);
        ++counts["searched"];
        counts["cells"] += h.cells;
        auto maybe = rescue::path(w, h, nt);
        if (!maybe) {
            ++counts["empty"];
            continue;
        }
        const auto& p = *maybe;
        if (!seen.insert(path_key(p)).second) {
            ++counts["duplicate"];
            continue;
        }
        auto candidate = pair_set({p});
        bool preserved = true, added = false;
        for (auto v : required)
            if (!candidate.count(v)) {
                preserved = false;
                break;
            }
        if (!preserved) {
            ++counts["anchor_not_preserved"];
            continue;
        }
        for (auto v : candidate)
            if (!selected.contains(v)) {
                added = true;
                break;
            }
        if (!added) {
            ++counts["no_new_pairs"];
            continue;
        }
        auto exchange = rescue::constrain_exchange(std::move(candidate), selected, w, nt);
        if (exchange.added.empty()) {
            ++counts["no_free_evidence"];
            continue;
        }
        if (independent) {
            // Excluded source columns split the emitted fragments; they do not
            // contribute evidence, and internal gaps are retained verbatim.
            auto decision = novel_evidence.evaluate(p, [&](i64 x, i64 y, bool reverse) {
                Pair pair{x, y, reverse ? 1 : 0};
                return selected.contains(pair) || !exchange.candidate.count(pair);
            });
            ++counts["independent_evidence_checked"];
            if (!decision.accepted) {
                ++counts["independent_evidence_rejected"];
                continue;
            }
        }
        i64 novel_score = 0;
        std::string novel_sequence;
        novel_sequence.reserve(exchange.added.size());
        for (auto v : exchange.added) {
            novel_score += score(v);
            novel_sequence += q[v.q];
        }
        if (novel_score < config.minimum_gain ||
            rescue::entropy(novel_sequence) < config.entropy_min) {
            ++counts["weak_changed_evidence"];
            continue;
        }
        auto affected = exchange.added;
        affected.insert(exchange.removed.begin(), exchange.removed.end());
        auto starts = affected;
        for (auto v : affected)
            starts.insert(predecessor(v));
        i64 old_edges = 0, new_edges = 0;
        auto after = [&](Pair v) {
            return exchange.candidate.count(v) ||
                   (selected.contains(v) && !exchange.removed.count(v));
        };
        for (auto v : starts) {
            old_edges += selected.contains(v) && selected.contains(successor(v));
            new_edges += after(v) && after(successor(v));
        }
        const i64 delta_runs =
            i64(exchange.added.size()) - i64(exchange.removed.size()) - (new_edges - old_edges);
        i64 removed_score = 0;
        for (auto v : exchange.removed)
            removed_score += score(v);
        const i64 gain = novel_score - removed_score - config.fragmentation_cost * delta_runs;
        if (gain < config.minimum_gain) {
            ++counts["score_not_improved"];
            continue;
        }
        for (auto v : exchange.removed)
            selected.erase(v);
        for (auto v : exchange.added)
            selected.insert(v);
        out.accepted.push_back(p);
        ++counts["accepted"];
        ++counts["accepted_" + w.mode];
        ++counts["accepted_" + exchange.mode];
        audit.push(Value::object({{"path", path_value(p)},
                                  {"window", rescue::window_coordinates(w)},
                                  {"mode", w.mode},
                                  {"score", h.score},
                                  {"novel_score", novel_score},
                                  {"selection_mode", exchange.mode},
                                  {"mask_reasons", values(exchange.reasons)},
                                  {"objective_gain", gain},
                                  {"run_count_change", delta_runs},
                                  {"added_pairs", exchange.added.size()},
                                  {"removed_pairs", exchange.removed.size()},
                                  {"boundary_pairs", required.size()}}));
    }
    const auto [added, removed] = selected.changes();
    out.paths = selected.compress();
    counts["added_pairs"] = added;
    counts["removed_pairs"] = removed;
    out.audit = Value::object(
        {{"parameters", rescue::config_value(config)},
         {"counts", count_values(counts)},
         {"audit", std::move(audit)},
         {"seconds",
          std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count()},
         {"inputs", "FASTA sequences and sequence-derived baseline alignments only"},
         {"objective", "Paired substitution sum minus four times contiguous pair-run count; "
                       "positive gain with occupied-slot and trusted-anchor preservation; masked "
                       "subsets retain full-path discovery evidence; no annotation input"}});
    return out;
}
inline AnchorRescue anchor_rescue(std::string q, std::string t, const RelationPaths& paths,
                                  rescue::FixedAlignmentCache* cache = nullptr,
                                  const rescue::Config& config = {}, bool independent = false) {
    if (rescue::dense_rescue_enabled(q.size(), t.size()))
        return anchor_rescue_with<rescue::DenseRescueMatching>(std::move(q), std::move(t), paths,
                                                               cache, config, independent);
    return anchor_rescue_with<rescue::TreeRescueMatching>(std::move(q), std::move(t), paths, cache,
                                                          config, independent);
}
}  // namespace standalone
