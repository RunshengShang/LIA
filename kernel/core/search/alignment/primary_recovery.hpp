#pragma once
#include <alignment/collinear.hpp>
#include <alignment/free_intervals.hpp>
#include <alignment/composition_support.hpp>
#include <alignment/codon_islands.hpp>
#include <alignment/context_islands.hpp>
#include <alignment/coding_windows.hpp>
#include <alignment/protein_exchange.hpp>
#include <alignment/peptide_tips.hpp>
#include <alignment/coding_domains.hpp>

namespace standalone {
inline bool short_period(std::string_view s) {
    if (s.size() < 256)
        return false;
    for (int period = 1; period <= 4; ++period) {
        int bad = 0, limit = int(s.size() / 20);
        for (std::size_t i = period; i < s.size() && bad <= limit; ++i)
            bad += (s[i] != s[i - period] || competitive::base(s[i]) < 0);
        if (bad <= limit)
            return true;
    }
    return false;
}

inline void separate_isolated_repeats(const std::string& q, const std::string& t,
                                      RelationPaths& paths, RelationPaths& uncertain) {
    using Edge = std::tuple<i64, i64, bool>;
    std::vector<Edge> context;
    std::vector<bool> repeat(paths.size());
    for (std::size_t i = 0; i < paths.size(); ++i) {
        const auto& p = paths[i];
        repeat[i] = short_period(std::string_view(q).substr(p.qs, p.qe - p.qs)) &&
                    short_period(std::string_view(t).substr(p.ts, p.te - p.ts));
        if (!repeat[i] && p.qe - p.qs >= 24 && p.te - p.ts >= 24) {
            context.emplace_back(p.qs, p.reverse ? -p.te : p.ts, p.reverse);
            context.emplace_back(p.qe, p.reverse ? -p.ts : p.te, p.reverse);
        }
    }
    if (std::none_of(repeat.begin(), repeat.end(), [](bool b) { return b; }))
        return;
    std::sort(context.begin(), context.end());
    auto nearby = [&](i64 x, i64 u, bool strand) {
        auto it = std::lower_bound(context.begin(), context.end(), Edge{x - 64, INT64_MIN, false});
        for (; it != context.end() && std::get<0>(*it) <= x + 64; ++it)
            if (std::get<2>(*it) == strand && std::abs(std::get<1>(*it) - u) <= 64)
                return true;
        return false;
    };
    RelationPaths kept;
    for (std::size_t i = 0; i < paths.size(); ++i) {
        auto& p = paths[i];
        if (repeat[i] && !nearby(p.qs, p.reverse ? -p.te : p.ts, p.reverse) &&
            !nearby(p.qe, p.reverse ? -p.ts : p.te, p.reverse))
            uncertain.push_back(std::move(p));
        else
            kept.push_back(std::move(p));
    }
    paths = std::move(kept);
}
inline bool dense_collinear(const collinear::Result& r, int nq, int nt) {
    if (r.blocks.empty())
        return false;
    if (r.anchors >= 8 && r.blocks.size() >= 2) {
        // Find an interval containing >=90% of substantial backbone support
        // and occupying at most half of each input. Dispersed anchors keep
        // the full multistrand search even on a globally dominant diagonal.
        std::vector<const collinear::Block*> islands;
        int total = 0;
        for (const auto& b : r.blocks) {
            int weight = std::min(b.qe - b.q, b.te - b.t);
            if (weight < 40)
                continue;
            total += weight;
            islands.push_back(&b);
        }
        int inside = 0;
        std::size_t left = 0;
        for (std::size_t right = 0; right < islands.size(); ++right) {
            const auto& b = *islands[right];
            inside += std::min(b.qe - b.q, b.te - b.t);
            while (left <= right &&
                   (2LL * (b.qe - islands[left]->q) > nq || 2LL * (b.te - islands[left]->t) > nt)) {
                const auto& a = *islands[left++];
                inside -= std::min(a.qe - a.q, a.te - a.t);
            }
            if (left < right && inside >= 256 && 10LL * inside >= 9LL * total)
                return true;
        }
    }
    if (3LL * std::max(nq, nt) > 5LL * std::min(nq, nt))
        return false;
    // A strong single-strand reciprocal chain can schedule regional coding
    // recovery even when distant noncoding stretches have no shared words.
    if (r.anchors >= 8 && 10LL * r.exact < std::min(nq, nt))
        return true;
    long long pairs = 0;
    for (const auto& b : r.blocks)
        pairs += std::count(b.ops.begin(), b.ops.end(), '=') +
                 std::count(b.ops.begin(), b.ops.end(), 'X');
    if (r.anchors >= 8 && 3LL * r.exact < std::min(nq, nt) && 4 * pairs >= std::min(nq, nt))
        return true;
    // A large interval missing on both axes may contain a different locus or
    // an inverted block. Let the multistrand and translated frontends compete.
    int x = 0, y = 0, limit = std::max(1024, std::min(nq, nt) / 10);
    for (const auto& b : r.blocks) {
        if (std::min(b.q - x, b.t - y) > limit)
            return false;
        x = b.qe;
        y = b.te;
    }
    return std::min(nq - x, nt - y) <= limit;
}

// Recover only unclaimed coordinates. A proposed island is scored on its own
// free fragment; agreement with an occupied exon does not add to that score.
inline int recover_primary(const std::string& q, const std::string& t, RelationPaths& paths,
                           const collinear::Result* local, bool search_proposals,
                           bool from_backbone = false, const RelationPaths* protein = nullptr) {
    if (!local || paths.empty() || std::min(q.size(), t.size()) < 2048 ||
        std::max(q.size(), t.size()) > 4000000)
        return 0;
    auto primary = competitive_points(paths);
    if (primary.size() < 256 || primary.size() == std::min(q.size(), t.size()))
        return 0;
    const auto original_pairs = primary.size();
    std::vector<bool> uq(q.size()), ut(t.size());
    std::vector<int> partner(q.size(), 0);
    for (auto p : primary) {
        uq[p.q] = true;
        ut[p.t] = true;
        partner[p.q] = p.reverse ? -(p.t + 1) : p.t + 1;
    }
    auto near_primary = [&](int x, int u, bool reverse, int dir) {
        for (int i = 0; i < 32; ++i, x += dir, u += dir) {
            if (x < 0 || x >= int(q.size()) || u < 0 || u >= int(t.size()))
                break;
            int match = partner[x];
            if (!match || (match < 0) != reverse)
                continue;
            int oriented = reverse ? int(t.size()) + match : match - 1;
            if (std::abs(oriented - u) <= 4)
                return true;
        }
        return false;
    };
    lia_native::GammaCache gamma;
    int added = 0;
    enum class Source { Chain, SeedExtension, SpacedExtension, LocalDP, Bridge };
    auto admit = [&](int x, int u, bool reverse, std::string_view operations, Source source) {
        const bool bounded = source == Source::LocalDP || source == Source::Bridge;
        // Each chain comes from reciprocal exact anchors and bounded positive
        // extensions. Search-derived islands already paid an affine score and
        // an identity threshold before clipping. Check long uncorroborated
        // pieces separately instead of repeating a genome-wide search penalty
        // for short fragments of a supported source.
        int same = 0, exact_run = 0, longest = 0, words = 0;
        for (char op : operations) {
            if (op == '=') {
                ++same;
                ++exact_run;
                longest = std::max(longest, exact_run);
                if (exact_run % 11 == 0)
                    ++words;
            } else
                exact_run = 0;
        }
        bool source_supported =
            source == Source::SeedExtension ||
            (source == Source::Chain && longest >= 11 && (words >= 2 || same >= 32));
        std::size_t first = 0;
        int x0 = x, u0 = u;
        auto emit = [&](std::size_t end, int xe, int ue) {
            while (end > first && (operations[end - 1] == 'I' || operations[end - 1] == 'D')) {
                --end;
                xe -= operations[end] == 'I';
                ue -= operations[end] == 'D';
            }
            if (std::min(xe - x0, ue - u0) < (source_supported || source == Source::Bridge ? 1 : 6))
                return;
            auto ops = operations.substr(first, end - first);
            const bool anchored =
                near_primary(x0 - 1, u0 - 1, reverse, -1) || near_primary(xe, ue, reverse, 1);
            int a = x0, b = u0, score = 0, matches = 0, paired = 0, counts[4]{};
            char previous = 0;
            for (char op : ops) {
                if (op == 'I' || op == 'D')
                    score -= 20 + (previous != op ? 400 : 0);
                else {
                    char left = q[a],
                         right = reverse ? competitive::complement(t[t.size() - 1 - b]) : t[b];
                    int code = competitive::base(left);
                    if (code < 0 || competitive::base(right) < 0)
                        return;
                    ++counts[code];
                    ++paired;
                    matches += left == right;
                    score += competitive::substitution(left, right);
                }
                a += op != 'D';
                b += op != 'I';
                previous = op;
            }
            if (!paired)
                return;
            double entropy = 0;
            for (int count : counts)
                if (count) {
                    double f = double(count) / paired;
                    entropy -= f * std::log2(f);
                }
            bool supported =
                entropy >= 1.45 && matches * 100 >= 62 * paired &&
                (score >= 3300 || (bounded && score >= 1800) || (anchored && score >= 350));
            if (source_supported)
                supported |= anchored || (paired >= 8 && entropy >= 1.05 && 2 * matches >= paired);
            if (source == Source::Bridge)
                supported |= paired <= 64 && score >= -120 && 2 * matches >= paired;
            // The full source already passed reciprocal seed chaining or
            // independent local extension. Retain coherent free subpaths,
            // even when a short clipped subpath has no seed of its own.
            if (!bounded && entropy >= 1.3 && score > 0) {
                supported |= (paired >= 24 && 100 * matches >= 55 * paired) ||
                             (anchored && 2 * matches >= paired);
            }
            RelationPath p{x0,
                           xe,
                           reverse ? int(t.size()) - ue : u0,
                           reverse ? int(t.size()) - u0 : ue,
                           reverse,
                           cigar(ops),
                           "recovery-" + std::to_string(paths.size())};
            if (!supported) {
                auto evidence = lia_native::score_evidence(q, t, evidence_path(p), gamma);
                if (!evidence.valid || evidence.weighted < (bounded ? -8.0 : 0.0))
                    return;
            }
            a = x0;
            b = u0;
            for (char op : ops) {
                if (op != 'I' && op != 'D') {
                    uq[a] = true;
                    ut[reverse ? int(t.size()) - 1 - b : b] = true;
                    ++added;
                }
                a += op != 'D';
                b += op != 'I';
            }
            paths.push_back(std::move(p));
        };
        for (std::size_t i = 0; i < operations.size(); ++i) {
            char op = operations[i];
            bool pair = op != 'I' && op != 'D';
            bool conflict = pair && (uq[x] || ut[reverse ? int(t.size()) - 1 - u : u]);
            if (conflict)
                emit(i, x, u);
            x += op != 'D';
            u += op != 'I';
            if (conflict || (!pair && first == i)) {
                first = i + 1;
                x0 = x;
                u0 = u;
            }
        }
        emit(operations.size(), x, u);
    };
    if (protein) {
        for (const auto& path : *protein) {
            int x = path.qs, u = path.reverse ? int(t.size()) - path.te : path.ts;
            std::string ops;
            for (const auto& col : lia_native::columns(evidence_path(path))) {
                char op = col.op;
                if (lia_native::paired(op)) {
                    char right = path.reverse ? competitive::complement(t[t.size() - 1 - u]) : t[u];
                    op = q[x] == right ? '=' : 'X';
                }
                ops += op;
                x += op != 'D';
                u += op != 'I';
            }
            admit(path.qs, path.reverse ? int(t.size()) - path.te : path.ts, path.reverse, ops,
                  Source::Chain);
        }
    }
    if (search_proposals) {
        // The direct route passes the backbone itself as primary. Every
        // backbone coordinate is occupied, so clipping it again adds nothing.
        if (!from_backbone)
            for (const auto& b : local->blocks)
                admit(b.q, b.t, local->reverse, b.ops, Source::Chain);
        if (!local->blocks.empty() && 100 * original_pairs < 96 * std::min(q.size(), t.size())) {
            for (auto& e : collinear::search_free(q, t, *local))
                admit(e.block.q, e.block.t, e.reverse, e.block.ops, Source::SeedExtension);
        }
    }
    std::string rc;
    long long cells = 0;
    // Prior additions divide free rectangles into smaller independent jobs.
    // Derive the new neighboring endpoints once before regional refinement.
    auto occupied = added ? competitive_points(paths) : std::move(primary);
    for (std::size_t i = 1; i < occupied.size(); ++i) {
        auto a = occupied[i - 1], b = occupied[i];
        if (a.reverse != b.reverse)
            continue;
        int x = a.q + 1, u = a.reverse ? int(t.size()) - a.t : a.t + 1;
        int m = b.q - x, n = (a.reverse ? int(t.size()) - 1 - b.t : b.t) - u;
        if (m < 1 || n < 1 || std::max(m, n) > 12000 || 1LL * m * n > 8000000 ||
            cells + 1LL * m * n > 64000000)
            continue;
        int lo = a.reverse ? int(t.size()) - u - n : u;
        if (std::find(uq.begin() + x, uq.begin() + x + m, true) != uq.begin() + x + m ||
            std::find(ut.begin() + lo, ut.begin() + lo + n, true) != ut.begin() + lo + n)
            continue;
        if (a.reverse && rc.empty())
            rc = competitive::revcomp(t);
        const auto& target = a.reverse ? rc : t;
        if (std::max(m, n) <= 256 && std::abs(m - n) <= 48 && a.q >= 7 && b.q + 7 < int(q.size())) {
            // Only bridge short closed holes between agreeing oriented
            // neighbors, with matching context on both sides of the gap.
            bool flanked = true;
            for (int d = 0; d < 8; ++d) {
                int l = a.q - d, r = b.q + d;
                int tl = a.t + (a.reverse ? d : -d), tr = b.t + (a.reverse ? -d : d);
                if (tl < 0 || tr < 0 || tl >= int(t.size()) || tr >= int(t.size()) ||
                    partner[l] != (a.reverse ? -tl - 1 : tl + 1) ||
                    partner[r] != (a.reverse ? -tr - 1 : tr + 1)) {
                    flanked = false;
                    break;
                }
            }
            if (flanked) {
                competitive::Config cfg;
                cfg.band = 16;
                auto bridge = competitive::align(std::string_view(q).substr(x, m),
                                                 std::string_view(target).substr(u, n), cfg);
                if (bridge.completed && bridge.score >= (std::max(m, n) <= 24 ? -120 : 800)) {
                    int before = added;
                    admit(x, u, a.reverse, bridge.ops, Source::Bridge);
                    if (added > before)
                        continue;
                }
            }
        }
        if (m < 12 || n < 12)
            continue;
        if (1LL * m * n > 350000 && std::max(m, n) > 3 * std::min(m, n)) {
            const auto input = std::vector<Region>{{x, x + m, u, u + n, a.reverse}};
            const auto windows = seeded_rectangles(input, q, t);
            if (!windows.empty()) {
                bool found = false;
                for (const auto& window : windows) {
                    auto fragment = first_rectangle(
                        std::string_view(q).substr(window.qs, window.qe - window.qs),
                        std::string_view(target).substr(window.ts, window.te - window.ts));
                    cells += area(window);
                    if (fragment.score < 28 || fragment.ops.size() < 12)
                        continue;
                    int prior = added;
                    admit(int(window.qs + fragment.qs), int(window.ts + fragment.ts), a.reverse,
                          fragment.ops, Source::LocalDP);
                    found |= added > prior;
                }
                if (found)
                    continue;
            }
        }
        std::string ops(m + n, ' ');
        int ends[5]{};
        int count = region_sw(q.data() + x, m, target.data() + u, n, 1, ends, ops.data(), m + n);
        if (count < 0)
            throw std::logic_error("Invalid bounded recovery rectangle");
        cells += 1LL * m * n;
        if (count >= 12 && ends[4] >= 24) {
            int before = added;
            admit(x + ends[0], u + ends[2], a.reverse, std::string_view(ops).substr(0, count),
                  Source::LocalDP);
            // Only an accepted island splits the rectangle. Search each
            // remaining collinear child independently, with its own evidence.
            if (before == added)
                continue;
            std::vector<std::array<int, 4>> pending{{0, ends[0], 0, ends[2]},
                                                    {ends[1], m, ends[3], n}};
            for (std::size_t j = 0; j < pending.size() && j < 12; ++j) {
                auto [l, r, lo, hi] = pending[j];
                long long cost = 1LL * (r - l) * (hi - lo);
                if (std::min(r - l, hi - lo) < 16 || cost > 4000000 || cells + cost > 64000000)
                    continue;
                auto hit = first_rectangle(std::string_view(q).substr(x + l, r - l),
                                           std::string_view(target).substr(u + lo, hi - lo));
                cells += cost;
                if (hit.ops.size() < 12 || hit.score < 28)
                    continue;
                before = added;
                admit(x + l + hit.qs, u + lo + hit.ts, a.reverse, hit.ops, Source::LocalDP);
                if (before == added)
                    continue;
                pending.push_back({l, int(l + hit.qs), lo, int(lo + hit.ts)});
                pending.push_back({int(l + hit.qe), r, int(lo + hit.te), hi});
            }
        }
    }
    if (search_proposals) {
        for (auto& e : collinear::search_free(q, t, *local, &uq, &ut))
            admit(e.block.q, e.block.t, e.reverse, e.block.ops, Source::SpacedExtension);
        if (100LL * (original_pairs + added) <
            92LL * static_cast<long long>(std::min(q.size(), t.size()))) {
            for (auto& e : collinear::search_free(q, t, *local, &uq, &ut, true))
                admit(e.block.q, e.block.t, e.reverse, e.block.ops, Source::SpacedExtension);
        }
    }
    if (search_proposals && std::min(q.size(), t.size()) - original_pairs - added >= 33) {
        for (auto h : collinear::peptide_islands(q, t, uq, ut)) {
            if (h.reverse && rc.empty())
                rc = competitive::revcomp(t);
            const auto& target = h.reverse ? rc : t;
            std::string ops(h.n, 'X');
            for (int j = 0; j < h.n; ++j)
                if (q[h.x + j] == target[h.y + j])
                    ops[j] = '=';
            admit(h.x, h.y, h.reverse, ops, Source::SpacedExtension);
        }
    }
    if (search_proposals && std::min(q.size(), t.size()) - original_pairs - added >= 4) {
        long long flank_cells = 0;
        for (const auto& h : collinear::context_islands(q, t, uq, ut)) {
            if (h.reverse && rc.empty())
                rc = competitive::revcomp(t);
            const auto& target = h.reverse ? rc : t;
            std::string ops(h.length, 'X');
            for (int i = 0; i < h.length; ++i)
                if (q[h.q + i] == target[h.t + i])
                    ops[i] = '=';
            int before = added;
            admit(h.q, h.t, h.reverse, ops, Source::Chain);
            if (before == added || flank_cells >= 12000000)
                continue;
            int end = h.q + h.length, te = h.t + h.length;
            const int lq = std::min(192, h.q), lt = std::min(192, h.t);
            auto l = collinear::flank(std::string_view(q).substr(h.q - lq, lq),
                                      std::string_view(target).substr(h.t - lt, lt), true);
            auto r = collinear::flank(std::string_view(q).substr(end, 192),
                                      std::string_view(target).substr(te, 192), false);
            flank_cells += l.cells + r.cells;
            if (l.score >= 500)
                admit(h.q - l.nq, h.t - l.nt, h.reverse, l.ops, Source::SpacedExtension);
            if (r.score >= 500)
                admit(end, te, h.reverse, r.ops, Source::SpacedExtension);
        }
    }
    return added;
}
}  // namespace standalone
