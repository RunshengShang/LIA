#pragma once
namespace standalone {
namespace domain_refine {
using Point = competitive::Point;
using Orf = protein_splice::OrfMemo::Entry;
struct Trace {
    int score = 0;
    std::vector<std::pair<int, int>> codons;
};
// Stop-to-stop segments define feasible reading frames; local protein
// alignment locates the conserved portion independently of exon annotation.
#include <alignment/protein_row_simd.hpp>
inline Trace local(std::string_view q, std::string_view t, int open = 12, int extend = 1,
                   int pair_prior = 0) {
#if defined(__SSE2__)
    // Scores plus the temporary prefix bias fit in a signed 16-bit lane.
    if (t.size() >= 16 && q.size() >= 12 && std::min(q.size(), t.size()) <= 1400 &&
        open >= extend && open <= 64 && extend >= 0 && extend <= 16 && pair_prior >= 0 &&
        pair_prior <= 2)
        return vector_local(q, t, open, extend, pair_prior);
#endif
    const int width = int(t.size()) + 1;
    std::vector<unsigned char> residues(t.size());
    for (std::size_t k = 0; k < t.size(); ++k)
        residues[k] = ns_tab_aa20[static_cast<unsigned char>(t[k])];
    std::vector<int> prev(width), row(width), vertical(width, -1000000);
    std::vector<unsigned char> trace((q.size() + 1) * width);
    int bi = 0, bj = 0, peak = 0;
    for (int i = 1; i <= int(q.size()); ++i) {
        const auto* subst =
            ns_mat_blosum62 + 22 * ns_tab_aa20[static_cast<unsigned char>(q[i - 1])];
        int horizontal = -1000000;
        for (int j = 1; j < width; ++j) {
            int diag = prev[j - 1] + subst[residues[j - 1]] + pair_prior;
            bool extend_i = vertical[j] - extend > prev[j] - open,
                 extend_d = horizontal - extend > row[j - 1] - open;
            vertical[j] = extend_i ? vertical[j] - extend : prev[j] - open;
            horizontal = extend_d ? horizontal - extend : row[j - 1] - open;
            int best = std::max({0, diag, vertical[j], horizontal});
            row[j] = best;
            trace[i * width + j] = (best == 0             ? 0
                                    : best == diag        ? 1
                                    : best == vertical[j] ? 2
                                                          : 3) |
                                   (extend_i ? 4 : 0) | (extend_d ? 8 : 0);
            if (best > peak) {
                peak = best;
                bi = i;
                bj = j;
            }
        }
        prev.swap(row);
    }
    Trace out;
    out.score = peak;
    int state = 0;
    while (bi && bj) {
        int mark = trace[bi * width + bj];
        if (!state)
            state = mark & 3;
        if (!state)
            break;
        if (state == 1) {
            out.codons.emplace_back(--bi, --bj);
            state = 0;
        } else if (state == 2) {
            --bi;
            state = (mark & 4) ? 2 : 0;
        } else {
            --bj;
            state = (mark & 8) ? 3 : 0;
        }
    }
    std::reverse(out.codons.begin(), out.codons.end());
    return out;
}
inline int physical(int oriented, int n, bool rev) {
    return rev ? n - 1 - oriented : oriented;
}
struct Ledger {
    const std::string& q;
    const std::string& t;
    std::vector<int> to, from;
    std::vector<bool> rev, terminal;
    Ledger(const std::string& q, const std::string& t, const std::vector<Point>& pairs)
        : q(q), t(t), to(q.size(), -1), from(t.size(), -1), rev(q.size()), terminal(q.size()) {
        for (auto p : pairs) {
            to[p.q] = p.t;
            from[p.t] = p.q;
            rev[p.q] = p.reverse;
        }
        // Conserve already selected start/stop triplets on either coding
        // strand. The two stop codons need not use identical nucleotides.
        for (int x = 0; x + 2 < int(q.size()); ++x) {
            int y = to[x];
            if (y < 0)
                continue;
            int dy = rev[x] ? -1 : 1;
            if (to[x + 1] != y + dy || to[x + 2] != y + 2 * dy || to[x + 1] < 0 || to[x + 2] < 0 ||
                rev[x] != rev[x + 1] || rev[x] != rev[x + 2])
                continue;
            auto other = [&](int k) {
                return rev[x] ? competitive::complement(t[y + dy * k]) : t[y + dy * k];
            };
            int a = lia_synonymous::codon(q[x], q[x + 1], q[x + 2]),
                b = lia_synonymous::codon(other(0), other(1), other(2));
            if (a < 0 || b < 0)
                continue;
            auto terminal_match = [](int l, int r) {
                const auto& aa = lia_synonymous::table().aa;
                return (aa[l] == 'M' || aa[l] == '*') && aa[l] == aa[r];
            };
            if (terminal_match(a, b) ||
                terminal_match(lia_synonymous::reverse_codon(a), lia_synonymous::reverse_codon(b)))
                terminal[x] = terminal[x + 1] = terminal[x + 2] = true;
        }
    }
    bool agrees(Point p) const {
        return to[p.q] == p.t && rev[p.q] == p.reverse;
    }
    bool same(Point p) const {
        return q[p.q] == (p.reverse ? competitive::complement(t[p.t]) : t[p.t]);
    }
    int add(const std::vector<Point>& candidates) {
        if (candidates.empty())
            return 0;
        std::vector<int> remove;
        int novel = 0, matches = 0;
        for (auto p : candidates) {
            if (agrees(p))
                continue;
            ++novel;
            matches += same(p);
            if (to[p.q] >= 0) {
                if (rev[p.q] != p.reverse || std::abs(to[p.q] - p.t) > 120)
                    return 0;
                remove.push_back(p.q);
            }
            if (from[p.t] >= 0) {
                int x = from[p.t];
                if (rev[x] != p.reverse || std::abs(x - p.q) > 120)
                    return 0;
                remove.push_back(x);
            }
        }
        std::sort(remove.begin(), remove.end());
        remove.erase(std::unique(remove.begin(), remove.end()), remove.end());
        int gain = novel - int(remove.size()), old_matches = 0;
        if (gain <= 0)
            return 0;
        for (int x : remove) {
            if (terminal[x])
                return 0;
            old_matches += same({x, to[x], rev[x]});
        }
        if (matches + gain / 4 < old_matches)
            return 0;
        for (int x : remove) {
            from[to[x]] = -1;
            to[x] = -1;
        }
        for (auto p : candidates) {
            to[p.q] = p.t;
            from[p.t] = p.q;
            rev[p.q] = p.reverse;
        }
        return gain;
    }
    RelationPaths output() const {
        std::vector<Point> pairs;
        for (int x = 0; x < int(q.size()); ++x)
            if (to[x] >= 0)
                pairs.push_back({x, to[x], rev[x]});
        return compact_output(competitive_paths(pairs));
    }
};
#include <alignment/domain_support.hpp>
#include <alignment/coding_boundaries.hpp>
#include <alignment/codon_corridors.hpp>
#include <alignment/codon_exchange.hpp>
#include <alignment/exon_caps.hpp>
#include <alignment/anchored_codon_gaps.hpp>
struct Support {
    int count = 0, syn = 0, first_q = -1, first_t = -1, last_q = 0, last_t = 0;
};
struct Pair {
    int q, t;
    Support support;
};
inline int apply(const Orf& a, const Orf& b, int qa, int tb, const Trace& trace, Ledger& map) {
    if (trace.score < 45 || trace.codons.size() < 12)
        return 0;
    if (!coding_witness(a, b, qa, tb, trace, map))
        return anchored_codon_gaps(a, b, qa, tb, trace, map);
    const bool rev = a.reverse != b.reverse;
    int total = 0, ident = 0;
    std::vector<Point> pending;
    for (auto [i, j] : trace.codons) {
        i += qa;
        j += tb;
        std::array<Point, 3> codon;
        bool all = true;
        for (int k = 0; k < 3; ++k) {
            codon[k] = {physical(a.start + 3 * i + k, map.q.size(), a.reverse),
                        physical(b.start + 3 * j + k, map.t.size(), b.reverse), rev};
            all &= map.agrees(codon[k]);
        }
        // An agreed codon separates edit transactions. A conflict at one end
        // must not invalidate the remaining supported changes along the exon.
        if (all) {
            if (!pending.empty())
                total += map.add(pending);
            pending.clear();
        } else
            pending.insert(pending.end(), codon.begin(), codon.end());
        ident += a.peptide[i] == b.peptide[j];
    }
    if (3LL * ident >= static_cast<long long>(trace.codons.size()))
        total += map.add(pending);
    total += complete_boundaries(a, b, qa, tb, trace, map);
    return total;
}
}  // namespace domain_refine
#include <alignment/unpaired_domains.hpp>
#include <alignment/exon_extensions.hpp>
#include <alignment/supported_holes.hpp>
#include <alignment/posterior_indels.hpp>
#include <alignment/anchored_overhang.hpp>
#include <alignment/splice_jumps.hpp>
#include <alignment/anchored_reconciliation.hpp>
#include <alignment/linked_domains.hpp>
#include <alignment/phase_ranked_windows.hpp>
#include <alignment/bilateral_repair.hpp>
namespace domain_refine {
#include <alignment/anchored_domain_tails.hpp>
#include <alignment/coupled_termini.hpp>
}  // namespace domain_refine
#include <alignment/spliced_terminal_path.hpp>
}  // namespace standalone
#include <alignment/marginal_alignment.hpp>
namespace standalone {
inline int coding_domains(const std::string& q, const std::string& t, RelationPaths& paths) {
    using namespace domain_refine;
    auto* memo = protein_splice::OrfMemo::active;
    if (!memo || !memo->owns(q, t) || paths.empty())
        return 0;
    ns_make_tables(1);
    memo->prepare();
    const auto primary = competitive_points(paths);
    Ledger map(q, t, primary);
    const auto& entries = memo->entries;
    std::array<std::vector<int>, 2> target_index;
    for (auto& index : target_index)
        index.assign(t.size(), -1);
    for (int id = 0; id < int(entries.size()); ++id) {
        const auto& e = entries[id];
        if (e.source_q)
            continue;
        for (int i = 0; i < int(e.peptide.size()); ++i)
            target_index[e.reverse][e.start + 3 * i] = id;
    }
    std::vector<domain_refine::Pair> jobs;
    for (int id = 0; id < int(entries.size()); ++id) {
        const auto& a = entries[id];
        if (!a.source_q)
            continue;
        std::map<int, Support> supports;
        for (int i = 0; i < int(a.peptide.size()); ++i) {
            int x = physical(a.start + 3 * i, q.size(), a.reverse), step = a.reverse ? -1 : 1;
            int y = map.to[x];
            if (y < 0)
                continue;
            bool tr = a.reverse != map.rev[x];
            int dt = tr ? -1 : 1;
            if (map.to[x + step] != y + dt || map.to[x + 2 * step] != y + 2 * dt ||
                map.rev[x] != map.rev[x + step] || map.rev[x] != map.rev[x + 2 * step])
                continue;
            int u = physical(y, t.size(), tr), other = target_index[tr][u];
            if (other < 0)
                continue;
            const auto& b = entries[other];
            int j = (u - b.start) / 3;
            if (a.peptide[i] != b.peptide[j])
                continue;
            auto& s = supports[other];
            ++s.count;
            s.syn += !map.same({x, y, map.rev[x]}) || !map.same({x + step, y + dt, map.rev[x]}) ||
                     !map.same({x + 2 * step, y + 2 * dt, map.rev[x]});
            if (s.first_q < 0) {
                s.first_q = i;
                s.first_t = j;
            }
            s.last_q = i;
            s.last_t = j;
        }
        for (auto [other, s] : supports)
            if (s.count >= 6 && s.syn >= 2 && s.last_t >= s.first_t)
                jobs.push_back({id, other, s});
    }
    std::sort(jobs.begin(), jobs.end(), [](const auto& a, const auto& b) {
        return std::make_tuple(-a.support.syn, -a.support.count, a.q, a.t) <
               std::make_tuple(-b.support.syn, -b.support.count, b.q, b.t);
    });
    long long budget = 10000000;
    const bool refine_indels = domain_refine::supported_composition(map);
    int gain = 0, mixed_cells = 360000, corridor_cells = refine_indels ? 150000 : 0;
    for (const auto& job : jobs) {
        const auto& a = entries[job.q];
        const auto& b = entries[job.t];
        auto s = job.support;
        int x = std::max(0, s.first_q - 96), xe = std::min(int(a.peptide.size()), s.last_q + 97);
        int y = std::max(0, s.first_t - 96), ye = std::min(int(b.peptide.size()), s.last_t + 97);
        if (s.syn >= 3 && s.count >= 10 && corridor_cells > 0)
            gain +=
                repair_codon_corridors(a, b, s.first_q, s.last_q, map, corridor_cells, mixed_cells);
        if (s.count == std::min(xe - x, ye - y) || !unclaimed_span(map.to, a, x, xe) ||
            !unclaimed_span(map.from, b, y, ye))
            continue;
        long long cells = 1LL * (xe - x) * (ye - y);
        if (cells > budget || cells > 3000000)
            continue;
        budget -= cells;
        auto trace = local(std::string_view(a.peptide).substr(x, xe - x),
                           std::string_view(b.peptide).substr(y, ye - y));
        gain += domain_refine::apply(a, b, x, y, trace, map);
        if (refine_indels && s.syn >= 3 && s.count >= 10)
            gain += exchange_trace(a, b, x, y, trace, map);
        // A conserved protein core constrains both reading frames. Explore
        // longer indels only in that supported domain and compare to the
        // currently selected matching before accepting any local exchange.
        if (cells <= budget && trace.score >= 80 && coding_witness(a, b, x, y, trace, map) &&
            unclaimed_span(map.to, a, x, xe) && unclaimed_span(map.from, b, y, ye)) {
            budget -= cells;
            auto alternative = local(std::string_view(a.peptide).substr(x, xe - x),
                                     std::string_view(b.peptide).substr(y, ye - y), 18, 2, 1);
            if (alternative.codons != trace.codons)
                gain += domain_refine::apply(a, b, x, y, alternative, map);
        }
    }
    gain += domain_refine::unpaired_domains(entries, map);
    gain += domain_refine::spliced_extensions(primary, map, *memo);
    gain += domain_refine::supported_holes(map);
    int rephased = refine_indels ? domain_refine::posterior_indels(map) : 0;
    if (refine_indels)
        rephased += domain_refine::reconcile_anchored_intervals(map);
    if (refine_indels)
        rephased += domain_refine::reconcile_anchored_intervals(map, true);
    if (refine_indels)
        gain += domain_refine::linked_domains(jobs, entries, map);
    gain += domain_refine::phase_ranked_windows(entries, jobs, map);
    gain += domain_refine::bilateral_repair(map);
    gain += domain_refine::anchored_domain_tails(jobs, entries, map);
    gain += domain_refine::coupled_termini(jobs, entries, map);
    gain += domain_refine::spliced_terminal_paths(jobs, entries, map);
    rephased += posterior_coding::marginal_decode(jobs, entries, map);
    if (gain || rephased)
        paths = map.output();
    return gain;
}
}  // namespace standalone
