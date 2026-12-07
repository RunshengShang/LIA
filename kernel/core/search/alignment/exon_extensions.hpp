#pragma once
#include <alignment/anchored_frame_search.hpp>
namespace domain_refine {
// Score each translated neighborhood on the newly proposed spliced path.
// A conserved upstream exon alone cannot authorize a distant weak exon.
inline int commit_spliced(const protein_splice::Proposal& p, Ledger& map) {
    const auto& j = p.job;
    int n = j.peptide.size();
    std::vector<std::array<int, 3>> genome(n, std::array<int, 3>{-1, -1, -1});
    auto& source = j.source_q ? map.q : map.t;
    auto& dest = j.source_q ? map.t : map.q;
    for (auto z : p.pairs) {
        int x = physical(j.source_q ? z.q : z.t, source.size(), j.rev) - j.start;
        if (x >= 0 && x < 3 * n)
            genome[x / 3][x % 3] = j.source_q ? z.t : z.q;
    }
    std::string translated(n, '?');
    std::vector<int> same_aa(n + 1), positive(n + 1), syn(n + 1);
    for (int i = 0; i < n; ++i) {
        same_aa[i + 1] = same_aa[i];
        positive[i + 1] = positive[i];
        syn[i + 1] = syn[i];
        auto g = genome[i];
        if (*std::min_element(g.begin(), g.end()) < 0)
            continue;
        std::string codon;
        bool different = false;
        for (int k = 0; k < 3; ++k) {
            char b = dest[g[k]];
            codon += j.trev ? competitive::complement(b) : b;
            char a = source[physical(j.start + 3 * i + k, source.size(), j.rev)];
            different |= (j.rev ? competitive::complement(a) : a) != codon.back();
        }
        translated[i] = protein_splice::aa(codon, 0);
        same_aa[i + 1] += translated[i] == j.peptide[i];
        syn[i + 1] += different && translated[i] == j.peptide[i];
        positive[i + 1] += protein_splice::score_aa(translated[i], j.peptide[i]) > 0;
    }
    if (syn.back() < 3 || same_aa.back() < 12)
        return 0;
    int gain = 0;
    std::vector<Point> next;
    auto commit = [&] {
        if (!next.empty()) {
            gain += map.add(next);
            next.clear();
        }
    };
    for (int i = 0; i < n; ++i) {
        int lo = std::max(0, i - 6), hi = std::min(n, i + 7);
        if (translated[i] == '?' || same_aa[hi] - same_aa[lo] < 3 ||
            positive[hi] - positive[lo] < 5) {
            commit();
            continue;
        }
        std::array<Point, 3> codon;
        bool agreed = true;
        for (int k = 0; k < 3; ++k) {
            int x = physical(j.start + 3 * i + k, source.size(), j.rev), y = genome[i][k];
            codon[k] = j.source_q ? Point{x, y, j.rev != j.trev} : Point{y, x, j.rev != j.trev};
            agreed &= map.agrees(codon[k]);
        }
        if (agreed)
            commit();
        else
            for (auto p : codon) {
                if (map.to[p.q] < 0 && map.from[p.t] < 0)
                    next.push_back(p);
                else
                    commit();
            }
    }
    commit();
    return gain;
}
inline int spliced_extensions(const std::vector<Point>& primary, Ledger& map,
                              protein_splice::OrfMemo& memo) {
    protein_splice::Config cfg;
    cfg.min_orf = 36;
    cfg.min_anchor = 8;
    cfg.max_aa = 384;
    cfg.flank = 8192;
    cfg.cells = 32000000;
    protein_splice::Stats stats;
    std::array<std::vector<int>, 2> free_prefix;
    auto prefix = [](const std::vector<int>& axis, std::vector<int>& out) {
        out.resize(axis.size() + 1);
        for (std::size_t i = 0; i < axis.size(); ++i)
            out[i + 1] = out[i] + (axis[i] < 0);
    };
    prefix(map.to, free_prefix[0]);
    prefix(map.from, free_prefix[1]);
    auto jobs =
        protein_splice::jobs_from_catalog(map.q, map.t, primary, cfg, stats, memo, &free_prefix);
    struct Request {
        int rank, index;
    };
    std::vector<Request> requests;
    for (int i = 0; i < int(jobs.size()); ++i) {
        const auto& j = jobs[i];
        const auto& axis = j.source_q ? map.to : map.from;
        const auto& target = j.source_q ? (j.trev ? memo.tr : map.t) : (j.trev ? memo.qr : map.q);
        const auto& source = j.source_q ? (j.rev ? memo.qr : map.q) : (j.rev ? memo.tr : map.t);
        int missing = 0, syn = 0, ident = 0;
        const int lo = j.rev ? int(axis.size()) - j.end : j.start;
        const auto& prefix = free_prefix[j.source_q ? 0 : 1];
        missing = prefix[lo + j.end - j.start] - prefix[lo];
        if (missing < 9)
            continue;
        for (int k = j.anchor; k < j.anchor_end; ++k) {
            int p = j.ganchor + 3 * (k - j.anchor);
            if (protein_splice::aa(target, p) == j.peptide[k]) {
                ++ident;
                syn += source.compare(j.start + 3 * k, 3, target, p, 3) != 0;
            }
        }
        if (ident >= 6 && syn >= 2)
            requests.push_back({std::min(missing, 384) * std::min(ident, 40), i});
    }
    std::stable_sort(requests.begin(), requests.end(),
                     [](const auto& a, const auto& b) { return a.rank > b.rank; });
    int gain = 0;
    for (auto r : requests) {
        const auto& j = jobs[r.index];
        const auto& target = j.source_q ? (j.trev ? memo.tr : map.t) : (j.trev ? memo.qr : map.q);
        auto p = protein_splice::align_job(j, map.q, map.t, target, cfg, stats);
        if (p.pairs.size() <= 3u * (j.anchor_end - j.anchor))
            continue;
        gain += commit_spliced(p, map);
        if (stats.cells >= cfg.cells)
            break;
    }
    int remaining = 100000;
    for (auto r : requests) {
        if (remaining <= 0)
            break;
        gain += anchored_frame_search(jobs[r.index], map, memo, remaining);
    }
    return gain;
}
}  // namespace domain_refine
