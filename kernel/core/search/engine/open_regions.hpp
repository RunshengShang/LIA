#pragma once
#include <engine/firstpass_open_seeds.hpp>
inline size_t open_region_search(RelationPaths& paths, const std::string& q, const std::string& t,
                                 const std::string& rc, const std::vector<Rectangle>& primary,
                                 const std::vector<Rectangle>& secondary, const SeedViews& masks,
                                 const std::string& qr, unsigned threads = 1,
                                 bool lazy_qrc = false) {
    if (paths.empty())
        return 0;
    std::vector<bool> qu(q.size()), tu(t.size());
    std::vector<Rectangle> runs;
    for (const auto& p : paths) {
        int x = p.qs, y = p.reverse ? int(t.size()) - p.te : p.ts, count = 0;
        for (char c : p.cigar) {
            if (c >= '0' && c <= '9') {
                count = 10 * count + c - '0';
                continue;
            }
            if (c != 'D' && c != 'I') {
                std::fill(qu.begin() + x, qu.begin() + x + count, true);
                int low = p.reverse ? int(t.size()) - y - count : y;
                std::fill(tu.begin() + low, tu.begin() + low + count, true);
                if (count >= 30)
                    runs.push_back({x, x + count, y, y + count, p.reverse});
            }
            if (c != 'D')
                x += count;
            if (c != 'I')
                y += count;
            count = 0;
        }
    }
    if (runs.empty())
        return 0;
    ns_make_tables(1);
    std::vector<Match> candidates;
    for (const auto& r : runs)
        coding_boundary(r.qs, r.ts, r.qe - r.qs, r.rev, q, qr, t, rc, qu, tu, candidates, lazy_qrc);
    const char* setting = std::getenv("LIA_FIRSTPASS_OPEN_SEEDS");
    const bool filter_empty =
        lia_search::engineering && setting && std::string_view(setting) == "1";
    auto search = [&](const Rectangle& r, std::vector<Match>& candidates) {
        SeedViews local(masks.q, masks.t, masks.tr, masks.qr);
        local.packed_q = masks.packed_q;
        local.packed_t = masks.packed_t;
        const auto& oriented = r.rev ? rc : t;
        auto seed = local.window(r.qs, r.qe - r.qs, r.ts, r.te - r.ts, r.rev);

        if (filter_empty) {
            auto query = open_seed_support(seed.q, qu, r.qs, false);
            if (!query.dna)
                return;
            auto target = open_seed_support(seed.t, tu, r.ts, r.rev);
            if (!target.dna)
                return;
            corridor_rescue(r, q, oriented, qu, tu, candidates, seed);
            if (!query.peptide || !target.peptide)
                return;
        } else
            corridor_rescue(r, q, oriented, qu, tu, candidates, seed);
        auto qa = q.substr(r.qs, r.qe - r.qs), ta = oriented.substr(r.ts, r.te - r.ts);
        exon_graph::OpenRegion scope{qu, tu, r.qs, r.ts, int(qa.size()), int(ta.size()), r.rev};
        protein_splice::OrfMemo memo(qa, ta);
        memo.minimum_peptide = 13;
        memo.prepare();
        auto nodes = exon_graph::regional_candidates(memo.entries, qa, ta, seed, &scope);
        for (auto& node : nodes) {
            if (node.syn < 2 || node.identical < 8 || node.score < 55)
                continue;
            std::sort(node.pairs.begin(), node.pairs.end());
            for (const auto& p : competitive_paths(node.pairs)) {
                if (p.reverse)
                    continue;
                std::string ops;
                int n = 0;
                for (char c : p.cigar) {
                    if (c >= '0' && c <= '9')
                        n = n * 10 + c - '0';
                    else {
                        ops.append(n, c);
                        n = 0;
                    }
                }
                candidates.push_back({int(r.qs + p.qs), int(r.ts + p.ts), r.rev, 145 + node.score,
                                      std::move(ops), true});
            }
        }
    };
    lia_parallel::windows(primary, threads, candidates, search);
    lia_parallel::windows(secondary, threads, candidates, search);
    auto extra = select(candidates, q.size(), t.size(), std::move(qu), std::move(tu));
    size_t count = extra.size();
    for (auto& p : extra) {
        p.id = "open-region-" + std::to_string(paths.size());
        paths.push_back(std::move(p));
    }
    return count;
}
