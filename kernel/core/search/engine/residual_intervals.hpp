#pragma once
// Align residual intervals bracketed by strong, mutually compatible blocks.
// Existing base pairs on either physical axis are reserved during selection.
inline int residual_intervals(RelationPaths& paths, const std::string& q, const std::string& t,
                              const std::string& rc, const SeedViews& masks) {
    if (paths.size() < 2)
        return 0;
    std::vector<bool> qu(q.size()), tu(t.size());
    std::vector<Rectangle> anchors;
    for (const auto& p : paths) {
        int qs = p.qs, ts = p.reverse ? int(t.size()) - p.te : p.ts, x = qs, y = ts;
        const auto& target = p.reverse ? rc : t;
        int count = 0, same = 0, paired = 0;
        for (char c : p.cigar) {
            if (c >= '0' && c <= '9') {
                count = 10 * count + c - '0';
                continue;
            }
            if (c != 'D' && c != 'I') {
                for (int k = 0; k < count; ++k) {
                    qu[x + k] = true;
                    tu[p.reverse ? int(t.size()) - 1 - y - k : y + k] = true;
                    same += q[x + k] == target[y + k] && base(q[x + k]) >= 0;
                }
                paired += count;
            }
            if (c != 'D')
                x += count;
            if (c != 'I')
                y += count;
            count = 0;
        }
        if (paired >= 42 && 5 * same >= 3 * paired)
            anchors.push_back({qs, x, ts, y, p.reverse});
    }
    std::sort(anchors.begin(), anchors.end(), [](auto a, auto b) {
        return std::tie(a.qs, a.ts, a.rev) < std::tie(b.qs, b.ts, b.rev);
    });
    const int inf = std::numeric_limits<int>::max();
    std::vector<int> successor(anchors.size(), -1), predecessor(anchors.size(), -1);
    std::vector<int> forward(anchors.size(), inf), backward = forward;
    for (int i = 0; i < int(anchors.size()); ++i) {
        const auto& a = anchors[i];
        for (int j = i + 1; j < int(anchors.size()); ++j) {
            const auto& b = anchors[j];
            int x = b.qs - a.qe, y = b.ts - a.te;
            if (x > 24000)
                break;
            if (a.rev != b.rev || x < 0 || y < 0 || y > 24000)
                continue;
            if (std::max(x, y) > 8 * std::min(x, y) + 1800)
                continue;
            int cost = std::max(x, y) + std::abs(x - y) / 2;
            if (cost < forward[i]) {
                forward[i] = cost;
                successor[i] = j;
            }
            if (cost < backward[j]) {
                backward[j] = cost;
                predecessor[j] = i;
            }
        }
    }
    std::vector<Match> candidates;
    int searched = 0;
    for (int i = 0; i < int(anchors.size()); ++i) {
        int j = successor[i];
        if (j < 0 || predecessor[j] != i)
            continue;
        auto a = anchors[i], b = anchors[j];
        int x = a.qe, y = a.te, m = b.qs - x, n = b.ts - y;
        if (std::min(m, n) < 18)
            continue;
        int low = a.rev ? int(t.size()) - b.ts : y;
        if (std::count(qu.begin() + x, qu.begin() + b.qs, false) < 18 ||
            std::count(tu.begin() + low, tu.begin() + low + n, false) < 18)
            continue;
        // Include a shoulder for seed finding; the reserved-axis test prevents
        // either shoulder from consuming an existing base pair twice.
        int qs = std::max(a.qs, x - 40), ts = std::max(a.ts, y - 40);
        int qe = std::min(b.qe, b.qs + 40), te = std::min(b.te, b.ts + 40);
        auto qa = std::string_view(q).substr(qs, qe - qs);
        auto ta = std::string_view(a.rev ? rc : t).substr(ts, te - ts);
        bool small = int64_t(m) * n <= 400000;
        auto seed = masks.window(qs, qe - qs, ts, te - ts, a.rev);
        local_dna(qa, ta, qs, ts, a.rev, candidates, seed, small ? 7 : 9, true);
        if (std::min(m, n) >= 54) {
            std::string qseq(qa), tseq(ta);
            protein_splice::OrfMemo memo(qseq, tseq);
            memo.minimum_peptide = 13;
            auto graph = exon_graph::regional_model(qseq, tseq, seed);
            for (auto& node : graph.nodes) {
                if (node.syn < 2)
                    continue;
                std::sort(node.pairs.begin(), node.pairs.end());
                for (const auto& p : competitive_paths(node.pairs)) {
                    if (p.reverse)
                        continue;
                    std::string ops;
                    int run = 0;
                    for (char c : p.cigar) {
                        if (c >= '0' && c <= '9')
                            run = 10 * run + c - '0';
                        else {
                            ops.append(run, c);
                            run = 0;
                        }
                    }
                    candidates.push_back({int(qs + p.qs), int(ts + p.ts), a.rev, 145 + node.score,
                                          std::move(ops), true});
                }
            }
        }
        ++searched;
    }
    auto extra = select(candidates, q.size(), t.size(), std::move(qu), std::move(tu));
    for (auto& p : extra) {
        p.id = "residual-" + std::to_string(paths.size());
        paths.push_back(std::move(p));
    }
    return searched;
}
