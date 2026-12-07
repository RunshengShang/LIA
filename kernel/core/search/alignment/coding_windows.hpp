#pragma once
namespace standalone {
// An indel pair between two aligned runs may split a conserved reading frame.
// Test codon affine paths only if both flanks support the same reading frame.
inline int repair_coding_windows(const std::string& q, const std::string& t, RelationPaths& paths) {
    auto old = competitive_points(paths);
    if (old.empty())
        return 0;
    auto rc = competitive::revcomp(t);
    ns_make_tables(1);
    struct Run {
        int qs, qe, us, ue;
        bool reverse;
    };
    std::vector<Run> runs;
    std::vector<int> partner(q.size(), -1), owner(t.size(), -1);
    std::vector<bool> strand(q.size());
    for (auto p : old) {
        partner[p.q] = p.t;
        owner[p.t] = p.q;
        strand[p.q] = p.reverse;
    }
    for (std::size_t i = 0; i < old.size();) {
        auto a = old[i];
        std::size_t j = i + 1;
        while (j < old.size() && old[j].reverse == a.reverse && old[j].q == old[j - 1].q + 1 &&
               old[j].t == old[j - 1].t + (a.reverse ? -1 : 1))
            ++j;
        int n = int(j - i), u = a.reverse ? int(t.size()) - 1 - a.t : a.t;
        if (n >= 18)
            runs.push_back({a.q, a.q + n, u, u + n, a.reverse});
        i = j;
    }
    int gain = 0;
    long long budget = 2000000;
    for (std::size_t i = 1; i < runs.size(); ++i) {
        auto a = runs[i - 1], b = runs[i];
        int m = b.qs - a.qe, n = b.us - a.ue;
        if (a.reverse != b.reverse || std::min(m, n) < 2 || std::max(m, n) > 480 ||
            std::abs(m - n) > 96 || (m - n) % 3)
            continue;
        const auto& target = a.reverse ? rc : t;
        auto physical = [&](int u) { return a.reverse ? int(t.size()) - 1 - u : u; };
        int occupied = 0;
        bool valid = true;
        for (int x = a.qe; x < b.qs; ++x)
            if (partner[x] >= 0) {
                int u = physical(partner[x]);
                valid &= strand[x] == a.reverse && u >= a.ue && u < b.us;
                ++occupied;
            }
        if (!valid || occupied == std::min(m, n))
            continue;
        for (int u = a.ue; u < b.us; ++u) {
            int x = owner[physical(u)];
            valid &= x < 0 || (x >= a.qe && x < b.qs);
        }
        if (!valid)
            continue;
        std::vector<std::pair<int, int>> best;
        int best_score = 0;
        for (int pad = 0; pad < 3; ++pad) {
            int tail = (3 - (m + pad) % 3) % 3, start = a.qe - pad, origin = a.ue - pad,
                end = b.qs + tail;
            for (bool opposite : {false, true}) {
                auto residue = [&](const std::string& dna, int x) {
                    int c = lia_synonymous::codon(dna[x], dna[x + 1], dna[x + 2]);
                    return c < 0 ? '*'
                                 : lia_synonymous::table()
                                       .aa[opposite ? lia_synonymous::reverse_codon(c) : c];
                };
                int equal = 0, syn = 0;
                bool open = true;
                for (int j = 0; j < 10; ++j) {
                    int x = j < 5 ? start - 3 * (j + 1) : end + 3 * (j - 5);
                    int u = j < 5 ? origin - 3 * (j + 1) : b.us + tail + 3 * (j - 5);
                    char one = residue(q, x), two = residue(target, u);
                    open &= one != '*' && two != '*';
                    if (one == two) {
                        ++equal;
                        syn += q.compare(x, 3, target, u, 3) != 0;
                    }
                }
                if (!open || equal < 7 || syn < 1)
                    continue;
                auto left = q.substr(start, end - start),
                     right = target.substr(origin, n + pad + tail);
                if (opposite) {
                    left = competitive::revcomp(left);
                    right = competitive::revcomp(right);
                }
                budget -= static_cast<long long>(left.size() / 3 + 1) * (right.size() / 3 + 1);
                if (budget < 0)
                    continue;
                auto aligned = endpoint_recovery::align(left, right);
                if (aligned.ops.empty() || aligned.score <= 0)
                    continue;
                auto ops = std::move(aligned.ops);
                if (opposite)
                    std::reverse(ops.begin(), ops.end());
                int x = start, u = origin, aa_pairs = 0, aa_equal = 0;
                std::vector<std::pair<int, int>> pairs;
                bool boundary = true;
                for (char op : ops) {
                    if (op == 'M') {
                        char one = residue(q, x), two = residue(target, u);
                        if (one == '*' || two == '*') {
                            boundary = false;
                            break;
                        }
                        ++aa_pairs;
                        aa_equal += one == two;
                        for (int k = 0; k < 3; ++k) {
                            if (x + k >= a.qe && x + k < b.qs && u + k >= a.ue && u + k < b.us)
                                pairs.emplace_back(x + k, physical(u + k));
                            else
                                boundary &= partner[x + k] == physical(u + k);
                        }
                    }
                    x += op == 'D' ? 0 : 3;
                    u += op == 'I' ? 0 : 3;
                }
                int strength = aligned.score + 6 * equal + 3 * syn;
                if (boundary && 2 * aa_equal >= aa_pairs && int(pairs.size()) > occupied &&
                    strength > best_score) {
                    best = std::move(pairs);
                    best_score = strength;
                }
            }
        }
        if (best.empty())
            continue;
        for (int x = a.qe; x < b.qs; ++x)
            if (partner[x] >= 0) {
                owner[partner[x]] = -1;
                partner[x] = -1;
            }
        for (auto [x, y] : best) {
            partner[x] = y;
            owner[y] = x;
            strand[x] = a.reverse;
        }
        gain += int(best.size()) - occupied;
    }
    if (gain) {
        old.clear();
        for (int x = 0; x < int(q.size()); ++x)
            if (partner[x] >= 0)
                old.push_back({x, partner[x], strand[x]});
        paths = compact_output(competitive_paths(old));
    }
    return gain;
}
}  // namespace standalone
