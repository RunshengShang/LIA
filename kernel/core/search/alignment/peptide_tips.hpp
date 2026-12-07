#pragma once
namespace standalone {
// Trace an anchored codon extension. Its free endpoint can occur anywhere
// before a stop or an occupied base, including a conserved terminal stop.
struct TipTrace {
    int score = 0;
    std::string ops;
};
inline TipTrace extend_peptide_tip(const std::string& a, const std::string& b) {
    constexpr int neg = -100000;
    int m = a.size(), n = b.size(), w = n + 1;
    using Cell = std::array<int, 3>;
    std::vector<Cell> prev(w, Cell{neg, neg, neg}), cur = prev;
    std::vector<unsigned char> trace((m + 1) * w);
    prev[0][0] = 0;
    int bi = 0, bj = 0, peak = 0;
    for (int i = 1; i <= m; ++i) {
        cur[0] = {neg, neg, neg};
        for (int j = 1; j <= n; ++j) {
            const auto& p = prev[j - 1];
            int s = p[1] > p[0] ? 1 : 0;
            if (p[2] > p[s])
                s = 2;
            char l = a[i - 1], r = b[j - 1];
            int sub = l == '*' || r == '*' ? (l == r ? 5 : neg) : protein_splice::score_aa(l, r);
            int mat = p[s] + sub, ins = std::max(prev[j][0] - 11, prev[j][1] - 2),
                del = std::max(cur[j - 1][0] - 11, cur[j - 1][2] - 2);
            cur[j] = {mat, ins, del};
            trace[i * w + j] =
                static_cast<unsigned char>(s | ((prev[j][1] - 2 > prev[j][0] - 11) ? 4 : 0) |
                                           ((cur[j - 1][2] - 2 > cur[j - 1][0] - 11) ? 8 : 0));
            if (mat > peak) {
                peak = mat;
                bi = i;
                bj = j;
            }
        }
        std::swap(prev, cur);
    }
    TipTrace out{peak, {}};
    int state = 0;
    while (bi || bj) {
        auto mark = trace[bi * w + bj];
        if (state == 0) {
            out.ops += 'M';
            --bi;
            --bj;
            state = mark & 3;
        } else if (state == 1) {
            out.ops += 'I';
            --bi;
            state = (mark & 4) ? 1 : 0;
        } else {
            out.ops += 'D';
            --bj;
            state = (mark & 8) ? 2 : 0;
        }
    }
    std::reverse(out.ops.begin(), out.ops.end());
    return out;
}
inline int recover_peptide_tips(const std::string& q, const std::string& t, RelationPaths& paths) {
    auto points = competitive_points(paths);
    if (points.empty())
        return 0;
    ns_make_tables(1);
    std::vector<bool> uq(q.size()), ut(t.size());
    for (auto p : points) {
        uq[p.q] = true;
        ut[p.t] = true;
    }
    auto rc = competitive::revcomp(t);
    const int nt = t.size();
    int gain = 0;
    long long budget = 3000000;
    for (std::size_t i = 0; i < points.size();) {
        auto a = points[i];
        auto j = i + 1;
        while (j < points.size() && points[j].reverse == a.reverse &&
               points[j].q == points[j - 1].q + 1 &&
               points[j].t == points[j - 1].t + (a.reverse ? -1 : 1))
            ++j;
        auto z = points[j - 1];
        int length = j - i;
        i = j;
        if (length < 26)
            continue;
        const auto& target = a.reverse ? rc : t;
        auto physical = [&](int y) { return a.reverse ? nt - 1 - y : y; };
        for (int dir : {-1, 1}) {
            int x = dir < 0 ? a.q - 1 : z.q + 1,
                y = dir < 0 ? physical(a.t) - 1 : physical(z.t) + 1;
            auto room = [&](int pos, int limit, const std::vector<bool>& used, bool rev) {
                int n = 0;
                while (pos >= 0 && pos < limit && n < 240 && !used[rev ? limit - 1 - pos : pos]) {
                    pos += dir;
                    ++n;
                }
                return n;
            };
            int mq = room(x, q.size(), uq, false), mt = room(y, nt, ut, a.reverse);
            if (std::min(mq, mt) < 3)
                continue;
            int merit = 0;
            std::vector<competitive::Point> best;
            for (int pad = 0; pad < 3; ++pad)
                for (bool antisense : {false, true}) {
                    auto residue = [&](const std::string& dna, int pos) {
                        int off = dir < 0 ? pos - 2 : pos;
                        int c = lia_synonymous::codon(dna[off], dna[off + 1], dna[off + 2]);
                        return c < 0 ? '?'
                                     : lia_synonymous::table()
                                           .aa[antisense ? lia_synonymous::reverse_codon(c) : c];
                    };
                    int sx = x - pad * dir, sy = y - pad * dir, ident = 0, syn = 0;
                    bool valid = true;
                    for (int h = 1; h <= 8; ++h) {
                        int l = sx - dir * 3 * h, r = sy - dir * 3 * h;
                        char u = residue(q, l), v = residue(target, r);
                        if (u == '*' || v == '*' || u == '?' || v == '?') {
                            valid = false;
                            break;
                        }
                        if (u == v) {
                            ++ident;
                            syn += q.compare(dir < 0 ? l - 2 : l, 3, target, dir < 0 ? r - 2 : r,
                                             3) != 0;
                        }
                    }
                    if (!valid || ident < 6 || (!syn && ident < 8))
                        continue;
                    auto peptide = [&](const std::string& dna, int pos, int span) {
                        std::string res;
                        for (int h = 0; h + 3 <= span; h += 3) {
                            char aa = residue(dna, pos + h * dir);
                            if (aa == '?')
                                break;
                            res += aa;
                            if (aa == '*')
                                break;
                        }
                        return res;
                    };
                    auto A = peptide(q, sx, mq + pad), B = peptide(target, sy, mt + pad);
                    budget -= static_cast<long long>(A.size()) * B.size();
                    if (budget < 0)
                        break;
                    auto aligned = extend_peptide_tip(A, B);
                    if (aligned.score < 8)
                        continue;
                    std::vector<competitive::Point> pairs;
                    int l = 0, r = 0, aa_matches = 0, codons = 0, nt_matches = 0;
                    for (char op : aligned.ops) {
                        if (op == 'M') {
                            aa_matches += A[l] == B[r];
                            ++codons;
                            for (int k = 0; k < 3; ++k) {
                                if (3 * l + k < pad || 3 * r + k < pad)
                                    continue;
                                int u = sx + dir * (3 * l + k), v = sy + dir * (3 * r + k);
                                pairs.push_back({u, physical(v), a.reverse});
                                nt_matches += q[u] == target[v];
                            }
                        }
                        l += op != 'D';
                        r += op != 'I';
                    }
                    if (pairs.empty() || 2 * aa_matches < codons ||
                        2 * nt_matches < int(pairs.size()))
                        continue;
                    int score = aligned.score + ident + syn;
                    if (score > merit) {
                        best = std::move(pairs);
                        merit = score;
                    }
                }
            for (auto p : best) {
                uq[p.q] = true;
                ut[p.t] = true;
            }
            if (!best.empty()) {
                if (dir < 0)
                    std::reverse(best.begin(), best.end());
                auto extra = competitive_paths(best);
                paths.insert(paths.end(), extra.begin(), extra.end());
                gain += best.size();
            }
        }
        if (budget < 0)
            break;
    }
    if (gain)
        paths = compact_output(paths);
    return gain;
}
}  // namespace standalone
