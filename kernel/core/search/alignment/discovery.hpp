#pragma once
#include <alignment/endpoints.hpp>
#include <unordered_set>

// Late, sequence-only discovery. Existing selected coordinates are immutable.
// Dense rare four-residue seeds recover coding fragments missed by 8-aa seeds.
// Independent evidence is computed on each newly emitted fragment, not on its
// already-supported seed context.
namespace cds_discovery {
using competitive::Point;
inline bool enabled = false;
struct Config {
    int k = 4, max_occ = 4, radius = 128, max_candidates = 1024;
    long long cells = 24000000;
};
struct Result {
    std::vector<Point> pairs;
    std::map<std::string, long long> counts;
};
struct Frame {
    bool rev;
    int offset;
    std::string peptide;
};
inline std::vector<Frame> frames(const std::string& s) {
    std::vector<Frame> out;
    for (bool rev : {false, true}) {
        auto z = rev ? competitive::revcomp(s) : s;
        for (int f = 0; f < 3; ++f) {
            Frame a{rev, f, {}};
            for (int x = f; x + 3 <= int(z.size()); x += 3)
                a.peptide += protein_splice::aa(z, x);
            out.push_back(std::move(a));
        }
    }
    return out;
}
inline std::uint32_t key(const std::string& s, int start, int k) {
    std::uint32_t z = 0;
    unsigned mask = 0;
    for (int j = 0; j < k; ++j) {
        unsigned a = ns_tab_aa20[(unsigned char)s[start + j]];
        if (a >= 20)
            return UINT32_MAX;
        mask |= 1u << a;
        z = (z << 5) | a;
    }
    if (__builtin_popcount(mask) < 3)
        return UINT32_MAX;
    return z;
}
struct Ext {
    int score = 0;
    std::vector<std::pair<int, int>> pairs;
};
inline Ext extend(const std::string& a, const std::string& b, int ai, int bi, int dir, int radius,
                  long long& cells, long long limit) {
    std::string q, t;
    for (int k = 0; k < radius; ++k) {
        int x = ai + dir * k;
        if (x < 0 || x >= int(a.size()) || a[x] == '*' || a[x] == 'X')
            break;
        q += a[x];
    }
    for (int k = 0; k < radius; ++k) {
        int y = bi + dir * k;
        if (y < 0 || y >= int(b.size()) || b[y] == '*' || b[y] == 'X')
            break;
        t += b[y];
    }
    int m = q.size(), n = t.size(), neg = -10000000;
    Ext out;
    if (!m || !n || cells + 1LL * m * n > limit)
        return out;
    cells += 1LL * m * n;
    using Cell = std::array<int, 3>;
    std::vector<Cell> prev(n + 1, {neg, neg, neg}), cur = prev;
    std::vector<unsigned char> trace((m + 1) * (n + 1));
    auto best = [](const Cell& c) {
        int s = 0;
        for (int k = 1; k < 3; ++k)
            if (c[k] > c[s])
                s = k;
        return s;
    };
    prev[0][0] = 0;
    for (int j = 1; j <= n; ++j) {
        prev[j][2] = -11 - j;
        trace[j] = j == 1 ? 0 : 2 << 4;
    }
    int bi0 = 0, bj0 = 0;
    for (int i = 1; i <= m; ++i) {
        std::fill(cur.begin(), cur.end(), Cell{neg, neg, neg});
        cur[0][1] = -11 - i;
        trace[i * (n + 1)] = i == 1 ? 0 : 1 << 2;
        for (int j = 1; j <= n; ++j) {
            int p = best(prev[j - 1]), pi = prev[j][1] - 1 > prev[j][0] - 12 ? 1 : 0,
                pd = cur[j - 1][2] - 1 > cur[j - 1][0] - 12 ? 2 : 0;
            cur[j][0] = prev[j - 1][p] + protein_splice::score_aa(q[i - 1], t[j - 1]);
            cur[j][1] = pi ? prev[j][1] - 1 : prev[j][0] - 12;
            cur[j][2] = pd ? cur[j - 1][2] - 1 : cur[j - 1][0] - 12;
            trace[i * (n + 1) + j] = p | (pi << 2) | (pd << 4);
            if (cur[j][0] > out.score) {
                out.score = cur[j][0];
                bi0 = i;
                bj0 = j;
            }
        }
        prev.swap(cur);
    }
    int i = bi0, j = bj0, s = 0;
    while (i || j) {
        int p = (trace[i * (n + 1) + j] >> (2 * s)) & 3;
        if (s == 0) {
            out.pairs.emplace_back(ai + dir * (i - 1), bi + dir * (j - 1));
            --i;
            --j;
        } else if (s == 1)
            --i;
        else
            --j;
        s = p;
    }
    return out;
}
inline Result refine(const std::string& q, const std::string& t, const std::vector<Point>& input,
                     const Config& cfg = {}) {
    ns_make_tables(1);
    Result out;
    out.pairs = input;
    auto& c = out.counts;
    if (q.size() > INT32_MAX || t.size() > INT32_MAX)
        throw std::invalid_argument("CDS coordinate range");
    std::vector<int> qm(q.size(), -1), tm(t.size(), -1);
    for (auto p : input) {
        if (p.q < 0 || p.t < 0 || p.q >= int(q.size()) || p.t >= int(t.size()) || qm[p.q] >= 0 ||
            tm[p.t] >= 0)
            throw std::invalid_argument("Invalid CDS primary input");
        qm[p.q] = p.t;
        tm[p.t] = p.q;
    }
    if (!enabled)
        return out;
    auto qf = frames(q), tf = frames(t);
    auto pos = [](const Frame& f, int x, int k, int len) {
        int p = f.offset + 3 * x + k;
        return f.rev ? len - 1 - p : p;
    };
    struct Hit {
        int frame, x;
    };
    std::unordered_map<std::uint32_t, std::vector<Hit>> index;
    std::unordered_map<std::uint32_t, int> qc;
    for (int f = 0; f < 6; ++f)
        for (int x = 0; x + cfg.k <= int(tf[f].peptide.size()); ++x) {
            auto k = key(tf[f].peptide, x, cfg.k);
            if (k != UINT32_MAX) {
                auto& v = index[k];
                if (v.size() <= std::size_t(cfg.max_occ))
                    v.push_back({f, x});
            }
        }
    for (const auto& f : qf)
        for (int x = 0; x + cfg.k <= int(f.peptide.size()); ++x) {
            auto k = key(f.peptide, x, cfg.k);
            if (k != UINT32_MAX)
                ++qc[k];
        }
    struct Seed {
        int a, b, x, y, free, priority;
    };
    std::vector<Seed> seeds;
    for (int a = 0; a < 6; ++a)
        for (int x = 0; x + cfg.k <= int(qf[a].peptide.size()); ++x) {
            auto k = key(qf[a].peptide, x, cfg.k);
            auto it = index.find(k);
            if (k == UINT32_MAX || qc[k] > cfg.max_occ || it == index.end() ||
                it->second.size() > std::size_t(cfg.max_occ))
                continue;
            for (auto h : it->second) {
                int free = 0;
                for (int j = 0; j < cfg.k; ++j)
                    for (int z = 0; z < 3; ++z)
                        free += qm[pos(qf[a], x + j, z, q.size())] < 0 &&
                                tm[pos(tf[h.frame], h.x + j, z, t.size())] < 0;
                if (free < 9)
                    continue;
                ++c["raw_seed_hits"];
                int priority = 0;
                for (int z = 0; z < cfg.k; ++z)
                    priority += protein_splice::score_aa(qf[a].peptide[x + z],
                                                         tf[h.frame].peptide[h.x + z]);
                for (int dir : {-1, 1}) {
                    int best = 0, value = 0;
                    for (int z = 0; z < 48; ++z) {
                        int xx = dir < 0 ? x - 1 - z : x + cfg.k + z,
                            yy = dir < 0 ? h.x - 1 - z : h.x + cfg.k + z;
                        if (xx < 0 || yy < 0 || xx >= int(qf[a].peptide.size()) ||
                            yy >= int(tf[h.frame].peptide.size()))
                            break;
                        char qa = qf[a].peptide[xx], ta = tf[h.frame].peptide[yy];
                        if (qa == '*' || ta == '*' || qa == 'X' || ta == 'X')
                            break;
                        value += protein_splice::score_aa(qa, ta);
                        best = std::max(best, value);
                        if (value < best - 18)
                            break;
                    }
                    priority += best;
                }
                if (priority >= 60)
                    seeds.push_back({a, h.frame, x, h.x, free, priority});
            }
        }
    c["seed_hits"] = seeds.size();
    std::stable_sort(seeds.begin(), seeds.end(), [](auto a, auto b) {
        return std::make_tuple(-a.priority, -a.free, a.a, a.b, a.x, a.y) <
               std::make_tuple(-b.priority, -b.free, b.a, b.b, b.x, b.y);
    });
    struct Candidate {
        std::vector<Point> ps;
        int a, b, score;
    };
    std::vector<Candidate> candidates;
    std::set<std::tuple<int, int, int, int>> visited;
    for (auto s : seeds) {
        if (c["extended_seeds"] >= cfg.max_candidates) {
            ++c["candidate_budget_rejects"];
            break;
        }
        if (c["cells"] >= cfg.cells)
            break;
        auto diag = std::make_tuple(s.a, s.b, s.x - s.y, s.x / 32);
        if (!visited.insert(diag).second)
            continue;
        ++c["extended_seeds"];
        auto left = extend(qf[s.a].peptide, tf[s.b].peptide, s.x - 1, s.y - 1, -1, cfg.radius,
                           c["cells"], cfg.cells),
             right = extend(qf[s.a].peptide, tf[s.b].peptide, s.x + cfg.k, s.y + cfg.k, 1,
                            cfg.radius, c["cells"], cfg.cells);
        auto pairs = left.pairs;
        pairs.insert(pairs.end(), right.pairs.begin(), right.pairs.end());
        int score = left.score + right.score;
        for (int z = 0; z < cfg.k; ++z) {
            pairs.emplace_back(s.x + z, s.y + z);
            score += protein_splice::score_aa(qf[s.a].peptide[s.x + z], tf[s.b].peptide[s.y + z]);
        }
        if (pairs.size() < 30 || score < 100) {
            ++c["short_or_weak_rejects"];
            continue;
        }
        Candidate p{{}, s.a, s.b, score};
        for (auto [x, y] : pairs)
            for (int z = 0; z < 3; ++z)
                p.ps.push_back({pos(qf[s.a], x, z, q.size()), pos(tf[s.b], y, z, t.size()),
                                qf[s.a].rev != tf[s.b].rev});
        std::sort(p.ps.begin(), p.ps.end());
        candidates.push_back(std::move(p));
    }
    std::stable_sort(candidates.begin(), candidates.end(), [](const auto& a, const auto& b) {
        if (a.score != b.score)
            return a.score > b.score;
        return a.ps < b.ps;
    });
    lia_native::GammaCache gamma;
    for (const auto& p : candidates) {
        // Score only intact free codons; occupied cells cannot supply confidence for
        // a new fragment and are never displaced. Split on gaps over 12 nucleotides.
        std::vector<Point> free;
        for (std::size_t i = 0; i + 2 < p.ps.size(); i += 3) {
            bool good = true;
            for (int k = 0; k < 3; ++k)
                good = good && qm[p.ps[i + k].q] < 0 && tm[p.ps[i + k].t] < 0;
            if (good)
                free.insert(free.end(), p.ps.begin() + i, p.ps.begin() + i + 3);
        }
        for (std::size_t a = 0; a < free.size();) {
            auto b = a + 1;
            while (b < free.size()) {
                auto x = free[b - 1], y = free[b];
                int dq = y.q - x.q - 1, dt = (x.reverse ? x.t - y.t : y.t - x.t) - 1;
                if (dq < 0 || dt < 0 || dq + dt > 12)
                    break;
                ++b;
            }
            if (b - a < 60) {
                a = b;
                continue;
            }
            const auto next = b;
            auto terminal_supported = [&](std::size_t start, bool left) {
                int same = 0;
                for (int z = 0; z < 4; ++z) {
                    auto i = start + 3 * z;
                    int x = free[i].q, y = std::min(free[i].t, free[i + 2].t);
                    auto qs = q.substr(x, 3), ts = t.substr(y, 3);
                    if (qf[p.a].rev)
                        qs = competitive::revcomp(qs);
                    if (tf[p.b].rev)
                        ts = competitive::revcomp(ts);
                    char ac = protein_splice::aa(qs, 0), bc = protein_splice::aa(ts, 0);
                    if (ac == '*' || bc == '*' || ac == 'X' || bc == 'X' ||
                        protein_splice::score_aa(ac, bc) <= 0)
                        return false;
                    if ((left ? z < 2 : z >= 2) && ac != bc)
                        return false;
                    same += ac == bc;
                    if (z && (free[i].q != free[i - 1].q + 1 ||
                              std::abs(free[i].t - free[i - 1].t) != 1))
                        return false;
                }
                return same >= 3;
            };
            while (b - a >= 60 && !terminal_supported(a, true)) {
                a += 3;
                c["terminal_trimmed"] += 3;
            }
            while (b - a >= 60 && !terminal_supported(b - 12, false)) {
                b -= 3;
                c["terminal_trimmed"] += 3;
            }
            if (b - a < 60) {
                a = next;
                continue;
            }
            bool rev = free[a].reverse;
            lia_native::Path path{free[a].q,
                                  free[b - 1].q + 1,
                                  rev ? free[b - 1].t : free[a].t,
                                  rev ? free[a].t + 1 : free[b - 1].t + 1,
                                  rev,
                                  {}};
            int run = 0;
            for (auto i = a; i < b; ++i) {
                if (i > a) {
                    auto x = free[i - 1], y = free[i];
                    int dq = y.q - x.q - 1, dt = (rev ? x.t - y.t : y.t - x.t) - 1;
                    if (dq || dt) {
                        if (run) {
                            path.cigar += std::to_string(run) + 'M';
                            run = 0;
                        }
                        if (dq)
                            path.cigar += std::to_string(dq) + 'I';
                        if (dt)
                            path.cigar += std::to_string(dt) + 'D';
                    }
                }
                ++run;
            }
            if (run)
                path.cigar += std::to_string(run) + 'M';
            auto ev = lia_native::score_evidence(q, t, path, gamma);
            // Protein evidence is independently recomputed on the free fragment. This
            // is a conservative heuristic score, not a calibrated E-value or p-value.
            // Composition, stop and length guards prevent an ORF alone being evidence.
            int aa_score = 0, identical = 0, na = 0;
            std::string qa, ta;
            for (auto i = a; i + 2 < b; i += 3) {
                int x = free[i].q, y = std::min(free[i].t, free[i + 2].t);
                auto qs = q.substr(x, 3), ts = t.substr(y, 3);
                if (qf[p.a].rev)
                    qs = competitive::revcomp(qs);
                if (tf[p.b].rev)
                    ts = competitive::revcomp(ts);
                char ac = protein_splice::aa(qs, 0), bc = protein_splice::aa(ts, 0);
                qa += ac;
                ta += bc;
                aa_score += protein_splice::score_aa(ac, bc);
                identical += ac == bc;
                ++na;
                if (i > a) {
                    int dq = free[i].q - free[i - 1].q - 1,
                        dt = std::abs(free[i].t - free[i - 1].t) - 1;
                    if (dq)
                        aa_score -= 11 + dq / 3;
                    if (dt)
                        aa_score -= 11 + dt / 3;
                }
            }
            double protein_margin = .267 * aa_score - std::log(36. * q.size() * t.size()) - 18.;
            bool protein = na >= 30 && protein_margin >= 0 && 5 * identical >= 2 * na &&
                           protein_splice::entropy(qa) >= 2.8 &&
                           protein_splice::entropy(ta) >= 2.8 &&
                           qa.find_first_of("*X") == std::string::npos &&
                           ta.find_first_of("*X") == std::string::npos;
            if ((!ev.valid || ev.weighted < 0) && !protein) {
                ++c["novel_evidence_rejects"];
                a = next;
                continue;
            }
            if (protein)
                ++c["protein_certified_fragments"];
            else
                ++c["dna_certified_fragments"];
            ++c["accepted_fragments"];
            for (auto i = a; i < b; ++i) {
                auto x = free[i];
                if (qm[x.q] >= 0 || tm[x.t] >= 0)
                    throw std::logic_error("CDS conflicting accepted fragment");
                qm[x.q] = x.t;
                tm[x.t] = x.q;
                out.pairs.push_back(x);
                ++c["added_pairs"];
            }
            a = next;
        }
    }
    std::sort(out.pairs.begin(), out.pairs.end());
    return out;
}
}  // namespace cds_discovery
