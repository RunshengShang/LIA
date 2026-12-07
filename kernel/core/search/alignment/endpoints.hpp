#pragma once
#include <alignment/protein_splice.hpp>
#include <scoring/evidence.hpp>
#include <map>

// Sequence-only boundary realignment anchored on an existing coding core.
namespace endpoint_recovery {
using competitive::Point;
inline bool ends_enabled = true, micro_enabled = true;
struct Config {
    int min_anchor = 12, max_codons = 128, max_length_difference = 24;
    long long cells = 4000000;
};
struct Edit {
    std::vector<Point> old, next;
    int gain = 0, kind = 0, qs = 0, qe = 0;
};
struct Result {
    std::vector<Point> pairs;
    std::map<std::string, long long> counts;
    std::vector<Edit> edits;
};
inline int codon_score(const std::string& q, const std::string& t, int x, int y,
                       bool prohibit_stop = true) {
    char a = protein_splice::aa(q, x), b = protein_splice::aa(t, y);
    if (a == 'X' || b == 'X' || (a == '*') != (b == '*'))
        return prohibit_stop ? -100000 : -14;
    int v = a == '*' ? 8 : 2 * protein_splice::score_aa(a, b);
    for (int k = 0; k < 3; ++k)
        v += competitive::substitution(q[x + k], t[y + k]) / 50;
    return v;
}
inline std::string codons(const std::string& s, int origin, int dir, int n) {
    std::string r;
    for (int k = 0; k < n; ++k)
        r.append(s, dir > 0 ? origin + 3 * k : origin - 3 * (k + 1), 3);
    return r;
}
struct Alignment {
    int score = -10000000;
    std::string ops;
};
inline Alignment align(const std::string& q, const std::string& t) {
    const int m = q.size() / 3, n = t.size() / 3, neg = -10000000;
    using Cell = std::array<int, 3>;
    std::vector<Cell> prev(n + 1, Cell{neg, neg, neg}), cur = prev;
    std::vector<unsigned char> tr((m + 1) * (n + 1));
    auto best = [](const Cell& c) {
        int a = 0;
        for (int k = 1; k < 3; ++k)
            if (c[k] > c[a])
                a = k;
        return a;
    };
    prev[0][0] = 0;
    for (int i = 1; i <= m; ++i) {
        std::fill(cur.begin(), cur.end(), Cell{neg, neg, neg});
        for (int j = 1; j <= n; ++j) {
            int p = best(prev[j - 1]), pi = prev[j][1] - 2 > prev[j][0] - 14 ? 1 : 0,
                pd = cur[j - 1][2] - 2 > cur[j - 1][0] - 14 ? 2 : 0;
            cur[j][0] = prev[j - 1][p] + codon_score(q, t, 3 * (i - 1), 3 * (j - 1));
            cur[j][1] = pi ? prev[j][1] - 2 : prev[j][0] - 14;
            cur[j][2] = pd ? cur[j - 1][2] - 2 : cur[j - 1][0] - 14;
            tr[i * (n + 1) + j] = p | (pi << 2) | (pd << 4);
        }
        prev.swap(cur);
    }
    Alignment a;
    a.score = prev[n][0];
    if (a.score < neg / 2)
        return a;
    int i = m, j = n, s = 0;
    while (i || j) {
        int p = (tr[i * (n + 1) + j] >> (2 * s)) & 3;
        if (s == 0) {
            if (!i || !j)
                return {};
            a.ops += 'M';
            --i;
            --j;
        } else if (s == 1) {
            if (!i)
                return {};
            a.ops += 'I';
            --i;
        } else {
            if (!j)
                return {};
            a.ops += 'D';
            --j;
        }
        s = p;
    }
    std::reverse(a.ops.begin(), a.ops.end());
    return a;
}
inline std::vector<int> ends(const std::string& s, int origin, int dir, const Config& cfg) {
    std::vector<int> out;
    for (int n = 1; n <= cfg.max_codons; ++n) {
        int x = dir > 0 ? origin + 3 * (n - 1) : origin - 3 * n;
        if (x < 0 || x + 3 > int(s.size()))
            break;
        char a = protein_splice::aa(s, x);
        if (a == 'X')
            break;
        if (a == '*') {
            if (dir > 0 && n >= 9)
                out.push_back(n);
            break;
        }
        if (dir < 0 && a == 'M' && n >= 9)
            out.push_back(n);
    }
    return out;
}
inline Result refine(const std::string& q, const std::string& t, const std::vector<Point>& input,
                     const Config& cfg = {}) {
    ns_make_tables(1);
    Result out;
    auto& counts = out.counts;
    const int nq = q.size(), nt = t.size();
    std::array<std::string, 2> sq = {q, competitive::revcomp(q)}, st = {t, competitive::revcomp(t)};
    lia_native::GammaCache gamma;
    std::vector<Point> old = input;
    if (!std::is_sorted(old.begin(), old.end()))
        std::sort(old.begin(), old.end());
    std::vector<int> qi(nq, -1), ti(nt, -1);
    for (int i = 0; i < int(old.size()); ++i) {
        auto p = old[i];
        if (p.q < 0 || p.q >= nq || p.t < 0 || p.t >= nt || qi[p.q] >= 0 || ti[p.t] >= 0)
            throw std::invalid_argument("Invalid endpoint input");
        qi[p.q] = ti[p.t] = i;
    }
    // Every queried protected point comes from the validated immutable input.
    // Its unique query coordinate therefore identifies the complete relation.
    std::vector<bool> protected_query(nq);
    for (std::size_t a = 0; a < old.size();) {
        auto p = old[a];
        char y = p.reverse ? competitive::complement(t[p.t]) : t[p.t];
        if (competitive::base(q[p.q]) < 0 || q[p.q] != y) {
            ++a;
            continue;
        }
        auto b = a + 1;
        while (b < old.size()) {
            auto x = old[b], prev = old[b - 1];
            if (x.q != prev.q + 1 || x.t != prev.t + (p.reverse ? -1 : 1) ||
                x.reverse != p.reverse || competitive::base(q[x.q]) < 0 ||
                q[x.q] != (x.reverse ? competitive::complement(t[x.t]) : t[x.t]))
                break;
            ++b;
        }
        if (b - a >= 24)
            for (auto i = a; i < b; ++i)
                protected_query[old[i].q] = true;
        a = b;
    }
    for (std::size_t i = 0; i < old.size();) {
        auto j = i + 1;
        while (j < old.size() && old[j].q == old[j - 1].q + 1 && old[j].reverse == old[i].reverse &&
               old[j].t == old[j - 1].t + (old[i].reverse ? -1 : 1))
            ++j;
        if (j - i >= std::size_t(6 * cfg.min_anchor))
            for (auto k = i + 24; k < j - 24; ++k)
                protected_query[old[k].q] = true;
        i = j;
    }
    struct CodingRegion {
        int lo, hi, x, y;
        bool a, b;
    };
    std::vector<CodingRegion> coding_regions;
    struct Core {
        int x, y, n;
        bool a, b;
    };
    std::vector<Core> cores;
    for (bool a : {false, true})
        for (int frame = 0; frame < 3; ++frame) {
            int run = 0, x0 = 0, y0 = 0, last = -10;
            bool prior = false;
            auto finish = [&]() {
                if (run >= cfg.min_anchor)
                    cores.push_back({x0, y0, run, a, prior});
                run = 0;
            };
            for (int x = frame; x + 3 <= nq; x += 3) {
                int yy[3];
                bool good = true, b = false;
                for (int k = 0; k < 3; ++k) {
                    int ox = a ? nq - 1 - x - k : x + k, index = qi[ox];
                    if (index < 0) {
                        good = false;
                        break;
                    }
                    auto p = old[index];
                    bool rev = p.reverse != a;
                    if (k && rev != b) {
                        good = false;
                        break;
                    }
                    b = rev;
                    yy[k] = b ? nt - 1 - p.t : p.t;
                }
                char ac = protein_splice::aa(sq[a], x),
                     bc = good ? protein_splice::aa(st[b], yy[0]) : 'X';
                good = good && yy[1] == yy[0] + 1 && yy[2] == yy[0] + 2 && ac != '*' && bc != '*' &&
                       ac != 'X' && bc != 'X' && protein_splice::score_aa(ac, bc) > 0;
                if (!good) {
                    finish();
                    continue;
                }
                if (run && (b != prior || yy[0] != last + 3))
                    finish();
                if (!run) {
                    x0 = x;
                    y0 = yy[0];
                }
                ++run;
                last = yy[0];
                prior = b;
            }
            finish();
        }
    counts["cores"] = cores.size();
    std::vector<Edit> edits;
    for (auto c : cores) {
        std::vector<Point> context;
        int informative = 0, syn[6] = {};
        std::string peptide;
        // Assess the reading frame across the stop-bounded coding context, so a
        // short conserved run need not contain all synonymous substitutions itself.
        int cl = c.x, ch = c.x + 3 * c.n;
        while (cl >= 3 && c.x - cl < 1536) {
            char a = protein_splice::aa(sq[c.a], cl - 3);
            if (a == '*' || a == 'X')
                break;
            cl -= 3;
        }
        while (ch + 3 <= nq && ch - c.x < 1536) {
            char a = protein_splice::aa(sq[c.a], ch);
            if (a == '*' || a == 'X')
                break;
            ch += 3;
        }
        for (int x = cl; x + 5 <= ch; x += 3) {
            int yy[5];
            bool good = true;
            peptide += protein_splice::aa(sq[c.a], x);
            for (int k = 0; k < 5; ++k) {
                int ix = qi[c.a ? nq - 1 - x - k : x + k];
                if (ix < 0 || old[ix].reverse != (c.a != c.b)) {
                    good = false;
                    break;
                }
                yy[k] = c.b ? nt - 1 - old[ix].t : old[ix].t;
                if (k && yy[k] != yy[0] + k)
                    good = false;
            }
            if (!good || std::abs((yy[0] - c.y) - (x - c.x)) > 128 || (yy[0] - c.y) % 3)
                continue;
            if (sq[c.a].compare(x, 5, st[c.b], yy[0], 5) != 0) {
                ++informative;
                auto rq = competitive::revcomp(sq[c.a].substr(x, 5)),
                     rt = competitive::revcomp(st[c.b].substr(yy[0], 5));
                for (int f = 0; f < 3; ++f) {
                    char a = protein_splice::aa(sq[c.a], x + f),
                         b = protein_splice::aa(st[c.b], yy[0] + f);
                    if (a != '*' && a != 'X' && b != '*' && b != 'X')
                        syn[f] += a == b;
                    a = protein_splice::aa(rq, f);
                    b = protein_splice::aa(rt, f);
                    if (a != '*' && a != 'X' && b != '*' && b != 'X')
                        syn[3 + f] += a == b;
                }
            }
        }
        if (informative < 8 || syn[0] - *std::max_element(syn + 1, syn + 6) < 3 ||
            protein_splice::entropy(peptide) < 2.2) {
            ++counts["phase_rejected"];
            continue;
        }
        ++counts["coding_cores"];
        coding_regions.push_back({cl, ch, c.x, c.y, c.a, c.b});
        if (!ends_enabled)
            continue;
        if (std::getenv("LIA_ENDPOINT_TRACE"))
            std::cerr << "CORE " << c.x << " " << c.y << " " << c.n << " " << c.a << " " << c.b
                      << "\n";
        for (int dir : {-1, 1}) {
            int x = dir < 0 ? c.x + 24 : c.x + 3 * c.n - 24,
                y = dir < 0 ? c.y + 24 : c.y + 3 * c.n - 24;
            auto qe = ends(sq[c.a], x, dir, cfg), te = ends(st[c.b], y, dir, cfg);
            std::vector<Edit> choices;
            for (int n : qe)
                for (int m : te) {
                    if (std::abs(m - n) > cfg.max_length_difference)
                        continue;
                    if (counts["cells"] + n * m > cfg.cells) {
                        ++counts["budget_rejected"];
                        continue;
                    }
                    counts["cells"] += n * m;
                    ++counts["attempts"];
                    auto qa = codons(sq[c.a], x, dir, n), ta = codons(st[c.b], y, dir, m);
                    auto al = align(qa, ta);
                    if (al.ops.empty())
                        continue;
                    std::vector<Point> next;
                    int i = 0, j = 0;
                    for (char op : al.ops) {
                        if (op == 'M')
                            for (int k = 0; k < 3; ++k) {
                                int xx = dir > 0 ? x + 3 * i + k : x - 3 * (i + 1) + k,
                                    yy = dir > 0 ? y + 3 * j + k : y - 3 * (j + 1) + k;
                                next.push_back(
                                    {c.a ? nq - 1 - xx : xx, c.b ? nt - 1 - yy : yy, c.a != c.b});
                            }
                        if (op != 'D')
                            ++i;
                        if (op != 'I')
                            ++j;
                    }
                    std::sort(next.begin(), next.end());
                    std::set<Point> ns(next.begin(), next.end());
                    std::set<int> footprint;
                    int lo = dir < 0 ? x - 3 * n : x, hi = dir < 0 ? x : x + 3 * n,
                        tl = dir < 0 ? y - 3 * m : y, th = dir < 0 ? y : y + 3 * m;
                    bool blocked = false;
                    for (int k = 0; k < 24; ++k) {
                        int xx = dir < 0 ? x - 24 + k : x + k, yy = dir < 0 ? y - 24 + k : y + k;
                        Point p{c.a ? nq - 1 - xx : xx, c.b ? nt - 1 - yy : yy, c.a != c.b};
                        if (!ns.count(p))
                            blocked = true;
                    }
                    for (int z = lo; z < hi; ++z) {
                        int index = qi[c.a ? nq - 1 - z : z];
                        if (index >= 0)
                            footprint.insert(index);
                    }
                    for (int z = tl; z < th; ++z) {
                        int index = ti[c.b ? nt - 1 - z : z];
                        if (index >= 0)
                            footprint.insert(index);
                    }
                    std::vector<Point> before;
                    std::map<int, int> mapping;
                    for (int idx : footprint) {
                        auto p = old[idx];
                        int xx = c.a ? nq - 1 - p.q : p.q, yy = c.b ? nt - 1 - p.t : p.t;
                        if (p.reverse != (c.a != c.b) || xx < lo - 24 || xx >= hi + 24 ||
                            yy < tl - 24 || yy >= th + 24)
                            blocked = true;
                        if (protected_query[p.q] && !ns.count(p))
                            blocked = true;
                        before.push_back(p);
                        mapping[xx] = yy;
                    }
                    if (std::getenv("LIA_ENDPOINT_TRACE"))
                        std::cerr << "END " << lo << " " << hi << " " << tl << " " << th << " "
                                  << c.a << " " << c.b << " " << dir << " blocked " << blocked
                                  << " sizes " << before.size() << " " << next.size() << " ";
                    if (blocked) {
                        ++counts["protected_or_remote_rejected"];
                        if (std::getenv("LIA_ENDPOINT_TRACE"))
                            std::cerr << "\n";
                        continue;
                    }
                    // Preserve compatible inherited columns in the small boundary footprint.
                    std::set<int> ux, uy;
                    for (auto p : next) {
                        ux.insert(p.q);
                        uy.insert(p.t);
                    }
                    for (auto p : before)
                        if (!ux.count(p.q) && !uy.count(p.t)) {
                            auto it = std::lower_bound(next.begin(), next.end(), p);
                            bool ok = true;
                            if (it != next.end())
                                ok = p.reverse == it->reverse &&
                                     (p.reverse ? p.t > it->t : p.t < it->t);
                            if (it != next.begin()) {
                                auto b = *std::prev(it);
                                ok = ok && p.reverse == b.reverse &&
                                     (p.reverse ? p.t < b.t : p.t > b.t);
                            }
                            if (ok) {
                                next.insert(it, p);
                                ux.insert(p.q);
                                uy.insert(p.t);
                            }
                        }
                    int coding_before = 0, coding_after = 0;
                    auto coding_inside = [&](Point p) {
                        int xx = c.a ? nq - 1 - p.q : p.q, yy = c.b ? nt - 1 - p.t : p.t;
                        return xx >= lo && xx < hi && yy >= tl && yy < th;
                    };
                    for (auto p : before)
                        coding_before += coding_inside(p);
                    for (auto p : next)
                        coding_after += coding_inside(p);
                    // Noncoding-side conflicts are not coding coverage. Require nondecrease
                    // within the jointly inferred coding interval on the two axes.
                    if (coding_after < coding_before) {
                        ++counts["coverage_rejected"];
                        if (std::getenv("LIA_ENDPOINT_TRACE"))
                            std::cerr << "coverage_rejected\n";
                        continue;
                    }
                    int prior_score = 0;
                    for (int z = lo; z + 3 <= hi; z += 3) {
                        auto a = mapping.find(z), b = mapping.find(z + 1), d = mapping.find(z + 2);
                        if (a != mapping.end() && b != mapping.end() && d != mapping.end() &&
                            b->second == a->second + 1 && d->second == a->second + 2)
                            prior_score += codon_score(sq[c.a], st[c.b], z, a->second, false);
                        else
                            prior_score -= 14;
                    }
                    int gain = al.score - prior_score;
                    if (std::getenv("LIA_ENDPOINT_TRACE"))
                        std::cerr << "gain " << gain << "\n";
                    if (gain < 8) {
                        ++counts["score_rejected"];
                        continue;
                    }
                    if (next == before)
                        continue;
                    choices.push_back({before, next, gain, dir, lo, hi});
                }
            // Several possible start sites may imply exactly the same coordinate edit.
            // Count coordinate alternatives, not duplicated boundary explanations.
            for (auto& e : choices) {
                std::vector<Point> removed, added;
                std::set_difference(e.old.begin(), e.old.end(), e.next.begin(), e.next.end(),
                                    std::back_inserter(removed));
                std::set_difference(e.next.begin(), e.next.end(), e.old.begin(), e.old.end(),
                                    std::back_inserter(added));
                e.old = std::move(removed);
                e.next = std::move(added);
            }
            std::sort(choices.begin(), choices.end(), [](const Edit& a, const Edit& b) {
                if (a.gain != b.gain)
                    return a.gain > b.gain;
                return std::tie(a.old, a.next) < std::tie(b.old, b.next);
            });
            std::vector<Edit> unique;
            for (const auto& e : choices) {
                std::vector<Point> novel;
                for (auto p : e.next)
                    if (qi[p.q] < 0 && ti[p.t] < 0)
                        novel.push_back(p);
                // A pre-existing coding core cannot pay for an unrelated new tail.
                // More than one newly paired codon needs its own gap-aware homology
                // evidence against independent sequence, including search multiplicity.
                if (novel.size() > 3) {
                    bool rev = novel.front().reverse;
                    lia_native::Path path{novel.front().q,
                                          novel.back().q + 1,
                                          rev ? novel.back().t : novel.front().t,
                                          rev ? novel.front().t + 1 : novel.back().t + 1,
                                          rev,
                                          {}};
                    int run = 0;
                    bool valid = true;
                    for (std::size_t i = 0; i < novel.size(); ++i) {
                        if (i) {
                            int dq = novel[i].q - novel[i - 1].q - 1,
                                dt = (rev ? novel[i - 1].t - novel[i].t
                                          : novel[i].t - novel[i - 1].t) -
                                     1;
                            if (dq < 0 || dt < 0) {
                                valid = false;
                                break;
                            }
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
                    if (!valid) {
                        ++counts["new_homology_rejected"];
                        continue;
                    }
                    auto evidence = lia_native::score_evidence(q, t, path, gamma);
                    if (!evidence.valid || evidence.weighted < 0) {
                        ++counts["new_homology_rejected"];
                        continue;
                    }
                }
                // Boundary recovery must not rewrite a long established gapless block.
                // Such a change belongs to the locus/structural model, not endpoint evidence.
                int run = 0, longest = 0;
                Point prev{-2, -2, false};
                for (auto p : e.old) {
                    run = (p.q == prev.q + 1 && p.reverse == prev.reverse &&
                           p.t == prev.t + (p.reverse ? -1 : 1))
                              ? run + 1
                              : 1;
                    longest = std::max(longest, run);
                    prev = p;
                }
                if (longest >= 6 * cfg.min_anchor) {
                    ++counts["long_primary_run_protected"];
                    continue;
                }
                bool seen = false;
                for (const auto& u : unique)
                    if (e.old == u.old && e.next == u.next)
                        seen = true;
                if (!seen)
                    unique.push_back(e);
            }
            choices = std::move(unique);
            if (choices.size() > 1 && choices[0].gain - choices[1].gain < 6) {
                ++counts["ambiguous_endpoint_rejected"];
                continue;
            }
            if (!choices.empty())
                edits.push_back(std::move(choices[0]));
        }
    }
    std::sort(edits.begin(), edits.end(), [](const Edit& a, const Edit& b) {
        if (a.gain != b.gain)
            return a.gain > b.gain;
        return a.next < b.next;
    });
    std::vector<int> qm(nq, -1), tm(nt, -1);
    std::vector<bool> reverse(nq);
    for (auto p : old) {
        qm[p.q] = p.t;
        tm[p.t] = p.q;
        reverse[p.q] = p.reverse;
    }
    for (auto& e : edits) {
        bool stale = false;
        std::set<int> qold, told;
        for (auto p : e.old) {
            qold.insert(p.q);
            told.insert(p.t);
            if (qm[p.q] != p.t || reverse[p.q] != p.reverse)
                stale = true;
        }
        for (auto p : e.next)
            if ((qm[p.q] >= 0 && !qold.count(p.q)) || (tm[p.t] >= 0 && !told.count(p.t)))
                stale = true;
        if (stale) {
            ++counts["stale_rejected"];
            continue;
        }
        for (auto p : e.old) {
            qm[p.q] = -1;
            tm[p.t] = -1;
        }
        for (auto p : e.next) {
            if (qm[p.q] >= 0 || tm[p.t] >= 0)
                throw std::logic_error("Endpoint edit capacity violation");
            qm[p.q] = p.t;
            tm[p.t] = p.q;
            reverse[p.q] = p.reverse;
        }
        ++counts[e.kind < 0 ? "accepted_start" : "accepted_stop"];
        out.edits.push_back(e);
    }
    // Complete isolated missing columns only when both axes are unoccupied,
    // both flanks retain the same diagonal, and a supported coding frame supplies
    // the other two bases of each affected codon. Existing coordinates are kept.
    if (micro_enabled)
        for (std::size_t i = 1; i < old.size(); ++i) {
            auto l = old[i - 1], r = old[i];
            int step = l.reverse ? -1 : 1;
            int n = r.q - l.q - 1;
            if (n < 1 || n > 2 || r.reverse != l.reverse || (r.t - l.t) * step - 1 != n)
                continue;
            bool available = true;
            for (int k = 1; k <= n; ++k)
                if (qm[l.q + k] >= 0 || tm[l.t + step * k] >= 0)
                    available = false;
            if (!available)
                continue;
            std::vector<Point> added;
            for (int k = 1; k <= n; ++k)
                added.push_back({l.q + k, l.t + step * k, l.reverse});
            bool certified = false;
            for (auto c : coding_regions) {
                if ((c.a != c.b) != l.reverse)
                    continue;
                bool valid = true;
                for (auto p : added) {
                    int x = c.a ? nq - 1 - p.q : p.q, y = c.b ? nt - 1 - p.t : p.t;
                    if (x < c.lo || x >= c.hi || std::abs((y - c.y) - (x - c.x)) > 128) {
                        valid = false;
                        break;
                    }
                    int z = x - ((x - c.lo) % 3), u = y - (x - z), support = 0;
                    if (z < 0 || z + 3 > nq || u < 0 || u + 3 > nt) {
                        valid = false;
                        break;
                    }
                    for (int k = 0; k < 3; ++k) {
                        int qx = c.a ? nq - 1 - z - k : z + k, ty = c.b ? nt - 1 - u - k : u + k;
                        if (qm[qx] == ty && reverse[qx] == l.reverse)
                            ++support;
                    }
                    char aa = protein_splice::aa(sq[c.a], z), bb = protein_splice::aa(st[c.b], u);
                    if (support < 2 || aa == '*' || bb == '*' || aa == 'X' || bb == 'X' ||
                        protein_splice::score_aa(aa, bb) <= 0) {
                        valid = false;
                        break;
                    }
                }
                if (valid) {
                    certified = true;
                    break;
                }
            }
            if (certified) {
                for (auto p : added) {
                    if (qm[p.q] >= 0 || tm[p.t] >= 0)
                        throw std::logic_error("Endpoint microgap capacity violation");
                    qm[p.q] = p.t;
                    tm[p.t] = p.q;
                    reverse[p.q] = p.reverse;
                }
                counts["coding_microgap_added"] += added.size();
            }
        }
    out.pairs.reserve(old.size());
    for (int x = 0; x < nq; ++x)
        if (qm[x] >= 0) {
            int y = qm[x];
            if (y >= nt || tm[y] != x)
                throw std::logic_error("Endpoint capacity violation");
            out.pairs.push_back({x, y, reverse[x]});
        }
    counts["net_pairs"] = out.pairs.size() - old.size();
    return out;
}
}  // namespace endpoint_recovery
