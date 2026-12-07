#pragma once
#include <alignment/affine.hpp>
#include <vendor/miniprot/nasw.h>
#include <cmath>
#include <set>
#include <numeric>
#include <cstdlib>
#include <iostream>
// Sequence-only, anchored protein/genome refinement. The SIMD residue solver is
// from miniprot (MIT; vendored under core/vendor/miniprot).
namespace protein_splice {
inline bool enabled = true;
using competitive::Point;
struct Stats {
    long long orfs = 0, anchored = 0, jobs = 0, cells = 0, proposals = 0, accepted = 0,
              protected_rejects = 0, score_rejects = 0, corridor_rejects = 0, phase_rejects = 0,
              added = 0, removed = 0, split_codons = 0, frameshifts = 0, budget_rejects = 0,
              subcodon_flanks = 0;
};
struct Config {
    int min_orf = 60, min_anchor = 12, max_aa = 512, flank = 4096, max_jobs = 128;
    long long cells = 128000000;
};
inline char aa(const std::string& s, int i) {
    if (i < 0 || i + 3 > int(s.size()))
        return 'X';
    int a = competitive::base(s[i]), b = competitive::base(s[i + 1]),
        c = competitive::base(s[i + 2]);
    if (a < 0 || b < 0 || c < 0)
        return 'X';
    return ns_tab_aa_i2c[ns_tab_codon[a * 16 + b * 4 + c]];
}
inline int score_aa(char a, char b) {
    return ns_mat_blosum62[ns_tab_aa20[(unsigned char)a] * 22 + ns_tab_aa20[(unsigned char)b]];
}
inline double entropy(const std::string& s) {
    int counts[26] = {};
    for (unsigned char c : s) {
        if (c < 'A' || c > 'Z') {
            int all[256] = {};
            for (unsigned char x : s)
                ++all[x];
            double h = 0;
            for (int n : all)
                if (n) {
                    double p = double(n) / s.size();
                    h -= p * std::log2(p);
                }
            return h;
        }
        ++counts[c - 'A'];
    }
    double h = 0;
    for (int n : counts)
        if (n) {
            double p = double(n) / s.size();
            h -= p * std::log2(p);
        }
    return h;
}
struct Job {
    bool source_q, rev, trev;
    int start, end, anchor, anchor_end, ganchor;
    std::string peptide;
    int potential, support;
};
struct OrientedSequences {
    std::string qr, tr;
    const std::string& q;
    const std::string& t;
    OrientedSequences(const std::string& query, const std::string& target)
        : qr(competitive::revcomp(query)), tr(competitive::revcomp(target)), q(query), t(target) {
    }
    const std::string& source(const Job& j) const {
        return j.source_q ? (j.rev ? qr : q) : (j.rev ? tr : t);
    }
    const std::string& target(const Job& j) const {
        return j.source_q ? (j.trev ? tr : t) : (j.trev ? qr : q);
    }
};
struct Proposal {
    Job job;
    std::vector<Point> pairs;
    int score = 0, splits = 0, frameshifts = 0;
};
#include <alignment/orf_catalog.hpp>
inline std::vector<Job> jobs_uncached(const std::string& q, const std::string& t,
                                      const std::vector<Point>& old, const Config& cfg, Stats& st) {
    std::vector<int> qm(q.size(), -1), tm(t.size(), -1);
    for (std::size_t i = 0; i < old.size(); ++i) {
        qm[old[i].q] = i;
        tm[old[i].t] = i;
    }
    std::vector<Job> out;
    for (bool source_q : {true, false}) {
        const auto& source = source_q ? q : t;
        const auto& target = source_q ? t : q;
        const auto& sm = source_q ? qm : tm;
        std::string tr = competitive::revcomp(target);
        for (bool rev : {false, true}) {
            std::string s = rev ? competitive::revcomp(source) : source;
            for (int frame = 0; frame < 3; ++frame) {
                int start = frame;
                std::string peptide;
                auto finish = [&]() {
                    int len = int(peptide.size());
                    if (len < cfg.min_orf || entropy(peptide) < 2.2)
                        return;
                    ++st.orfs;
                    int best = 0, ba = 0, bg = 0;
                    bool bt = false;
                    int run = 0, run_a = 0, run_g = 0, prev_g = -10;
                    bool prev_rev = false;
                    int unrepresented = 0;
                    for (int a = 0; a < len; ++a) {
                        int gs[3];
                        bool good = true, trev = false;
                        for (int k = 0; k < 3; ++k) {
                            int x = start + 3 * a + k;
                            int ox = rev ? int(source.size()) - 1 - x : x;
                            int ii = sm[ox];
                            if (ii < 0) {
                                good = false;
                                break;
                            }
                            const auto& p = old[ii];
                            bool r = p.reverse != rev;
                            if (k && trev != r) {
                                good = false;
                                break;
                            }
                            trev = r;
                            int gy = source_q ? p.t : p.q;
                            gs[k] = r ? int(target.size()) - 1 - gy : gy;
                        }
                        if (good)
                            good = gs[1] == gs[0] + 1 && gs[2] == gs[0] + 2 &&
                                   score_aa(peptide[a], aa(trev ? tr : target, gs[0])) > 0;
                        if (!good) {
                            ++unrepresented;
                            run = 0;
                            continue;
                        }
                        if (!run || gs[0] != prev_g + 3 || trev != prev_rev) {
                            run = 1;
                            run_a = a;
                            run_g = gs[0];
                        } else
                            ++run;
                        prev_g = gs[0];
                        prev_rev = trev;
                        if (run > best) {
                            best = run;
                            ba = run_a;
                            bg = run_g;
                            bt = trev;
                        }
                    }
                    if (best < cfg.min_anchor || unrepresented < 4)
                        return;
                    ++st.anchored;
                    if (ba < 6 && len - ba - best < 6)
                        return;
                    out.push_back({source_q, rev, bt, start, start + 3 * len, ba, ba + best, bg,
                                   peptide, unrepresented, best});
                };
                for (int i = frame; i + 3 <= int(s.size()); i += 3) {
                    char x = aa(s, i);
                    if (x == '*' || x == 'X') {
                        finish();
                        peptide.clear();
                        start = i + 3;
                    } else
                        peptide += x;
                }
                finish();
            }
        }
    }
    std::stable_sort(out.begin(), out.end(), [](const Job& a, const Job& b) {
        return std::make_tuple(-a.support, -a.potential, a.source_q, a.rev, a.start) <
               std::make_tuple(-b.support, -b.potential, b.source_q, b.rev, b.start);
    });
    return out;
}
inline std::vector<Job> jobs(const std::string& q, const std::string& t,
                             const std::vector<Point>& old, const Config& cfg, Stats& st) {
    auto* memo = OrfMemo::active;
    if (memo && memo->owns(q, t) && cfg.min_orf >= 30)
        return jobs_from_catalog(q, t, old, cfg, st, *memo);
    return jobs_uncached(q, t, old, cfg, st);
}
inline void decode(Proposal& p, const ns_rst_t& r, int ai, int gi, int slen, int tlen) {
    auto emit = [&](int a, int g) {
        int x = p.job.start + a, y = g;
        if (p.job.rev)
            x = slen - 1 - x;
        if (p.job.trev)
            y = tlen - 1 - y;
        if (x < 0 || x >= slen || y < 0 || y >= tlen)
            throw std::logic_error("Protein coordinate outside FASTA");
        p.pairs.push_back(p.job.source_q ? Point{x, y, p.job.rev != p.job.trev}
                                         : Point{y, x, p.job.rev != p.job.trev});
    };
    int a = ai, g = gi;
    for (int i = 0; i < r.n_cigar; ++i) {
        int op = r.cigar[i] & 15, n = r.cigar[i] >> 4;
        if (op == NS_CIGAR_M) {
            for (int k = 0; k < 3 * n; ++k)
                emit(a * 3 + k, g + k);
            a += n;
            g += 3 * n;
        } else if (op == NS_CIGAR_I)
            a += n;
        else if (op == NS_CIGAR_D)
            g += 3 * n;
        else if (op == NS_CIGAR_N || op == NS_CIGAR_F) {
            g += n;
            if (op == NS_CIGAR_F)
                ++p.frameshifts;
        } else if (op == NS_CIGAR_G) {
            ++a;
            g += n;
            ++p.frameshifts;
        } else if (op == NS_CIGAR_U || op == NS_CIGAR_V) {
            int left = op == NS_CIGAR_U ? 1 : 2, right = 3 - left;
            for (int k = 0; k < left; ++k)
                emit(a * 3 + k, g + k);
            for (int k = 0; k < right; ++k)
                emit(a * 3 + left + k, g + n - right + k);
            ++a;
            g += n;
            ++p.splits;
        } else
            throw std::logic_error("Unsupported protein CIGAR");
    }
    if (a != ai + r.aa_len || g != gi + r.nt_len)
        throw std::logic_error("Protein CIGAR consumption mismatch");
}
inline Proposal align_job(const Job& j, const std::string& q, const std::string& t,
                          const std::string& target, const Config& cfg, Stats& st) {
    Proposal p;
    p.job = j;
    const auto& source = j.source_q ? q : t;
    ns_opt_t opt;
    ns_opt_init(&opt);
    opt.xdrop = 100;
    opt.end_bonus = 10;
    auto extend = [&](bool left) {
        int a0 = left ? std::max(0, j.anchor - cfg.max_aa) : j.anchor_end,
            a1 = left ? j.anchor : std::min(int(j.peptide.size()), j.anchor_end + cfg.max_aa);
        int al = a1 - a0;
        if (al < 4)
            return;
        int g0 =
            left ? std::max(0, j.ganchor - cfg.flank) : j.ganchor + (j.anchor_end - j.anchor) * 3;
        int g1 =
            left
                ? j.ganchor
                : std::min(
                      int(target.size()),
                      g0 +
                          cfg.flank);  // The SIMD extension kernel requires at least one full nucleotide codon.
        // A 1- or 2-base flank never enters its DP and otherwise aborts in endpoint recovery.
        if (g1 - g0 < 3) {
            ++st.subcodon_flanks;
            return;
        }
        auto cost = 2LL * (g1 - g0) * al;
        if (st.cells + cost > cfg.cells) {
            ++st.budget_rejects;
            return;
        }
        st.cells += cost;
        ns_rst_t r{};
        opt.flag = left ? NS_F_EXT_LEFT : NS_F_EXT_RIGHT;
        ns_global_gs16(nullptr, target.data() + g0, g1 - g0, j.peptide.data() + a0, al, &opt, &r);
        if (r.nt_len <= 0 || r.aa_len <= 0 || r.nt_len > g1 - g0 || r.aa_len > al || r.score < 8)
            return;
        int as = left ? a1 - r.aa_len : a0, gs = left ? g1 - r.nt_len : g0;
        int na = r.aa_len, ng = r.nt_len;
        opt.flag = NS_F_CIGAR;
        r = {};
        ns_global_gs16(nullptr, target.data() + gs, ng, j.peptide.data() + as, na, &opt, &r);
        // An inferred coding extension ends at an unsupported frameshift. Keep
        // the side connected to the reliable anchor, rather than forcing a new ORF
        // through noncoding sequence beyond an exon. DNA refinement handles phase
        // changes separately; splice U/V operations remain valid coding transitions.
        auto consume = [](std::uint32_t c) {
            int op = c & 15, n = c >> 4;
            int na = 0, ng = 0;
            if (op == NS_CIGAR_M) {
                na = n;
                ng = 3 * n;
            } else if (op == NS_CIGAR_I)
                na = n;
            else if (op == NS_CIGAR_D)
                ng = 3 * n;
            else if (op == NS_CIGAR_F || op == NS_CIGAR_N)
                ng = n;
            else if (op == NS_CIGAR_G || op == NS_CIGAR_U || op == NS_CIGAR_V) {
                na = 1;
                ng = n;
            }
            return std::pair<int, int>{na, ng};
        };
        int lo = 0, hi = r.n_cigar;
        for (int k = 0; k < r.n_cigar; ++k) {
            int op = r.cigar[k] & 15;
            if (op == NS_CIGAR_F || op == NS_CIGAR_G) {
                if (left)
                    lo = k + 1;
                else {
                    hi = k;
                    break;
                }
            }
        }
        int da = 0, dg = 0;
        for (int k = 0; k < lo; ++k) {
            auto z = consume(r.cigar[k]);
            da += z.first;
            dg += z.second;
        }
        ns_rst_t clipped{};
        clipped.cigar = r.cigar + lo;
        clipped.n_cigar = std::max(0, hi - lo);
        for (int k = lo; k < hi; ++k) {
            auto z = consume(r.cigar[k]);
            clipped.aa_len += z.first;
            clipped.nt_len += z.second;
        }
        if (clipped.n_cigar)
            decode(p, clipped, as + da, gs + dg, source.size(), target.size());
        p.score += r.score;
        free(r.cigar);
    };
    extend(true);
    ns_rst_t core{};
    std::uint32_t cigar = ((j.anchor_end - j.anchor) << 4) | NS_CIGAR_M;
    core.cigar = &cigar;
    core.n_cigar = 1;
    core.aa_len = j.anchor_end - j.anchor;
    core.nt_len = 3 * core.aa_len;
    decode(p, core, j.anchor, j.ganchor, source.size(), target.size());
    for (int a = j.anchor; a < j.anchor_end; ++a)
        p.score += score_aa(j.peptide[a], aa(target, j.ganchor + 3 * (a - j.anchor)));
    extend(false);
    std::sort(p.pairs.begin(), p.pairs.end());
    p.pairs.erase(std::unique(p.pairs.begin(), p.pairs.end()), p.pairs.end());
    return p;
}
inline Proposal align_job(const Job& j, const std::string& q, const std::string& t,
                          const Config& cfg, Stats& st) {
    const auto& original = j.source_q ? t : q;
    if (!j.trev)
        return align_job(j, q, t, original, cfg, st);
    auto reverse = competitive::revcomp(original);
    return align_job(j, q, t, reverse, cfg, st);
}
inline std::set<Point> exact_cores(const std::string& q, const std::string& t,
                                   const std::vector<Point>& old) {
    std::set<Point> out;
    std::size_t a = 0;
    while (a < old.size()) {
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
            out.insert(old.begin() + a, old.begin() + b);
        a = b;
    }
    return out;
}
inline double relation_score(const std::vector<Point>& ps, const Job& j, const std::string& q,
                             const std::string& t, const OrientedSequences* cache = nullptr) {
    const auto& source = j.source_q ? q : t;
    const auto& target = j.source_q ? t : q;
    std::string owned;
    const std::string& os =
        cache ? cache->source(j) : (j.rev ? (owned = competitive::revcomp(source)) : source);
    // Only [start,end) is queried. Preserve substitution accumulation order
    // for all pairs, including those outside the job. Duplicate keys keep last.
    const long long extent = static_cast<long long>(j.end) - j.start;
    const bool bounded = extent > 0 && extent <= 65536;
    std::vector<int> local(bounded ? std::size_t(extent) : 0, -1);
    std::unordered_map<int, Point> bysource;
    double score = 0;
    for (std::size_t pair_index = 0; pair_index < ps.size(); ++pair_index) {
        auto p = ps[pair_index];
        score += competitive::substitution(q[p.q],
                                           p.reverse ? competitive::complement(t[p.t]) : t[p.t]) /
                 100.0;
        int x = j.source_q ? p.q : p.t;
        if (j.rev)
            x = int(source.size()) - 1 - x;
        if (bounded) {
            if (x >= j.start && x < j.end)
                local[x - j.start] = int(pair_index);
        } else
            bysource[x] = p;
    }
    for (int i = j.start; i + 3 <= j.end; i += 3) {
        std::string codon;
        int prev = -1;
        bool valid = true;
        for (int k = 0; k < 3; ++k) {
            Point p;
            if (bounded) {
                int index = local[i + k - j.start];
                if (index < 0) {
                    valid = false;
                    break;
                }
                p = ps[index];
            } else {
                auto it = bysource.find(i + k);
                if (it == bysource.end()) {
                    valid = false;
                    break;
                }
                p = it->second;
            }
            if ((p.reverse != j.rev) != j.trev) {
                valid = false;
                break;
            }
            int gy = j.source_q ? p.t : p.q;
            int og = j.trev ? int(target.size()) - 1 - gy : gy;
            if (k && (og <= prev || og - prev > 4096)) {
                valid = false;
                break;
            }
            prev = og;
            codon += j.trev ? competitive::complement(target[gy]) : target[gy];
        }
        if (valid) {
            char x = aa(os, i), y = aa(codon, 0);
            score += 4.0 * score_aa(x, y);
        }
    }
    return score;
}
struct CodingSignal {
    int informative = 0, syn[3] = {}, identical = 0, coherent = 0;
};
inline CodingSignal coding_signal(const std::vector<Point>& pairs, const Job& j,
                                  const std::string& q, const std::string& t,
                                  const OrientedSequences* cache = nullptr) {
    const auto& source = j.source_q ? q : t;
    const auto& target = j.source_q ? t : q;
    std::string owned_s, owned_g;
    const std::string& s =
        cache ? cache->source(j) : (j.rev ? (owned_s = competitive::revcomp(source)) : source);
    const std::string& g =
        cache ? cache->target(j) : (j.trev ? (owned_g = competitive::revcomp(target)) : target);
    // The codon loop probes only this job's source interval. A dense local index
    // avoids repeated hash allocation and lookup for bounded ORFs.
    const int extent = j.end - j.start + 5;
    const bool bounded = extent > 0 && extent <= 65536;
    std::vector<int> local;
    std::unordered_map<int, int> m;
    if (bounded)
        local.assign(extent, -1);
    for (auto p : pairs) {
        if ((p.reverse != j.rev) != j.trev)
            continue;
        int x = j.source_q ? p.q : p.t, y = j.source_q ? p.t : p.q;
        if (j.rev)
            x = int(source.size()) - 1 - x;
        if (j.trev)
            y = int(target.size()) - 1 - y;
        if (bounded) {
            if (x >= j.start && x - j.start < extent)
                local[x - j.start] = y;
        } else
            m[x] = y;
    }
    auto mapped = [&](int x, int& y) {
        if (bounded) {
            int at = x - j.start;
            if (at < 0 || at >= extent || local[at] < 0)
                return false;
            y = local[at];
            return true;
        }
        auto it = m.find(x);
        if (it == m.end())
            return false;
        y = it->second;
        return true;
    };
    CodingSignal z;
    for (int i = j.start; i + 3 <= j.end; i += 3) {
        int gy[5];
        bool core = true, full = true;
        for (int k = 0; k < 5; ++k) {
            if (!mapped(i + k, gy[k])) {
                if (k < 3)
                    core = false;
                full = false;
            }
        }
        if (!core)
            continue;
        std::string codon;
        for (int k = 0; k < 3; ++k)
            codon += g[gy[k]];
        char a = aa(s, i), b = aa(codon, 0);
        if (a == 'X' || b == 'X' || a == '*' || b == '*')
            continue;
        ++z.coherent;
        z.identical += a == b;
        if (!full)
            continue;
        for (int k = 1; k < 5; ++k)
            if (gy[k] != gy[0] + k)
                full = false;
        if (!full)
            continue;
        if (s.compare(i, 5, g, gy[0], 5) == 0)
            continue;
        ++z.informative;
        for (int f = 0; f < 3; ++f) {
            char x = aa(s, i + f), y = aa(g, gy[0] + f);
            if (x != '*' && x != 'X' && y != '*' && y != 'X')
                z.syn[f] += x == y;
        }
    }
    return z;
}
inline std::vector<Point> compete(const std::string& q, const std::string& t,
                                  const std::vector<Point>& input, std::vector<Proposal> props,
                                  Stats& st, const std::vector<Point>& coding_required = {}) {
    auto work = input;
    std::sort(work.begin(), work.end());
    auto required = exact_cores(q, t, work);
    required.insert(coding_required.begin(), coding_required.end());
    std::vector<Point> anchors(required.begin(), required.end());
    std::vector<int> left(q.size(), -1), right(q.size(), -1);
    int prior = -1, next = int(anchors.size()) - 1;
    for (int i = 0; i < int(q.size()); ++i) {
        if (prior + 1 < int(anchors.size()) && anchors[prior + 1].q <= i)
            ++prior;
        left[i] = prior;
    }
    for (int i = int(q.size()) - 1; i >= 0; --i) {
        if (next >= 0 && anchors[next].q >= i)
            --next;
        right[i] = next + 1;
    }
    auto corridor = [&](const std::vector<Point>& proposed) {
        for (auto p : proposed) {
            int li = left[p.q], ri = right[p.q];
            if (li >= 0) {
                auto a = anchors[li];
                if (a.q == p.q) {
                    if (!(a == p))
                        return false;
                    continue;
                }
                if (a.reverse != p.reverse)
                    return false;
                if (p.reverse ? p.t >= a.t : p.t <= a.t)
                    return false;
            }
            if (ri < int(anchors.size())) {
                auto a = anchors[ri];
                if (a.q == p.q) {
                    if (!(a == p))
                        return false;
                    continue;
                }
                if (a.reverse != p.reverse)
                    return false;
                if (p.reverse ? p.t <= a.t : p.t >= a.t)
                    return false;
            }
        }
        return true;
    };
    st.proposals = props.size();
    std::stable_sort(props.begin(), props.end(),
                     [](const Proposal& a, const Proposal& b) { return a.score > b.score; });
    for (auto p : props) {
        std::vector<int> qm(q.size(), -1), tm(t.size(), -1);
        for (int i = 0; i < int(work.size()); ++i) {
            qm[work[i].q] = i;
            tm[work[i].t] = i;
        }
        std::set<Point> proposed(p.pairs.begin(), p.pairs.end());
        int support = 0, novel = 0;
        for (auto x : p.pairs) {
            if (qm[x.q] >= 0 && work[qm[x.q]] == x)
                ++support;
            else
                ++novel;
        }
        if (std::getenv("LIA_PROTEIN_AUDIT"))
            std::cerr << "PROPOSAL " << p.job.source_q << " " << p.job.rev << " " << p.job.start
                      << " " << p.job.end << " " << p.score << " support " << support << " novel "
                      << novel << " ";
        if (support < 60 || novel < 9) {
            if (std::getenv("LIA_PROTEIN_AUDIT"))
                std::cerr << "support_reject\n";
            continue;
        }
        if (!corridor(p.pairs)) {
            ++st.corridor_rejects;
            if (std::getenv("LIA_PROTEIN_AUDIT"))
                std::cerr << "corridor_reject\n";
            continue;
        }
        int low = INT32_MAX, high = -1;
        for (auto x : p.pairs) {
            int s = p.job.source_q ? x.q : x.t;
            low = std::min(low, s);
            high = std::max(high, s);
        }
        std::set<int> idx;
        for (auto x : p.pairs) {
            if (qm[x.q] >= 0)
                idx.insert(qm[x.q]);
            if (tm[x.t] >= 0)
                idx.insert(tm[x.t]);
        }
        for (int k = low; k <= high; ++k) {
            int i = p.job.source_q ? qm[k] : tm[k];
            if (i >= 0)
                idx.insert(i);
        }
        std::vector<Point> removed;
        bool blocked = false;
        for (int i : idx) {
            auto x = work[i];
            removed.push_back(x);
            if (required.count(x) && !proposed.count(x))
                blocked = true;
        }
        if (blocked) {
            ++st.protected_rejects;
            if (std::getenv("LIA_PROTEIN_AUDIT"))
                std::cerr << "core_reject\n";
            continue;
        }
        // Keep old relations that fit between proposed coding anchors and consume
        // neither occupied axis. Protein gaps must not erase compatible old evidence.
        std::vector<char> usedq(q.size()), usedt(t.size());
        for (auto x : p.pairs) {
            usedq[x.q] = 1;
            usedt[x.t] = 1;
        }
        std::sort(p.pairs.begin(), p.pairs.end());
        auto base_pairs = p.pairs;
        for (auto x : removed) {
            if (usedq[x.q] || usedt[x.t])
                continue;
            auto it = std::lower_bound(base_pairs.begin(), base_pairs.end(), x);
            bool good = true;
            if (it != base_pairs.end()) {
                auto y = *it;
                good = good && x.reverse == y.reverse && (x.reverse ? x.t > y.t : x.t < y.t);
            }
            if (it != base_pairs.begin()) {
                auto y = *std::prev(it);
                good = good && x.reverse == y.reverse && (x.reverse ? x.t < y.t : x.t > y.t);
            }
            if (good) {
                p.pairs.push_back(x);
                proposed.insert(x);
                usedq[x.q] = usedt[x.t] = 1;
            }
        }
        std::sort(p.pairs.begin(), p.pairs.end());
        auto old_coding = coding_signal(removed, p.job, q, t),
             new_coding = coding_signal(p.pairs, p.job, q, t);
        int phase_advantage = new_coding.syn[0] - std::max(new_coding.syn[1], new_coding.syn[2]);
        // Require coding-specific phase evidence, not merely a stop-free DNA window.
        if (new_coding.informative < 8 || phase_advantage < 3 ||
            new_coding.identical < old_coding.identical) {
            ++st.phase_rejects;
            continue;
        }
        double before = relation_score(removed, p.job, q, t),
               after = relation_score(p.pairs, p.job, q, t);
        if (std::getenv("LIA_PROTEIN_AUDIT"))
            std::cerr << "before " << before << " after " << after << " pairs " << removed.size()
                      << " " << p.pairs.size() << "\n";
        if (after < before + 20) {
            ++st.score_rejects;
            continue;
        }
        std::vector<Point> next;
        next.reserve(work.size() + p.pairs.size());
        for (int i = 0; i < int(work.size()); ++i)
            if (!idx.count(i))
                next.push_back(work[i]);
        next.insert(next.end(), p.pairs.begin(), p.pairs.end());
        std::sort(next.begin(), next.end());
        std::vector<char> oq(q.size()), ot(t.size());
        for (auto x : next) {
            if (oq[x.q] || ot[x.t])
                throw std::logic_error("Protein competition violates capacity one");
            oq[x.q] = ot[x.t] = 1;
        }
        for (auto x : removed)
            if (!proposed.count(x))
                ++st.removed;
        std::set<Point> prev(removed.begin(), removed.end());
        for (auto x : p.pairs)
            if (!prev.count(x))
                ++st.added;
        required.insert(p.pairs.begin(), p.pairs.end());
        ++st.accepted;
        st.split_codons += p.splits;
        st.frameshifts += p.frameshifts;
        work = std::move(next);
    }
    return work;
}
inline std::vector<Point> refine(const std::string& q, const std::string& t,
                                 const std::vector<Point>& input, Stats& st, const Config& cfg = {},
                                 const std::vector<Point>& coding_required = {}) {
    ns_make_tables(1);
    auto work = input;
    std::sort(work.begin(), work.end());
    auto js = jobs(q, t, work, cfg, st);
    std::vector<Proposal> props;
    for (const auto& j : js) {
        if (st.jobs >= cfg.max_jobs)
            break;
        ++st.jobs;
        auto p = align_job(j, q, t, cfg, st);
        if (p.pairs.size() > std::size_t(j.support * 3 + 9) && p.frameshifts <= 2)
            props.push_back(std::move(p));
    }
    return compete(q, t, work, std::move(props), st, coding_required);
}

}  // namespace protein_splice
