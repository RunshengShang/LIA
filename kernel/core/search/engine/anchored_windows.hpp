#pragma once

// In-memory paired-edge window fill. Include this from
// inside standalone::chromosome after supported_bands.hpp.
namespace anchored_windows {
struct Axis {
    int size = 0;
    std::map<int, int> covered;  // disjoint, half-open intervals; incrementally merged
    explicit Axis(int n = 0) : size(n) {
    }
    void mark(int a, int b) {
        if (a < 0 || b < a || b > size)
            throw std::runtime_error("LIA1.0.0 occupancy outside sequence");
        if (a == b)
            return;
        auto it = covered.lower_bound(a);
        if (it != covered.begin()) {
            auto prev = std::prev(it);
            if (prev->second >= a) {
                a = prev->first;
                b = std::max(b, prev->second);
                it = covered.erase(prev);
            }
        }
        while (it != covered.end() && it->first <= b) {
            b = std::max(b, it->second);
            it = covered.erase(it);
        }
        covered.emplace(a, b);
    }
    int free_from(int at, bool right, int limit) const {
        if (at < 0 || at > size)
            return 0;
        int todo = std::min(limit, right ? size - at : at);
        if (todo <= 0)
            return 0;
        if (right) {
            auto it = covered.upper_bound(at);
            if (it != covered.begin()) {
                auto p = std::prev(it);
                if (p->second > at)
                    return 0;
            }
            it = covered.lower_bound(at);
            return it != covered.end() ? std::min(todo, std::max(0, it->first - at)) : todo;
        }
        auto it = covered.lower_bound(at);
        if (it == covered.begin())
            return todo;
        --it;
        if (it->second >= at)
            return 0;
        return std::min(todo, at - it->second);
    }
};
struct Endpoint {
    int q = 0, t = 0;
    bool reverse = false, right = false;
};
struct Run {
    int qs = 0, qe = 0, ts = 0, te = 0;
    bool reverse = false;
};
struct Gap {
    int qlo = 0, qhi = 0, tlo = 0, thi = 0;
    bool reverse = false;
};
struct Addition {
    int qs = 0, qe = 0, ts = 0, te = 0;
    bool reverse = false;
    std::string cigar;
};

template <class F> inline void each_cigar(std::string_view s, F emit) {
    int n = 0;
    bool digits = false;
    for (char c : s) {
        if (c >= '0' && c <= '9') {
            digits = true;
            if (n > (INT32_MAX - (c - '0')) / 10)
                throw std::runtime_error("LIA1.0.0 CIGAR overflow");
            n = n * 10 + c - '0';
            continue;
        }
        if (!digits || n <= 0 || std::string_view("M=XID").find(c) == std::string_view::npos)
            throw std::runtime_error("LIA1.0.0 invalid CIGAR");
        emit(n, c);
        n = 0;
        digits = false;
    }
    if (digits)
        throw std::runtime_error("LIA1.0.0 incomplete CIGAR");
}
inline void add_cigar(std::string& s, int& pending, char& prev, char op) {
    if (op == '=' || op == 'X')
        op = 'M';
    if (prev && prev != op) {
        s += std::to_string(pending);
        s += prev;
        pending = 0;
    }
    prev = op;
    ++pending;
}
inline int target_free(const Axis& axis, int oriented_at, bool reverse, bool right, int reach) {
    int physical = reverse ? axis.size - oriented_at : oriented_at;
    return axis.free_from(physical, right != reverse, reach);
}
template <class P> inline void mark_path(const P& p, Axis& qaxis, Axis& taxis, int nt) {
    int x = int(p.qs), y = p.reverse ? nt - int(p.te) : int(p.ts);
    each_cigar(p.cigar, [&](int n, char op) {
        if (op != 'I' && op != 'D') {
            qaxis.mark(x, x + n);
            int a = p.reverse ? nt - y - n : y;
            taxis.mark(a, a + n);
        }
        if (op != 'D')
            x += n;
        if (op != 'I')
            y += n;
    });
}
template <class P> inline void collect_runs(const P& p, int nt, std::vector<Run>& out) {
    int x = int(p.qs), y = p.reverse ? nt - int(p.te) : int(p.ts);
    each_cigar(p.cigar, [&](int n, char op) {
        if (op != 'I' && op != 'D') {
            out.push_back({x, x + n, y, y + n, p.reverse});
            x += n;
            y += n;
        } else {
            if (op != 'D')
                x += n;
            if (op != 'I')
                y += n;
        }
    });
}
inline std::string upper_window(std::string_view s) {
    std::string out(s);
    for (char& c : out)
        if (c >= 'a' && c <= 'z')
            c = char(c - 'a' + 'A');
    return out;
}
inline Addition extend_window(const std::string& q, const std::string& oriented, const Endpoint& e,
                              int nq, int nt) {
    Addition out;
    int dq = 0, dt = 0, score = 0;
    std::vector<std::string> pieces;
    for (int step = 0; step < 6 && dq < nq && dt < nt; ++step) {
        int sq = std::min(768, nq - dq), st = std::min(768, nt - dt);
        auto a = upper_window(std::string_view(q).substr(e.right ? e.q + dq : e.q - dq - sq, sq));
        auto b =
            upper_window(std::string_view(oriented).substr(e.right ? e.t + dt : e.t - dt - st, st));
        auto ext = corridor_flank(a, b, !e.right);
        if (ext.score <= 0 || !ext.nq || !ext.nt)
            break;
        dq += ext.nq;
        dt += ext.nt;
        score += ext.score;
        pieces.push_back(std::move(ext.ops));
        if (ext.nq < sq && ext.nt < st)
            break;
    }
    if (score < 600 || std::min(dq, dt) < 12)
        return out;
    if (!e.right)
        std::reverse(pieces.begin(), pieces.end());
    int m = 0, pending = 0;
    char prev = 0;
    std::string cigar;
    for (const auto& piece : pieces)
        for (char op : piece) {
            if (op != 'I' && op != 'D') {
                op = 'M';
                ++m;
            }
            add_cigar(cigar, pending, prev, op);
        }
    if (pending) {
        cigar += std::to_string(pending);
        cigar += prev;
    }
    if (m < 12)
        return out;
    int qs = e.right ? e.q : e.q - dq, ys = e.right ? e.t : e.t - dt, ye = ys + dt;
    out = {qs,
           qs + dq,
           e.reverse ? int(oriented.size()) - ye : ys,
           e.reverse ? int(oriented.size()) - ys : ye,
           e.reverse,
           std::move(cigar)};
    return out;
}
inline standalone::Value apply(standalone::RelationPaths& paths, const std::string& q,
                               const std::string& t, const std::string& rc) {
    const int nq = int(q.size()), nt = int(t.size());
    Axis qaxis(nq), taxis(nt);
    std::vector<Run> runs;
    for (const auto& p : paths) {
        mark_path(p, qaxis, taxis, nt);
        collect_runs(p, nt, runs);
    }
    std::stable_sort(runs.begin(), runs.end(), [](const auto& a, const auto& b) {
        return std::tie(a.reverse, a.qs, a.qe, a.ts, a.te) <
               std::tie(b.reverse, b.qs, b.qe, b.ts, b.te);
    });
    std::vector<Gap> gaps;
    for (size_t i = 1; i < runs.size(); ++i) {
        const auto& a = runs[i - 1];
        const auto& b = runs[i];
        if (a.reverse != b.reverse || a.qe > b.qs || a.te > b.ts)
            continue;
        int dq = b.qs - a.qe, dt = b.ts - a.te;
        if (std::min(dq, dt) < 7 || std::max(dq, dt) > 4096)
            continue;
        if (qaxis.free_from(a.qe, true, dq) != dq ||
            target_free(taxis, a.te, a.reverse, true, dt) != dt)
            continue;
        gaps.push_back({a.qe, b.qs, a.te, b.ts, a.reverse});
    }
    std::stable_sort(gaps.begin(), gaps.end(), [](const auto& a, const auto& b) {
        return std::tie(a.reverse, a.qlo, a.tlo, a.qhi, a.thi) <
               std::tie(b.reverse, b.qlo, b.tlo, b.qhi, b.thi);
    });
    gaps.erase(std::unique(gaps.begin(), gaps.end(),
                           [](const auto& a, const auto& b) {
                               return std::tie(a.reverse, a.qlo, a.qhi, a.tlo, a.thi) ==
                                      std::tie(b.reverse, b.qlo, b.qhi, b.tlo, b.thi);
                           }),
               gaps.end());
    int pf = 0, pr = 0, af = 0, ar = 0;
    std::vector<Addition> additions;
    additions.reserve(std::min<size_t>(gaps.size(), 4096));
    for (const auto& g : gaps) {
        const auto& oriented = g.reverse ? rc : t;
        if (oriented.size() != t.size())
            throw std::runtime_error("LIA1.0.0 reverse target length mismatch");
        if (g.reverse)
            ++pr;
        else
            ++pf;
        auto fill_from = [&](Endpoint e) {
            int qn = qaxis.free_from(e.q, e.right, 4096),
                tnow = target_free(taxis, e.t, e.reverse, e.right, 4096);
            if (std::min(qn, tnow) < 7)
                return;
            auto candidate = extend_window(q, oriented, e, qn, tnow);
            if (candidate.cigar.empty())
                return;
            int x = candidate.qs, y = e.reverse ? nt - candidate.te : candidate.ts;
            each_cigar(candidate.cigar, [&](int n, char op) {
                if (op != 'I' && op != 'D') {
                    qaxis.mark(x, x + n);
                    int a = e.reverse ? nt - y - n : y;
                    taxis.mark(a, a + n);
                }
                if (op != 'D')
                    x += n;
                if (op != 'I')
                    y += n;
            });
            additions.push_back(std::move(candidate));
            if (g.reverse)
                ++ar;
            else
                ++af;
        };
        // Both original opposing anchors must have exposed this same empty
        // rectangle. Try its left edge first, then recalculate the right edge
        // against incrementally updated occupancy.
        fill_from({g.qlo, g.tlo, g.reverse, true});
        fill_from({g.qhi, g.thi, g.reverse, false});
    }
    for (size_t i = 0; i < additions.size(); ++i) {
        auto& a = additions[i];
        paths.push_back({a.qs, a.qe, a.ts, a.te, a.reverse, std::move(a.cigar),
                         "anchored-window-" + std::to_string(i)});
    }
    return standalone::Value::object(
        {{"proposals_forward", pf},
         {"proposals_reverse", pr},
         {"accepted_forward", af},
         {"accepted_reverse", ar},
         {"max_reach", 4096},
         {"occupancy_scope", "this_query_target_pair_only"},
         {"candidate_rows", additions.size()},
         {"window_budget", "Six-by-768 affine corridor calls per doubly anchored empty window"}});
}
}  // namespace anchored_windows
