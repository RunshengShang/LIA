#pragma once
#include <alignment/affine.hpp>
#include <scoring/evidence.hpp>
#include <set>
namespace locus_graph {
struct Filtered {
    std::vector<competitive::Point> pairs;
    long long removed = 0, terminal_removed = 0;
};
inline Filtered filter_unsupported(const std::string& q, const std::string& t,
                                   const std::vector<competitive::Point>& input,
                                   const std::vector<competitive::Point>& coding,
                                   const std::vector<competitive::Point>& terminal_coding = {}) {
    auto ps = input;
    std::sort(ps.begin(), ps.end());
    std::set<competitive::Point> protected_pairs(coding.begin(), coding.end());
    for (std::size_t a = 0; a < ps.size();) {
        auto p = ps[a];
        if (competitive::base(q[p.q]) < 0 ||
            q[p.q] != (p.reverse ? competitive::complement(t[p.t]) : t[p.t])) {
            ++a;
            continue;
        }
        auto b = a + 1;
        while (b < ps.size()) {
            auto x = ps[b], y = ps[b - 1];
            if (x.q != y.q + 1 || x.reverse != p.reverse || x.t != y.t + (p.reverse ? -1 : 1) ||
                competitive::base(q[x.q]) < 0 ||
                q[x.q] != (x.reverse ? competitive::complement(t[x.t]) : t[x.t]))
                break;
            ++b;
        }
        if (b - a >= 16)
            protected_pairs.insert(ps.begin() + a, ps.begin() + b);
        a = b;
    }
    lia_native::GammaCache gamma;
    std::vector<bool> removed(ps.size());
    auto path = [&](std::size_t a, std::size_t b) {
        bool rev = ps[a].reverse;
        lia_native::Path p{ps[a].q,
                           ps[b - 1].q + 1,
                           rev ? ps[b - 1].t : ps[a].t,
                           rev ? ps[a].t + 1 : ps[b - 1].t + 1,
                           rev,
                           {}};
        int run = 0;
        for (auto i = a; i < b; ++i) {
            if (i > a) {
                int dq = ps[i].q - ps[i - 1].q - 1,
                    dt = (rev ? ps[i - 1].t - ps[i].t : ps[i].t - ps[i - 1].t) - 1;
                if (dq || dt) {
                    if (run) {
                        p.cigar += std::to_string(run) + 'M';
                        run = 0;
                    }
                    if (dq)
                        p.cigar += std::to_string(dq) + 'I';
                    if (dt)
                        p.cigar += std::to_string(dt) + 'D';
                }
            }
            ++run;
        }
        if (run)
            p.cigar += std::to_string(run) + 'M';
        return p;
    };
    for (std::size_t begin = 0; begin < ps.size();) {
        auto end = begin + 1;
        while (end < ps.size()) {
            auto a = ps[end - 1], b = ps[end];
            int dq = b.q - a.q - 1, dt = (a.reverse ? a.t - b.t : b.t - a.t) - 1;
            if (a.reverse != b.reverse || dq < 0 || dt < 0 || dq + dt > 64)
                break;
            ++end;
        }
        int n = end - begin;
        // A run shorter than 256 cannot trigger interior removal. Such a group
        // also cannot expose a terminal within itself, so every score is irrelevant.
        if (n < 256) {
            begin = end;
            continue;
        }
        std::vector<bool> keep(n);
        int unsupported = 0, longest = 0;
        for (int i = 0; i < n; ++i) {
            keep[i] = protected_pairs.count(ps[begin + i]) > 0;
            unsupported = keep[i] ? 0 : unsupported + 1;
            longest = std::max(longest, unsupported);
        }
        if (longest < 256) {
            begin = end;
            continue;
        }
        // Support only increases. A successor structure visits each newly supported
        // position once and answers whether a window contains any unknown position.
        std::vector<int> next(n + 1);
        next[n] = n;
        for (int i = n; i > 0;) {
            --i;
            next[i] = keep[i] ? next[i + 1] : i;
        }
        auto find = [&](int i) {
            int root = i;
            while (next[root] != root)
                root = next[root];
            while (next[i] != i) {
                int after = next[i];
                next[i] = root;
                i = after;
            }
            return root;
        };
        auto support = [&](int a, int b) {
            for (int i = find(a); i < b; i = find(i)) {
                keep[i] = true;
                next[i] = find(i + 1);
            }
        };
        for (int width : {32, 64, 128, 512})
            if (n >= width) {
                for (int offset = 0;;) {
                    // Already supported coordinates cannot change from another witness.
                    // No evidence score or call counter is part of the returned Filtered value.
                    if (find(offset) < offset + width) {
                        auto p = path(begin + offset, begin + offset + width);
                        auto ev = lia_native::score_evidence(q, t, p, gamma);
                        auto gaps = p.qe - p.qs + p.te - p.ts - 2 * ev.paired;
                        if (!ev.valid ||
                            (4 * ev.matching >= 3 * ev.paired && 4 * gaps <= ev.paired) ||
                            (ev.alternative - ev.null_upper + ev.prior >= 0.))
                            support(offset, offset + width);
                    }
                    if (offset == n - width)
                        break;
                    offset = std::min(offset + width / 4, n - width);
                }
            }
        for (int i = 0; i < n;) {
            if (keep[i]) {
                ++i;
                continue;
            }
            int j = i + 1;
            while (j < n && !keep[j])
                ++j;
            if (j - i >= 256)
                for (int k = i + 64; k < j - 64; ++k)
                    removed[begin + k] = true;
            i = j;
        }
        begin = end;
    }
    protected_pairs.insert(terminal_coding.begin(), terminal_coding.end());
    Filtered out;
    std::vector<competitive::Point> supported;
    std::vector<std::size_t> original_index;
    for (std::size_t i = 0; i < ps.size(); ++i)
        if (removed[i])
            ++out.removed;
        else {
            supported.push_back(ps[i]);
            original_index.push_back(i);
        }
    // Once a nonhomologous interior has been separated, the retained flanks have
    // free endpoints. Optimize these endpoints against the unpaired state instead
    // of keeping fixed-width collars of unrelated sequence. The immutable exact
    // cores remain; only substantial negative-score extensions are discarded.
    for (std::size_t begin = 0; begin < supported.size();) {
        auto end = begin + 1;
        while (end < supported.size()) {
            auto a = supported[end - 1], b = supported[end];
            int dq = b.q - a.q - 1, dt = (a.reverse ? a.t - b.t : b.t - a.t) - 1;
            if (a.reverse != b.reverse || dq < 0 || dt < 0 || dq + dt > 64)
                break;
            ++end;
        }
        auto first = end, last = end;
        for (auto i = begin; i < end; ++i)
            if (protected_pairs.count(supported[i])) {
                if (first == end)
                    first = i;
                last = i;
            }
        auto lo = begin, hi = end;
        // Only endpoints newly exposed by this segmentation are free. An inherited
        // endpoint may terminate a genuine exon/structural branch; its boundary is
        // not authorized for clipping merely because local nucleotide score falls.
        auto connected = [&](std::size_t a, std::size_t b) {
            auto x = ps[a], y = ps[b];
            int dq = y.q - x.q - 1, dt = (x.reverse ? x.t - y.t : y.t - x.t) - 1;
            return x.reverse == y.reverse && dq >= 0 && dt >= 0 && dq + dt <= 64;
        };
        bool new_left = original_index[begin] > 0 && removed[original_index[begin] - 1] &&
                        connected(original_index[begin] - 1, original_index[begin]);
        bool new_right = original_index[end - 1] + 1 < ps.size() &&
                         removed[original_index[end - 1] + 1] &&
                         connected(original_index[end - 1], original_index[end - 1] + 1);
        auto edge_cost = [&](std::size_t a, std::size_t b) {
            auto x = supported[a], y = supported[b];
            int dq = y.q - x.q - 1, dt = (x.reverse ? x.t - y.t : y.t - x.t) - 1;
            return (dq ? 400 + 30 * dq : 0) + (dt ? 400 + 30 * dt : 0);
        };
        auto base_score = [&](std::size_t i) {
            auto x = supported[i];
            return competitive::substitution(q[x.q],
                                             x.reverse ? competitive::complement(t[x.t]) : t[x.t]);
        };
        if (first != end) {
            int value = 0, best = 0;
            auto boundary = first;
            for (auto i = first; i > begin;) {
                --i;
                value += base_score(i) - edge_cost(i, i + 1);
                if (value >= best) {
                    best = value;
                    boundary = i;
                }
            }
            if (new_left && boundary - begin >= 64 && best - value >= 400)
                lo = boundary;
            value = best = 0;
            boundary = last + 1;
            for (auto i = last + 1; i < end; ++i) {
                value += base_score(i) - edge_cost(i - 1, i);
                if (value >= best) {
                    best = value;
                    boundary = i + 1;
                }
            }
            if (new_right && end - boundary >= 64 && best - value >= 400)
                hi = boundary;
        }
        out.terminal_removed += (lo - begin) + (end - hi);
        out.pairs.insert(out.pairs.end(), supported.begin() + lo, supported.begin() + hi);
        begin = end;
    }
    out.removed += out.terminal_removed;
    return out;
}
}  // namespace locus_graph
