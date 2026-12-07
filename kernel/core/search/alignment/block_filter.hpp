#pragma once
#include <scoring/evidence.hpp>
#include <set>
extern "C" int lia_anchored_dp(const char*, int, const char*, int, int, int*, char*, int);

// Sparse path graph whose unsupported links may be unpaired, followed by
// capacity-preserving recovery from the discovered pool.
namespace lia_block_graph {
using I = std::int64_t;
using Key = std::tuple<I, I, bool>;
struct Point {
    I q, t;
    bool reverse;
    Key key() const {
        return {q, t, reverse};
    }
};
struct Result {
    std::set<Key> removed;
    std::vector<lia_native::Path> added;
    I corridors = 0, nodes = 0, structural_links = 0, recovery_sources = 0, recovery_fragments = 0,
      added_pairs = 0;
    I closed_attempts = 0, closed_cells = 0, closed_added_pairs = 0;
};
inline std::vector<Point> points(const std::vector<lia_native::Path>& paths) {
    std::vector<Point> ps;
    for (const auto& p : paths)
        for (const auto& c : lia_native::columns(p))
            if (lia_native::paired(c.op))
                ps.push_back({c.q, c.t, p.reverse});
    std::sort(ps.begin(), ps.end(),
              [](const Point& a, const Point& b) { return a.key() < b.key(); });
    ps.erase(std::unique(ps.begin(), ps.end(),
                         [](const Point& a, const Point& b) { return a.key() == b.key(); }),
             ps.end());
    return ps;
}
inline lia_native::Path path(const std::vector<Point>& ps, I a, I b) {
    const bool r = ps[a].reverse;
    lia_native::Path p{
        ps[a].q, ps[b - 1].q + 1, r ? ps[b - 1].t : ps[a].t, r ? ps[a].t + 1 : ps[b - 1].t + 1, r,
        {}};
    I run = 0;
    for (I i = a; i < b; ++i) {
        if (i > a) {
            I dq = ps[i].q - ps[i - 1].q - 1,
              dt = (r ? ps[i - 1].t - ps[i].t : ps[i].t - ps[i - 1].t) - 1;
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
}
inline Result refine(std::string_view q, std::string_view t,
                     const std::vector<lia_native::Path>& selected,
                     const std::vector<lia_native::Path>& core,
                     const std::vector<lia_native::Path>& raw) {
    Result result;
    const auto ps = points(selected), cp = points(core);
    std::vector<I> core_map(q.size(), -1);
    std::vector<bool> core_reverse(q.size());
    for (const auto& p : cp) {
        core_map[p.q] = p.t;
        core_reverse[p.q] = p.reverse;
    }
    lia_native::GammaCache gamma;
    for (I begin = 0; begin < I(ps.size());) {
        I end = begin + 1;
        while (end < I(ps.size())) {
            const auto& a = ps[end - 1];
            const auto& b = ps[end];
            I dq = b.q - a.q - 1, dt = (a.reverse ? a.t - b.t : b.t - a.t) - 1;
            if (a.reverse != b.reverse || dq < 0 || dt < 0 || dq + dt > 64)
                break;
            ++end;
        }
        ++result.corridors;
        I n = end - begin;
        // Nodes come from local sequence islands at several scales; retained
        // core relations are individual constraints, never a whole-case exit.
        std::vector<int> delta(n + 1);
        std::vector<bool> keep(n);
        auto node = [&](I a, I b) {
            ++delta[a];
            --delta[b];
            ++result.nodes;
        };
        for (I i = 0; i < n; ++i) {
            const auto& p = ps[begin + i];
            if (core_map[p.q] == p.t && core_reverse[p.q] == p.reverse)
                node(i, i + 1);
        }
        for (I width : {32, 64, 128, 512})
            if (n >= width) {
                for (I offset = 0;;) {
                    const auto p = path(ps, begin + offset, begin + offset + width);
                    const auto ev = lia_native::score_evidence(q, t, p, gamma);
                    const I gaps = (p.qe - p.qs) + (p.te - p.ts) - 2 * ev.paired;
                    bool supported = !ev.valid ||
                                     (4 * ev.matching >= 3 * ev.paired && 4 * gaps <= ev.paired) ||
                                     (ev.valid && ev.alternative - ev.null_upper + ev.prior >= 0.);
                    if (supported)
                        node(offset, offset + width);
                    if (offset == n - width)
                        break;
                    offset = std::min(offset + width / 4, n - width);
                }
            }
        int active = 0;
        for (I i = 0; i < n; ++i) {
            active += delta[i];
            keep[i] = active > 0;
        }
        // A structural edge carries no paired columns. Keep boundary collars
        // for endpoint uncertainty; never let a remote node pay for its middle.
        for (I i = 0; i < n;) {
            if (keep[i]) {
                ++i;
                continue;
            }
            I j = i + 1;
            while (j < n && !keep[j])
                ++j;
            if (j - i >= 256) {
                ++result.structural_links;
                for (I z = i + 64; z < j - 64; ++z)
                    result.removed.insert(ps[begin + z].key());
            }
            i = j;
        }
        begin = end;
    }
    std::vector<bool> usedq(q.size()), usedt(t.size());
    for (const auto& p : ps)
        if (!result.removed.count(p.key())) {
            usedq[p.q] = true;
            usedt[p.t] = true;
        }
    std::vector<I> freeq(q.size() + 1), freet(t.size() + 1);
    for (I i = 0; i < I(q.size()); ++i)
        freeq[i + 1] = freeq[i] + !usedq[i];
    for (I i = 0; i < I(t.size()); ++i)
        freet[i + 1] = freet[i] + !usedt[i];
    struct Proposal {
        lia_native::Path p;
        double score;
        I paired;
    };
    std::vector<Proposal> proposals;
    std::set<std::tuple<I, I, I, I, bool, std::string>> seen;
    for (const auto& p : raw) {
        if (freeq[p.qe] - freeq[p.qs] < 16 || freet[p.te] - freet[p.ts] < 16)
            continue;
        ++result.recovery_sources;
        const auto cs = lia_native::columns(p);
        auto emit = [&](std::size_t a, std::size_t b) {
            lia_native::trim(cs, a, b);
            if (a == b)
                return;
            I paired = 0;
            for (auto i = a; i < b; ++i)
                paired += lia_native::paired(cs[i].op);
            if (paired < 16)
                return;
            const auto candidate = lia_native::from_columns(cs, a, b, p.reverse);
            auto key = std::make_tuple(candidate.qs, candidate.qe, candidate.ts, candidate.te,
                                       candidate.reverse, candidate.cigar);
            if (!seen.insert(key).second)
                return;
            ++result.recovery_fragments;
            const auto ev = lia_native::score_evidence(q, t, candidate, gamma);
            if (ev.valid && ev.weighted >= std::log(100.))
                proposals.push_back({candidate, ev.weighted, paired});
        };
        std::size_t begin = 0;
        for (std::size_t i = 0; i < cs.size(); ++i)
            if (lia_native::paired(cs[i].op) && (usedq[cs[i].q] || usedt[cs[i].t])) {
                emit(begin, i);
                begin = i + 1;
            }
        emit(begin, cs.size());
    }
    // Reciprocal per-slot competition: a fragment must beat every distinct
    // competing relation touching either axis by the fixed evidence margin.
    struct Rival {
        double score = -1e300;
        I mate = -1;
        bool reverse = false;
        double other = -1e300;
    };
    std::vector<Rival> qr(q.size()), tr(t.size());
    auto offer = [](Rival& r, I mate, bool reverse, double score) {
        if (r.mate == mate && r.reverse == reverse) {
            r.score = std::max(r.score, score);
            return;
        }
        if (score > r.score) {
            r.other = std::max(r.other, r.score);
            r.score = score;
            r.mate = mate;
            r.reverse = reverse;
        } else
            r.other = std::max(r.other, score);
    };
    for (const auto& v : proposals)
        for (const auto& c : lia_native::columns(v.p))
            if (lia_native::paired(c.op)) {
                offer(qr[c.q], c.t, v.p.reverse, v.score);
                offer(tr[c.t], c.q, v.p.reverse, v.score);
            }
    std::stable_sort(proposals.begin(), proposals.end(),
                     [](const Proposal& a, const Proposal& b) { return a.score > b.score; });
    for (const auto& v : proposals) {
        const auto cs = lia_native::columns(v.p);
        bool acceptable = true;
        for (const auto& c : cs)
            if (lia_native::paired(c.op)) {
                const auto& a = qr[c.q];
                const auto& b = tr[c.t];
                if (usedq[c.q] || usedt[c.t] || a.mate != c.t || b.mate != c.q ||
                    a.reverse != v.p.reverse || b.reverse != v.p.reverse ||
                    v.score < a.other + std::log(2.) || v.score < b.other + std::log(2.)) {
                    acceptable = false;
                    break;
                }
            }
        if (!acceptable)
            continue;
        result.added.push_back(v.p);
        result.added_pairs += v.paired;
        for (const auto& c : cs)
            if (lia_native::paired(c.op)) {
                usedq[c.q] = true;
                usedt[c.t] = true;
            }
    }

    // Closed short gaps form a separate edge type. Both existing endpoint
    // neighborhoods must be contiguous and supported. Only currently unused
    // axes are passed to the small affine DP, and no old relation is replaced.
    auto final_points = ps;
    final_points.erase(
        std::remove_if(final_points.begin(), final_points.end(),
                       [&](const Point& p) { return result.removed.count(p.key()); }),
        final_points.end());
    for (const auto& p : result.added)
        for (const auto& c : lia_native::columns(p))
            if (lia_native::paired(c.op))
                final_points.push_back({c.q, c.t, p.reverse});
    std::sort(final_points.begin(), final_points.end(),
              [](const Point& a, const Point& b) { return a.key() < b.key(); });
    auto flank = [&](I at, I direction) {
        I matches = 0;
        const auto& start = final_points[at];
        for (I k = 0; k < 16; ++k) {
            I index = at + direction * k;
            if (index < 0 || index >= I(final_points.size()))
                return false;
            const auto& p = final_points[index];
            if (p.reverse != start.reverse || p.q != start.q + direction * k ||
                p.t != start.t + direction * k * (p.reverse ? -1 : 1))
                return false;
            int a = lia_native::base_id(q[p.q]), b = lia_native::base_id(t[p.t]);
            if (p.reverse && b >= 0)
                b = 3 - b;
            matches += a >= 0 && a == b;
        }
        return matches >= 12;
    };
    for (I i = 1; i < I(final_points.size()); ++i) {
        const auto& a = final_points[i - 1];
        const auto& b = final_points[i];
        I nq = b.q - a.q - 1, nt = (a.reverse ? a.t - b.t : b.t - a.t) - 1;
        if (a.reverse != b.reverse || nq < 1 || nt < 1 || nq > 64 || nt > 64 || !flank(i - 1, -1) ||
            !flank(i, 1))
            continue;
        if (result.closed_cells + nq * nt > 262144)
            continue;
        bool free = true;
        std::string qs(q.substr(a.q + 1, nq)), ts;
        ts.reserve(nt);
        for (I z = a.q + 1; z < b.q; ++z)
            free &= !usedq[z];
        for (I z = 0; z < nt; ++z) {
            I pos = a.t + (a.reverse ? -1 : 1) * (z + 1);
            free &= !usedt[pos];
            int base = lia_native::base_id(t[pos]);
            ts += base < 0 ? 'N' : "ACGT"[a.reverse ? 3 - base : base];
        }
        if (!free)
            continue;
        int ends[5]{};
        std::string ops(nq + nt + 1, '\0');
        result.closed_cells += nq * nt;
        ++result.closed_attempts;
        int count = lia_anchored_dp(qs.data(), int(nq), ts.data(), int(nt), 0, ends, ops.data(),
                                    int(ops.size()));
        if (count < 0)
            throw std::runtime_error("Short closed-edge DP failed");
        if (ends[1] != nq || ends[3] != nt || ends[4] <= 0)
            continue;
        ops.resize(count);
        I x = a.q + 1, y = a.t + (a.reverse ? -1 : 1);
        std::vector<lia_native::Column> cs;
        for (char op : ops) {
            cs.push_back({x, y, op});
            if (op != 'D')
                ++x;
            if (op != 'I')
                y += a.reverse ? -1 : 1;
        }
        std::size_t lo = 0, hi = cs.size();
        lia_native::trim(cs, lo, hi);
        if (lo == hi)
            continue;
        auto p = lia_native::from_columns(cs, lo, hi, a.reverse);
        I added = 0;
        for (auto z = lo; z < hi; ++z)
            if (lia_native::paired(cs[z].op)) {
                usedq[cs[z].q] = true;
                usedt[cs[z].t] = true;
                ++added;
            }
        result.added.push_back(std::move(p));
        result.added_pairs += added;
        result.closed_added_pairs += added;
    }
    return result;
}
}  // namespace lia_block_graph
