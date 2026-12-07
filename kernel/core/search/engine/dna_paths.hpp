#pragma once
#include <engine/dna_refine.hpp>

namespace standalone::dna {
template <class F> inline void runs(const Path& p, F&& visit) {
    i64 q = p.qs, v = p.reverse ? -p.te : p.ts, n = 0;
    for (char c : p.cigar) {
        if (c >= '0' && c <= '9') {
            n = 10 * n + c - '0';
            continue;
        }
        if (n <= 0)
            throw std::runtime_error("Invalid run length");
        visit(q, v, n, c);
        if (c != 'D')
            q += n;
        if (c != 'I')
            v += n;
        n = 0;
    }
    if (n)
        throw std::runtime_error("Incomplete run");
}
inline std::optional<Path> clip(const Path& p, std::array<i64, 4> bounds) {
    auto [ql, qh, tl, th] = bounds;
    if (ql <= p.qs && qh >= p.qe && tl <= p.ts && th >= p.te)
        return p;
    i64 vl = p.reverse ? -th : tl, vh = p.reverse ? -tl : th;
    struct Run {
        i64 n;
        char op;
        i64 q, v;
    };
    std::vector<Run> kept;
    runs(p, [&](i64 q, i64 v, i64 n, char op) {
        i64 lo = 0, hi = n;
        if (op != 'I' && op != 'D') {
            lo = std::max({i64(0), ql - q, vl - v});
            hi = std::min({n, qh - q, vh - v});
        } else if (op == 'I') {
            lo = std::max<i64>(0, ql - q);
            hi = std::min(n, qh - q);
            if (!(vl <= v && v <= vh))
                hi = lo;
        } else {
            lo = std::max<i64>(0, vl - v);
            hi = std::min(n, vh - v);
            if (!(ql <= q && q <= qh))
                hi = lo;
        }
        if (lo < hi)
            kept.push_back({hi - lo, op, q + (op != 'D' ? lo : 0), v + (op != 'I' ? lo : 0)});
    });
    while (!kept.empty() && (kept.back().op == 'I' || kept.back().op == 'D'))
        kept.pop_back();
    std::size_t start = 0;
    while (start < kept.size() && (kept[start].op == 'I' || kept[start].op == 'D'))
        ++start;
    if (start == kept.size())
        return {};
    i64 qs = kept[start].q, vs = kept[start].v, qn = 0, tn = 0;
    std::string ops;
    for (std::size_t i = start; i < kept.size(); ++i) {
        auto r = kept[i];
        qn += r.op != 'D' ? r.n : 0;
        tn += r.op != 'I' ? r.n : 0;
        ops.append(r.n, r.op);
    }
    return Path{qs,
                qs + qn,
                p.reverse ? -vs - tn : vs,
                p.reverse ? -vs : vs + tn,
                p.reverse,
                standalone::cigar(ops),
                p.id};
}
inline std::vector<std::pair<i64, i64>> comparison_pairs(const Paths& paths) {
    i64 n = paths.size(), total = n * (n - 1) / 2, admitted = std::min<i64>(200000, total);
    if (!admitted)
        return {};
    std::set<std::pair<i64, i64>> priority, seen;
    std::vector<std::pair<i64, i64>> out;
    for (int axis : {0, 1}) {
        std::vector<i64> order(n);
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](i64 i, i64 j) {
            return std::make_pair(axis ? paths[i].ts : paths[i].qs, i) <
                   std::make_pair(axis ? paths[j].ts : paths[j].qs, j);
        });
        for (i64 i = 1; i < n; ++i)
            priority.insert(std::minmax(order[i - 1], order[i]));
    }
    auto add = [&](auto pair) {
        if (i64(out.size()) < admitted && seen.insert(pair).second)
            out.push_back(pair);
    };
    for (auto p : priority)
        add(p);
    i64 stride = total / 2 + 1;
    while (std::gcd(stride, total) != 1)
        ++stride;
    for (i64 sample = 0; i64(out.size()) < admitted && sample < total; ++sample) {
        i64 rank = (total / 2 + sample * stride) % total, lo = 0, hi = n - 1;
        while (lo + 1 < hi) {
            i64 mid = (lo + hi) / 2, prefix = mid * (2 * n - mid - 1) / 2;
            if (prefix <= rank)
                lo = mid;
            else
                hi = mid;
        }
        i64 prefix = lo * (2 * n - lo - 1) / 2;
        add(std::make_pair(lo, lo + 1 + rank - prefix));
    }
    return out;
}
inline Paths resolve_tails(const Paths& paths, const BlockResult& blocks) {
    std::map<std::string, std::array<i64, 4>> bounds;
    for (auto& b : blocks.blocks) {
        if (b.anchors.empty())
            continue;
        std::array<i64, 4> span{INT64_MAX, 0, INT64_MAX, 0};
        for (auto a : b.anchors) {
            i64 n = a.span ? a.span : blocks.config.k;
            span[0] = std::min(span[0], a.q);
            span[1] = std::max(span[1], a.q + n);
            span[2] = std::min(span[2], a.t);
            span[3] = std::max(span[3], a.t + n);
        }
        bounds[b.id] = span;
    }
    using Axes = std::array<Spans, 2>;
    std::vector<Axes> cores(paths.size());
    std::vector<std::array<i64, 4>> limits;
    for (std::size_t i = 0; i < paths.size(); ++i) {
        auto& p = paths[i];
        limits.push_back({p.qs, p.qe, p.ts, p.te});
        auto it = bounds.find(p.id);
        if (it == bounds.end())
            continue;
        auto [q0, q1, t0, t1] = it->second;
        runs(p, [&](i64 q, i64 v, i64 n, char op) {
            if (op == 'I' || op == 'D')
                return;
            i64 t = p.reverse ? -v : v, lo, hi, ts, te;
            if (p.reverse) {
                lo = std::max({q, q0, q + t - t1});
                hi = std::min({q + n, q1, q + t - t0});
                ts = t - (hi - q);
                te = t - (lo - q);
            } else {
                lo = std::max({q, q0, q + t0 - t});
                hi = std::min({q + n, q1, q + t1 - t});
                ts = t + lo - q;
                te = t + hi - q;
            }
            if (lo >= hi)
                return;
            if (op == '=') {
                lo = q;
                hi = q + n;
                ts = p.reverse ? t - n : t;
                te = p.reverse ? t : t + n;
            }
            cores[i][0].push_back({lo, hi});
            cores[i][1].push_back({ts, te});
        });
        for (auto& axis : cores[i])
            axis = coalesce(std::move(axis));
    }
    auto trim = [&](i64 i, i64 competitor, int axis) {
        auto& own = cores[i][axis];
        auto& other = cores[competitor][axis];
        if (own.empty() || other.empty())
            return;
        auto& p = paths[i];
        i64 low = axis ? p.ts : p.qs, high = axis ? p.te : p.qe, core_low = own.front().start,
            core_high = own.back().end;
        for (auto span : other) {
            i64 lo = std::max(span.start, low), hi = std::min(span.end, high);
            if (lo >= hi)
                continue;
            if (lo < core_low)
                limits[i][axis * 2] = std::max(limits[i][axis * 2], std::min(hi, core_low));
            if (hi > core_high)
                limits[i][axis * 2 + 1] =
                    std::min(limits[i][axis * 2 + 1], std::max(lo, core_high));
        }
    };
    for (auto [i, j] : comparison_pairs(paths)) {
        auto& a = paths[i];
        auto& b = paths[j];
        if (a.id == b.id)
            continue;
        bool qdisjoint = a.qe <= b.qs || b.qe <= a.qs, tdisjoint = a.te <= b.ts || b.te <= a.ts;
        if (qdisjoint && !tdisjoint) {
            trim(i, j, 1);
            trim(j, i, 1);
        } else if (tdisjoint && !qdisjoint) {
            trim(i, j, 0);
            trim(j, i, 0);
        }
    }
    Paths out;
    for (std::size_t i = 0; i < paths.size(); ++i) {
        auto p = clip(paths[i], limits[i]);
        if (p)
            out.push_back(std::move(*p));
    }
    return out;
}
inline Paths paired_segments(const Path& p) {
    Paths out;
    runs(p, [&](i64 q, i64 v, i64 n, char op) {
        if (op != 'I' && op != 'D')
            out.push_back({q, q + n, p.reverse ? -v - n : v, p.reverse ? -v : v + n, p.reverse,
                           std::to_string(n) + op, p.id});
    });
    return out;
}
inline auto mapping_key(const Path& p) {
    std::vector<std::array<i64, 4>> rows;
    runs(p, [&](i64 q, i64 v, i64 n, char op) {
        if (op == 'I' || op == 'D')
            return;
        if (!rows.empty() && rows.back()[1] == q && rows.back()[3] == v) {
            rows.back()[1] = q + n;
            rows.back()[3] = v + n;
        } else
            rows.push_back({q, q + n, v, v + n});
    });
    return std::make_pair(p.reverse, rows);
}
inline i64 unspecified(const Path& p) {
    i64 count = 0;
    runs(p, [&](i64, i64, i64 n, char op) {
        if (op == 'M')
            count += n;
    });
    return count;
}
inline Paths normalize(const Paths& paths) {
    using G = decltype(geometry(Path{}));
    std::map<G, std::size_t> indices;
    std::vector<Paths> groups;
    for (auto& p : paths) {
        auto [i, fresh] = indices.emplace(geometry(p), groups.size());
        if (fresh)
            groups.emplace_back();
        groups[i->second].push_back(p);
    }
    Paths queue;
    for (auto& group : groups) {
        std::set<std::pair<bool, std::string>> seen;
        Paths distinct;
        for (auto& p : group)
            if (seen.insert({p.reverse, p.cigar}).second)
                distinct.push_back(p);
        if (distinct.size() == 1)
            queue.push_back(distinct[0]);
        else
            for (auto& p : distinct) {
                auto pieces = paired_segments(p);
                queue.insert(queue.end(), pieces.begin(), pieces.end());
            }
    }
    std::map<G, Path> unique;
    while (!queue.empty()) {
        auto p = std::move(queue.back());
        queue.pop_back();
        auto key = geometry(p);
        auto it = unique.find(key);
        if (it == unique.end()) {
            unique.emplace(key, std::move(p));
            continue;
        }
        const auto prior = it->second;
        if (std::tie(p.reverse, p.cigar) == std::tie(prior.reverse, prior.cigar))
            continue;
        if (mapping_key(p) == mapping_key(prior)) {
            if (unspecified(p) < unspecified(prior))
                it->second = std::move(p);
            continue;
        }
        unique.erase(it);
        auto pieces = paired_segments(prior), other = paired_segments(p);
        pieces.insert(pieces.end(), other.begin(), other.end());
        for (auto piece : pieces) {
            i64 n = piece.qe - piece.qs;
            if (geometry(piece) == key && n > 1) {
                i64 half = n / 2;
                for (auto [start, end] : {std::pair<i64, i64>{0, half}, {half, n}})
                    queue.push_back({piece.qs + start, piece.qs + end,
                                     piece.reverse ? piece.te - end : piece.ts + start,
                                     piece.reverse ? piece.te - start : piece.ts + end,
                                     piece.reverse,
                                     std::to_string(end - start) + piece.cigar.back(), piece.id});
            } else if (geometry(piece) == key && n == 1) {
                auto found = unique.find(key);
                if (found == unique.end())
                    unique.emplace(key, piece);
                else if (std::tie(piece.reverse, piece.cigar) <
                         std::tie(found->second.reverse, found->second.cigar))
                    found->second = piece;
            } else
                queue.push_back(std::move(piece));
        }
    }
    Paths out;
    for (auto& [k, p] : unique)
        out.push_back(std::move(p));
    std::stable_sort(out.begin(), out.end(), path_less);
    return out;
}
inline Paths finalize(const RefineResult& refined, const BlockResult& blocks) {
    auto paths = refined.control;
    paths.insert(paths.end(), refined.threaded.begin(), refined.threaded.end());
    return normalize(resolve_tails(paths, blocks));
}
}  // namespace standalone::dna
