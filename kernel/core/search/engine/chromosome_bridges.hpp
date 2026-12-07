#pragma once
// Local search rectangles follow neighbouring chromosome placements. Multiple
// distant target intervals may support different parts of one query tile.
struct Rectangle {
    int qs, qe, ts, te;
    bool rev;
};
inline std::vector<Rectangle> neighbourhoods(const std::map<int, std::pair<Tile, Support>>& placed,
                                             int nq, int nt) {
    std::map<std::pair<int, bool>, std::vector<std::pair<int, int>>> proposals;
    auto add = [&](int qbin, bool rev, int diagonal, int uncertainty) {
        int qs = std::max(0, qbin * tile_size - 2048),
            qe = std::min(nq, (qbin + 1) * tile_size + 2048);
        int ts = std::max(0, qs + diagonal - uncertainty),
            te = std::min(nt, qe + diagonal + uncertainty);
        if (qs < qe && ts < te)
            proposals[{qbin, rev}].emplace_back(ts, te);
    };
    for (const auto& [index, place] : placed) {
        const auto& [tile, v] = place;
        add(index, tile.reverse, v.diagonal, tile_size);
        // Join the next compatible placement on the same strand, even when
        // a repeat or a rearrangement supplied an intervening primary placement.
        for (auto next = placed.upper_bound(index); next != placed.end(); ++next) {
            int steps = next->first - index;
            if (steps > 32)
                break;
            const auto& [other, w] = next->second;
            if (tile.reverse != other.reverse ||
                std::abs(v.diagonal - w.diagonal) > steps * tile_size / 2)
                continue;
            for (int i = 1; i < steps; ++i)
                add(index + i, tile.reverse,
                    v.diagonal + int(int64_t(w.diagonal - v.diagonal) * i / steps), tile_size);
            break;
        }
    }
    std::vector<Rectangle> result;
    for (auto& [key, spans] : proposals) {
        auto [qbin, rev] = key;
        int qs = std::max(0, qbin * tile_size - 2048),
            qe = std::min(nq, (qbin + 1) * tile_size + 2048);
        std::sort(spans.begin(), spans.end());
        int start = spans[0].first, end = spans[0].second;
        for (auto [s, e] : spans) {
            if (s > end) {
                result.push_back({qs, qe, start, end, rev});
                start = s;
            }
            end = std::max(end, e);
        }
        result.push_back({qs, qe, start, end, rev});
    }
    return result;
}

// Endpoint-constrained affine DP. Work scales with corridor length and the
// allowed diagonal drift. Reject bridges that have insufficient DNA evidence.
#include <engine/bridge_score.hpp>
inline std::string bridge_trace(std::string_view q, std::string_view t) {
    const int m = q.size(), n = t.size();
    if (!m || !n || std::max(m, n) > 4096 || std::max(m, n) > 2 * std::min(m, n) + 32)
        return {};
    const int band =
        std::min(std::max(m, n), 24 + int(2 * std::sqrt(std::max(m, n))) + std::abs(m - n) / 4);
    if (std::max(m, n) >= 96 && !bridge_can_score(q, t, band))
        return {};
    constexpr int neg = -10000000;
    const int width = 2 * band + 3;
    std::vector<int> prev(width, neg), row(width, neg), vert(width, neg), vrow(width, neg);
    std::vector<int> lo(m + 1);
    std::vector<unsigned char> trace(size_t(m + 1) * width);
    prev[0] = 0;
    for (int j = 1; j <= std::min(n, band); ++j) {
        prev[j] = -7 - j;
        trace[j] = 3 | (j > 1 ? 8 : 0);
    }
    for (int i = 1; i <= m; ++i) {
        int center = int(int64_t(i) * n / m), first = std::max(0, center - band),
            last = std::min(n, center + band);
        lo[i] = first;
        std::fill(row.begin(), row.end(), neg);
        std::fill(vrow.begin(), vrow.end(), neg);
        int horizontal = neg;
        for (int j = first; j <= last; ++j) {
            const int b = j - first, up = j - lo[i - 1], diag = up - 1;
            int d = (j && diag >= 0 && diag < width) ? prev[diag] + sub(q[i - 1], t[j - 1]) : neg;
            int open = (up >= 0 && up < width) ? prev[up] - 8 : neg;
            int ext = (up >= 0 && up < width) ? vert[up] - 1 : neg;
            vrow[b] = std::max(open, ext);
            int hopen = b ? row[b - 1] - 8 : neg, hext = horizontal - 1;
            horizontal = std::max(hopen, hext);
            int score = std::max({d, vrow[b], horizontal});
            row[b] = score;
            unsigned char state = score == d ? 1 : score == vrow[b] ? 2 : 3;
            trace[size_t(i) * width + b] = state | (ext > open ? 4 : 0) | (hext > hopen ? 8 : 0);
        }
        prev.swap(row);
        vert.swap(vrow);
    }
    if (prev[n - lo[m]] < 0 && std::max(m, n) > 40)
        return {};
    int i = m, j = n, state = 0, paired = 0, same = 0;
    std::string ops;
    while (i || j) {
        int col = j - lo[i];
        if (col < 0 || col >= width)
            return {};
        const auto mark = trace[size_t(i) * width + col];
        if (!state)
            state = mark & 3;
        if (state == 1 && i && j) {
            --i;
            --j;
            ++paired;
            same += q[i] == t[j] && base(q[i]) >= 0;
            ops += 'M';
            state = 0;
        } else if (state == 2 && i) {
            --i;
            ops += 'I';
            state = mark & 4 ? 2 : 0;
        } else if (state == 3 && j) {
            --j;
            ops += 'D';
            state = mark & 8 ? 3 : 0;
        } else
            return {};
    }
    if (paired * 10 < 7 * std::max(m, n) || 100 * same < 53 * paired)
        return {};
    std::reverse(ops.begin(), ops.end());
    return ops;
}
inline int fill_bridges(RelationPaths& paths, const std::string& q, const std::string& t,
                        const std::string& rc) {
    std::sort(paths.begin(), paths.end(), [](const auto& a, const auto& b) {
        return std::tie(a.qs, a.qe) < std::tie(b.qs, b.qe);
    });
    // A bridge cannot take bases that are already claimed by a distant locus.
    std::vector<bool> usedq(q.size()), usedt(t.size());
    for (const auto& p : paths) {
        int x = p.qs, y = p.reverse ? p.te - 1 : p.ts, step = p.reverse ? -1 : 1, n = 0;
        for (char c : p.cigar) {
            if (c >= '0' && c <= '9') {
                n = n * 10 + c - '0';
                continue;
            }
            if (c != 'D' && c != 'I')
                for (int j = 0; j < n; ++j) {
                    usedq[x + j] = true;
                    usedt[y + j * step] = true;
                }
            if (c != 'D')
                x += n;
            if (c != 'I')
                y += n * step;
            n = 0;
        }
    }
    int initial = paths.size(), added = 0;
    for (int i = 0; i + 1 < initial; ++i) {
        auto a = paths[i], b = paths[i + 1];
        if (a.reverse != b.reverse)
            continue;
        int x = a.qe, qe = b.qs;
        int y = a.reverse ? int(t.size()) - a.ts : a.te,
            te = a.reverse ? int(t.size()) - b.te : b.ts;
        if (x >= qe || y >= te || qe - x > 4096 || te - y > 4096)
            continue;
        // Trace acceptance requires this many free paired bases on both axes.
        int needed = (7 * std::max(qe - x, te - y) + 9) / 10;
        if (std::min(qe - x, te - y) < needed)
            continue;
        int low = a.reverse ? int(t.size()) - te : y;
        if (std::count(usedq.begin() + x, usedq.begin() + qe, false) < needed ||
            std::count(usedt.begin() + low, usedt.begin() + low + te - y, false) < needed)
            continue;
        auto ops = bridge_trace(std::string_view(q).substr(x, qe - x),
                                std::string_view(a.reverse ? rc : t).substr(y, te - y));
        if (ops.empty())
            continue;
        int s = x, u = y;
        bool conflict = false;
        for (char op : ops) {
            if (op == 'M' && (usedq[s] || usedt[a.reverse ? int(t.size()) - 1 - u : u])) {
                conflict = true;
                break;
            }
            s += op != 'D';
            u += op != 'I';
        }
        if (conflict)
            continue;
        s = x;
        u = y;
        for (char op : ops) {
            if (op == 'M') {
                usedq[s] = true;
                usedt[a.reverse ? int(t.size()) - 1 - u : u] = true;
                ++added;
            }
            s += op != 'D';
            u += op != 'I';
        }
        paths.push_back({x, qe, a.reverse ? int(t.size()) - te : y,
                         a.reverse ? int(t.size()) - y : te, a.reverse, cigar(ops),
                         "bridge-" + std::to_string(i)});
    }
    return added;
}
