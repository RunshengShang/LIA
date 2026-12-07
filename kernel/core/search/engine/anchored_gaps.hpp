#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <string>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <vector>

namespace gap_refinement {
// Align the entire gap between two anchors with a furthest-reaching edit wavefront.
// Backtrack only if the *two* ends meet within the edit budget.
inline std::string gap_cigar(std::string_view a, std::string_view b) {
    const int m = int(a.size()), n = int(b.size()), longest = std::max(m, n);
    if (!m || !n)
        return longest <= 16 && longest ? std::to_string(longest) + (m ? "I" : "D") : "";
    const int budget = std::min(64, (longest + 2) / 3);
    if (std::abs(m - n) > budget)
        return {};
    constexpr int width = 131, center = 65;
    std::array<short, width> prev, next;
    std::array<std::array<unsigned char, width>, 65> parent;
    std::array<std::array<short, width>, 65> suffix;
    auto equal = [&](int x, int y) {
        return a[x] == b[y] && (a[x] == 'A' || a[x] == 'C' || a[x] == 'G' || a[x] == 'T');
    };
    auto snake = [&](int x, int k) {
        int y = x - k;
        while (x < m && y < n && equal(x, y)) {
            ++x;
            ++y;
        }
        return x;
    };
    prev.fill(-1000);
    prev[center] = snake(0, 0);
    int edits = 0, diag = m - n;
    while ((edits < std::abs(diag) || prev[center + diag] != m) && edits < budget) {
        ++edits;
        next.fill(-1000);
        for (int k = -edits; k <= edits; ++k) {
            int h = center + k, best = -1000;
            unsigned char way = 0;
            auto take = [&](int x, int y, int dx, int dy, unsigned char op) {
                if (x >= 0 && y >= 0 && x + dx <= m && y + dy <= n && x + dx > best) {
                    best = x + dx;
                    way = op;
                }
            };
            int x = prev[h];
            take(x, x - k, 1, 1, 'M');
            x = prev[h - 1];
            take(x, x - (k - 1), 1, 0, 'I');
            x = prev[h + 1];
            take(x, x - (k + 1), 0, 1, 'D');
            if (!way)
                continue;
            int end = snake(best, k);
            suffix[edits][h] = short(end - best);
            next[h] = end;
            parent[edits][h] = way;
        }
        prev.swap(next);
    }
    if (prev[center + diag] != m)
        return {};
    std::string ops;
    int k = diag, x = m, matches = 0, paired = 0;
    unsigned bases = 0;
    for (int e = edits; e; --e) {
        char op = parent[e][center + k];
        int old = k + (op == 'D') - (op == 'I');
        int after = x - suffix[e][center + k], px = after - (op != 'D');
        for (int z = after; z < x; ++z)
            bases |= 1u << (a[z] & 7);
        matches += x - after;
        paired += x - after + (op == 'M');
        ops.append(x - after, 'M');
        ops += op;
        k = old;
        x = px;
    }
    for (int z = 0; z < x; ++z)
        bases |= 1u << (a[z] & 7);
    matches += x;
    paired += x;
    ops.append(x, 'M');
    if (longest >= 12 &&
        (__builtin_popcount(bases) < 3 || matches * 100 < 68 * paired || paired * 4 < 3 * longest))
        return {};
    std::reverse(ops.begin(), ops.end());
    std::string cigar;
    for (size_t i = 0; i < ops.size();) {
        size_t j = i + 1;
        while (j < ops.size() && ops[j] == ops[i])
            ++j;
        cigar += std::to_string(j - i);
        cigar += ops[i];
        i = j;
    }
    return cigar;
}
struct End {
    int x, y, index;
};
struct Choice {
    int index = -1;
    int score = -1;
};
inline void offer(Choice& c, int i, int s) {
    if (s > c.score)
        c = {i, s};
    else if (s == c.score)
        c.index = -2;
}
template <class Paths>
int refine(Paths& paths, std::string_view q, std::string_view t, std::string_view rc) {
    const int count = int(paths.size()), nt = int(t.size());
    std::vector<Choice> left(count), right(count);
    for (bool reverse : {false, true}) {
        std::vector<End> starts, ends;
        for (int i = 0; i < count; ++i) {
            const auto& p = paths[i];
            if (p.reverse != reverse || std::min(p.qe - p.qs, p.te - p.ts) < 28)
                continue;
            starts.push_back({int(p.qs), reverse ? nt - int(p.te) : int(p.ts), i});
            ends.push_back({int(p.qe), reverse ? nt - int(p.ts) : int(p.te), i});
        }
        auto by_x = [](End a, End b) {
            return std::tie(a.x, a.y, a.index) < std::tie(b.x, b.y, b.index);
        };
        std::sort(starts.begin(), starts.end(), by_x);
        std::sort(ends.begin(), ends.end(), by_x);
        struct Recent {
            std::array<End, 12> v;
            unsigned used = 0;
        };
        std::unordered_map<int, Recent> buckets;
        auto bin = [](int d) { return d < 0 ? -1 - ((-1 - d) / 64) : d / 64; };
        size_t j = 0;
        for (auto b : starts) {
            while (j < ends.size() && ends[j].x <= b.x) {
                auto a = ends[j++];
                auto& bucket = buckets[bin(a.y - a.x)];
                bucket.v[bucket.used++ % 12] = a;
            }
            const int mid = bin(b.y - b.x);
            for (int d = mid - 1; d <= mid + 1; ++d) {
                auto it = buckets.find(d);
                if (it == buckets.end())
                    continue;
                auto& pool = it->second;
                for (unsigned h = 0; h < std::min(pool.used, 12u); ++h) {
                    auto a = pool.v[(pool.used - 1 - h) % 12];
                    int dx = b.x - a.x, dy = b.y - a.y;
                    if (dx > 384)
                        break;
                    if (dy < 0 || dy > 384 ||
                        std::abs(dx - dy) > std::min(64, 16 + std::min(dx, dy) / 3))
                        continue;
                    int merit = 4096 - 4 * std::abs(dx - dy) - std::max(dx, dy);
                    // Longer flanks break distance ties, but cannot buy a poor diagonal.
                    merit += int(std::min<decltype(paths[0].qs)>(
                                 64, std::min(paths[a.index].qe - paths[a.index].qs,
                                              paths[b.index].qe - paths[b.index].qs))) /
                             4;
                    offer(left[b.index], a.index, merit);
                    offer(right[a.index], b.index, merit);
                }
            }
        }
    }
    std::vector<int> pred(count, -1), succ(count, -1);
    std::unordered_map<int, std::string> join;
    int joins = 0;
    for (int i = 0; i < count; ++i) {
        auto c = right[i];
        if (c.index < 0)
            continue;
        int j = c.index;
        if (left[j].index != i)
            continue;
        const auto& a = paths[i];
        const auto& b = paths[j];
        int dx = b.qs - a.qe;
        int y = a.reverse ? nt - a.ts : a.te, dy = (b.reverse ? nt - b.te : b.ts) - y;
        if (dx || dy) {
            auto gap = gap_cigar(q.substr(a.qe, dx), (a.reverse ? rc : t).substr(y, dy));
            if (gap.empty())
                continue;
            join.emplace(i, std::move(gap));
        }
        pred[j] = i;
        succ[i] = j;
        ++joins;
    }
    if (!joins)
        return 0;
    std::vector<Choice>().swap(left);
    std::vector<Choice>().swap(right);
    for (int i = 0; i < count; ++i)
        if (pred[i] < 0) {
            auto& p = paths[i];
            for (int a = i; succ[a] >= 0; a = succ[a]) {
                const auto& b = paths[succ[a]];
                auto gap = join.find(a);
                if (gap != join.end())
                    p.cigar += gap->second;
                p.cigar += b.cigar;
                p.qe = b.qe;
                if (p.reverse)
                    p.ts = b.ts;
                else
                    p.te = b.te;
            }
        }
    // Finish every chain before moving its root: source indices may be interleaved.
    size_t write = 0;
    for (int i = 0; i < count; ++i)
        if (pred[i] < 0) {
            if (write != size_t(i))
                paths[write] = std::move(paths[i]);
            ++write;
        }
    paths.resize(write);
    return joins;
}
}  // namespace gap_refinement
