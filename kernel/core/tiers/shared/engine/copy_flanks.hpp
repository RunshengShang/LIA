#include <engine/run_sort.hpp>
#pragma once
#include <engine/thread_object.hpp>
#include <algorithm>
#include <array>
#include <cstdint>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

namespace lia_flanks {
constexpr int cell = 2048;
inline int floor_cell(int x) {
    return x < 0 ? -1 - ((-1 - x) / cell) : x / cell;
}
inline uint64_t key(int x, int d) {
    return (uint64_t(uint32_t(x)) << 32) | uint32_t(d);
}
struct Run {
    int diag, x, end;
};
struct Context {
    std::unordered_map<uint64_t, int> strength;
    std::unordered_map<int, int> copies;
    void add(int x, int y, int weight) {
        int bin = x / cell;
        auto inserted = strength.emplace(key(bin, floor_cell(y - x)), weight);
        if (inserted.second)
            ++copies[bin];
        else
            inserted.first->second = std::max(inserted.first->second, weight);
    }
    int support(int x, int diag, int side) const {
        int total = 0;
        for (int step : {1, 2, 4, 8, 16}) {
            int bin = x / cell + side * step;
            auto c = copies.find(bin);
            if (c == copies.end())
                continue;
            int best = 0;
            for (int k = -1; k <= 1; ++k) {
                auto p = strength.find(key(bin, floor_cell(diag) + k));
                if (p != strength.end())
                    best = std::max(best, p->second);
            }
            // Multiple targets at the same query position do not provide
            // independent evidence. Count each distant flank bin once.
            total += best / std::min(8, c->second);
        }
        return total;
    }
};
inline int substitution(char a, char b) {
    if ((a != 'A' && a != 'C' && a != 'G' && a != 'T') ||
        (b != 'A' && b != 'C' && b != 'G' && b != 'T'))
        return -10;
    if (a == b)
        return (a == 'C' || a == 'G') ? 5 : 4;
    return ((a == 'A' && b == 'G') || (a == 'G' && b == 'A') || (a == 'C' && b == 'T') ||
            (a == 'T' && b == 'C'))
               ? -2
               : -5;
}
inline int extend(std::string_view q, std::string_view t, int x, int y, int step) {
    int score = 0, best = 0, extent = 0;
    for (int i = 1; x >= 0 && y >= 0 && x < int(q.size()) && y < int(t.size());
         ++i, x += step, y += step) {
        score += substitution(q[x], t[y]);
        if (score > best) {
            best = score;
            extent = i;
        }
        if (score < best - 20)
            break;
    }
    return extent;
}
// This refinement operates on already discovered DNA paths. Query and target
// accessions, annotations, benchmark labels and other aligners are unavailable.
template <class Paths>
int extend_supported(Paths& paths, std::string_view q, std::string_view t, std::string_view rc) {
    size_t original = paths.size();
    int added = 0;
    for (bool reverse : {false, true}) {
        auto target = reverse ? rc : t;
        std::vector<Run> runs;
        lia_run_sort::Starts<Run> starts(runs);
        Context ctx;
        for (size_t i = 0; i < original; ++i) {
            const auto& p = paths[i];
            if (p.reverse != reverse)
                continue;
            int x = p.qs, y = reverse ? int(t.size()) - p.te : p.ts;
            int n = 0, start = x, diagonal = y - x;
            auto flush = [&]() {
                if (x - start >= 12)
                    starts.add(diagonal, start, x);
            };
            for (char c : p.cigar) {
                if (c >= '0' && c <= '9') {
                    n = n * 10 + c - '0';
                    continue;
                }
                if (c == 'D' || c == 'I') {
                    flush();
                    if (c == 'I')
                        x += n;
                    else
                        y += n;
                    start = x;
                    diagonal = y - x;
                } else {
                    x += n;
                    y += n;
                }
                n = 0;
            }
            flush();
            if (p.qe - p.qs >= 64) {
                int mx = (p.qs + p.qe) / 2;
                int my = reverse ? int(t.size()) - (p.ts + p.te) / 2 : (p.ts + p.te) / 2;
                ctx.add(mx, my, std::min<int>(256, std::min(p.qe - p.qs, p.te - p.ts)));
            }
        }
        lia_run_sort::sort(runs, [](Run r) { return lia_run_sort::coordinate(r.diag, r.x); });
        int last_bin = -1, last_diag = 0;
        bool supported = false;
        for (size_t i = 0; i < runs.size();) {
            auto r = runs[i++];
            int longest = r.end - r.x;
            while (i < runs.size() && runs[i].diag == r.diag && runs[i].x <= r.end) {
                longest = std::max(longest, runs[i].end - runs[i].x);
                r.end = std::max(r.end, runs[i++].end);
            }
            int mid = r.x + (r.end - r.x) / 2, bin = mid / cell, diag = floor_cell(r.diag);
            if (last_bin != bin || last_diag != diag) {
                supported = ctx.support(mid, r.diag, -1) >= 32 && ctx.support(mid, r.diag, 1) >= 32;
                last_bin = bin;
                last_diag = diag;
            }
            if (!supported)
                continue;
            int lo = r.x - extend(q, target, r.x - 1, r.x + r.diag - 1, -1);
            int hi = r.end + extend(q, target, r.end, r.end + r.diag, 1);
            if (hi - lo < longest + 8 || hi - lo < 32)
                continue;
            // The query and target may each have several possible copies;
            // publish only DNA-supported tracts, never interpolated pairs.
            int a = lo + r.diag, b = hi + r.diag;
            using P = typename Paths::value_type;
            P p{};
            p.qs = lo;
            p.qe = hi;
            p.ts = reverse ? int(t.size()) - b : a;
            p.te = reverse ? int(t.size()) - a : b;
            p.reverse = reverse;
            p.cigar = std::to_string(hi - lo) + "M";
            p.id = "flank-" + std::to_string(added++);
            paths.push_back(std::move(p));
        }
    }
    return added;
}
}  // namespace lia_flanks

#pragma once
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <unordered_map>

namespace lia_neighbourhood {
struct Anchor {
    int x, e, y, z;
};
struct Hit {
    int begin, end, diag;
};
struct Pick {
    int neighbour = -1;
    int cost = std::numeric_limits<int>::max();
    void offer(int id, int value) {
        if (value < cost) {
            neighbour = id;
            cost = value;
        } else if (value == cost && id != neighbour)
            neighbour = -2;
    }
};
inline int base(char b) {
    switch (b) {
    case 'A':
        return 0;
    case 'C':
        return 1;
    case 'G':
        return 2;
    case 'T':
        return 3;
    }
    return -1;
}
template <class Fn> void words(std::string_view dna, int stride, Fn fn) {
    uint32_t packed = 0;
    int clean = 0;
    for (int i = 0; i < int(dna.size()); ++i) {
        int c = base(dna[i]);
        if (c < 0) {
            packed = 0;
            clean = 0;
            continue;
        }
        packed = (packed << 2) | c;
        if (++clean < 11 || (i - 10) % stride)
            continue;
        // Eight selected letters across eleven, with four distinct dinucleotides.
        unsigned w = (packed & 15u) | ((packed >> 2) & 240u) | ((packed >> 4) & 3840u) |
                     ((packed >> 6) & 61440u);
        fn(i - 10, w);
    }
}
template <class Paths>
int search(Paths& paths, std::string_view q, std::string_view t, int x0, int x1, int y0, int y1,
           bool reverse, int nt) {
    auto a = q.substr(x0, x1 - x0), b = t.substr(y0, y1 - y0);
    struct Slot {
        int at = -1, other = -1;
    };
    static LIA_THREAD_OBJECT(table, std::vector<Slot>(65536));
    std::vector<unsigned> touched;
    words(a, 2, [&](int x, unsigned w) {
        auto& s = table[w];
        if (s.at == -1) {
            s.at = x;
            touched.push_back(w);
        } else
            s.at = -2;
    });
    words(b, 1, [&](int y, unsigned w) {
        auto& s = table[w];
        if (s.at >= 0)
            s.other = s.other == -1 ? y : -2;
    });
    std::vector<std::pair<int, int>> seeds;
    for (unsigned w : touched) {
        const auto s = table[w];
        table[w] = Slot{};
        if (s.at >= 0 && s.other >= 0)
            seeds.emplace_back(s.other - s.at, s.at);
    }
    std::sort(seeds.begin(), seeds.end());
    int added = 0, previous_diag = 0, last_end = -1;
    for (auto [diag, x] : seeds) {
        const int y = x + diag;
        if (diag == previous_diag && x + 11 <= last_end)
            continue;
        int left = lia_flanks::extend(a, b, x - 1, y - 1, -1);
        int right = lia_flanks::extend(a, b, x + 11, y + 11, 1);
        int u = x - left, v = x + 11 + right;
        if (v - u < 22)
            continue;
        int score = 0;
        unsigned letters = 0;
        std::array<int, 4> counts{};
        for (int k = u; k < v; ++k) {
            score += lia_flanks::substitution(a[k], b[k + diag]);
            int c = base(a[k]);
            if (c >= 0) {
                ++counts[c];
                if (a[k] == b[k + diag])
                    letters |= 1u << c;
            }
        }
        if (score < 65 || __builtin_popcount(letters) < 3 ||
            *std::max_element(counts.begin(), counts.end()) * 4 > 3 * (v - u))
            continue;
        previous_diag = diag;
        last_end = v;
        using P = typename Paths::value_type;
        P p{};
        p.qs = x0 + u;
        p.qe = x0 + v;
        int ys = y0 + u + diag, ye = y0 + v + diag;
        p.reverse = reverse;
        p.ts = reverse ? nt - ye : ys;
        p.te = reverse ? nt - ys : ye;
        p.cigar = std::to_string(v - u) + "M";
        p.id = "flanking-seed-" + std::to_string(paths.size());
        paths.push_back(std::move(p));
        ++added;
    }
    return added;
}
template <class Paths>
int refine(Paths& paths, std::string_view q, std::string_view t, std::string_view rc) {
    const int nt = t.size(), initial = paths.size();
    int total = 0;
    for (bool reverse : {false, true}) {
        std::vector<Anchor> anchors;
        std::unordered_map<uint64_t, int> by_tile;
        for (int i = 0; i < initial; ++i) {
            const auto& p = paths[i];
            int span = std::min<int>(p.qe - p.qs, p.te - p.ts);
            if (p.reverse != reverse || span < 64 ||
                std::max<int>(p.qe - p.qs, p.te - p.ts) > 2 * span)
                continue;
            Anchor a{int(p.qs), int(p.qe), reverse ? nt - int(p.te) : int(p.ts),
                     reverse ? nt - int(p.ts) : int(p.te)};
            // Compress only the neighbourhood lookup. All raw mappings remain in paths.
            const auto key = lia_flanks::key((a.x + a.e) / 512, (a.y + a.z) / 512);
            auto [it, inserted] = by_tile.emplace(key, int(anchors.size()));
            if (inserted)
                anchors.push_back(a);
            else {
                auto& old = anchors[it->second];
                if (span > std::min(old.e - old.x, old.z - old.y))
                    old = a;
            }
        }
        std::sort(anchors.begin(), anchors.end(), [](const Anchor& a, const Anchor& b) {
            return std::tie(a.x, a.y, a.e, a.z) < std::tie(b.x, b.y, b.e, b.z);
        });
        std::vector<int> order(anchors.size());
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](int a, int b) {
            return std::tie(anchors[a].e, anchors[a].z, a) <
                   std::tie(anchors[b].e, anchors[b].z, b);
        });
        std::vector<Pick> following(anchors.size()), prior(anchors.size());
        struct Recent {
            std::array<int, 6> ids;
            unsigned n = 0;
        };
        std::unordered_map<int, Recent> active;
        size_t next = 0;
        constexpr int reach = 32768, tile = 2048;
        for (int i = 0; i < int(anchors.size()); ++i) {
            auto right = anchors[i];
            while (next < order.size() && anchors[order[next]].e <= right.x) {
                int id = order[next++];
                auto& row = active[anchors[id].z / tile];
                row.ids[row.n++ % row.ids.size()] = id;
            }
            for (int bin = right.y / tile; bin >= std::max(0, (right.y - reach) / tile); --bin) {
                auto it = active.find(bin);
                if (it == active.end())
                    continue;
                auto& row = it->second;
                for (unsigned h = 0; h < std::min<unsigned>(row.ids.size(), row.n); ++h) {
                    int k = row.ids[(row.n - 1 - h) % row.ids.size()];
                    auto left = anchors[k];
                    int dx = right.x - left.e, dy = right.y - left.z;
                    if (dx > reach)
                        break;
                    if (dy < 0 || dy > reach)
                        continue;
                    int big = std::max(dx, dy), small = std::min(dx, dy);
                    if (big > 10 * (small + 128))
                        continue;
                    int cost = big + 2 * std::abs(dx - dy);
                    following[k].offer(i, cost);
                    prior[i].offer(k, cost);
                }
            }
        }
        for (int i = 0; i < int(anchors.size()); ++i) {
            int k = prior[i].neighbour;
            if (k < 0 || following[k].neighbour != i)
                continue;
            auto a = anchors[k], b = anchors[i];
            int dx = b.x - a.e, dy = b.y - a.z;
            if (std::min(dx, dy) < 22)
                continue;
            total += search(paths, q, reverse ? rc : t, a.e, b.x, a.z, b.y, reverse, nt);
        }
    }
    return total;
}
}  // namespace lia_neighbourhood

#pragma once
namespace lia_consensus {
struct Run {
    int d, x, e;
};
// Multiple paths agree on both coordinates and the strand in their overlap.
// Offer the longer uninterrupted tract while retaining its alternative endpoints.
template <class Paths> int refine(Paths& paths, int nt) {
    int initial = paths.size(), added = 0;
    for (bool reverse : {false, true}) {
        std::vector<Run> spans;
        lia_run_sort::Starts<Run> starts(spans);
        for (int i = 0; i < initial; ++i) {
            const auto& p = paths[i];
            if (p.reverse != reverse)
                continue;
            int x = p.qs, y = reverse ? nt - p.te : p.ts, n = 0;
            for (char op : p.cigar) {
                if (op >= '0' && op <= '9') {
                    n = 10 * n + op - '0';
                    continue;
                }
                if (op != 'I' && op != 'D' && n >= 4)
                    starts.add(y - x, x, x + n);
                if (op != 'D')
                    x += n;
                if (op != 'I')
                    y += n;
                n = 0;
            }
        }
        lia_run_sort::sort(spans, [](Run r) { return lia_run_sort::coordinate(r.d, r.x); });
        for (size_t i = 0; i < spans.size();) {
            Run r = spans[i++];
            int longest = r.e - r.x;
            while (i < spans.size() && spans[i].d == r.d && spans[i].x <= r.e) {
                auto s = spans[i++];
                longest = std::max(longest, s.e - s.x);
                r.e = std::max(r.e, s.e);
            }
            if (r.e - r.x <= longest || r.e - r.x < 20)
                continue;
            int a = r.d + r.x, b = r.d + r.e;
            typename Paths::value_type p{};
            p.qs = r.x;
            p.qe = r.e;
            p.ts = reverse ? nt - b : a;
            p.te = reverse ? nt - a : b;
            p.reverse = reverse;
            p.cigar = std::to_string(r.e - r.x) + "M";
            p.id = "overlap-" + std::to_string(added++);
            paths.push_back(std::move(p));
        }
    }
    return added;
}
}  // namespace lia_consensus

namespace lia_flanks {
template <class Paths>
int refine(Paths& paths, std::string_view q, std::string_view t, std::string_view rc) {
    const int extended = extend_supported(paths, q, t, rc);
    const int n = lia_neighbourhood::refine(paths, q, t, rc);
    return n + extended + lia_consensus::refine(paths, t.size());
}
}  // namespace lia_flanks
