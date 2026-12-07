#pragma once
#include <algorithm>
#include <cstdint>
#include <numeric>
#include <string>
#include <tuple>
#include <vector>

namespace exact_joins {
struct Run {
    int diag, lo, hi;
    bool starts_path, ends_path;
};
struct Addition {
    int q, t, n;
    bool rev;
};

// Remember all paired runs, including tiny ones. This prevents reporting
// existing pairs again. Only original path termini can support a new join.
template <class Path> void runs_of(const Path& p, int tlen, std::vector<Run>& runs) {
    int x = p.qs, y = p.reverse ? tlen - p.te : p.ts;
    int lo = x, diag = y - x, n = 0;
    auto emit = [&](bool last) {
        if (x > lo)
            runs.push_back(
                {diag, lo, x, lo == p.qs && lo + diag == (p.reverse ? tlen - p.te : p.ts), last});
    };
    for (char op : p.cigar) {
        if (op >= '0' && op <= '9') {
            n = n * 10 + op - '0';
            continue;
        }
        if (op == 'I' || op == 'D') {
            emit(false);
            if (op == 'I')
                x += n;
            else
                y += n;
            lo = x;
            diag = y - x;
        } else {
            x += n;
            y += n;
        }
        n = 0;
    }
    emit(true);
}

inline bool flank(const std::string& q, const std::string& t, int lo, int d) {
    unsigned letters = 0;
    int matches = 0;
    for (int x = lo; x < lo + 16; ++x) {
        char a = q[x], b = t[x + d];
        if (a == b) {
            switch (a) {
            case 'A':
                letters |= 1;
                break;
            case 'C':
                letters |= 2;
                break;
            case 'G':
                letters |= 4;
                break;
            case 'T':
                letters |= 8;
                break;
            default:
                return false;
            }
            ++matches;
        }
    }
    return matches >= 12 && __builtin_popcount(letters) >= 3;
}

// If another proposed placement overlaps on either axis, withhold both.
template <class Position>
void conflicts(const std::vector<Addition>& proposals, std::vector<unsigned char>& rejected,
               Position pos) {
    std::vector<size_t> order(proposals.size());
    std::iota(order.begin(), order.end(), size_t(0));
    std::sort(order.begin(), order.end(),
              [&](size_t a, size_t b) { return pos(proposals[a]) < pos(proposals[b]); });
    for (size_t i = 0; i < order.size();) {
        size_t j = i + 1;
        int end = pos(proposals[order[i]]) + proposals[order[i]].n;
        while (j < order.size() && pos(proposals[order[j]]) < end) {
            end = std::max(end, pos(proposals[order[j]]) + proposals[order[j]].n);
            ++j;
        }
        if (j > i + 1)
            for (size_t k = i; k < j; ++k)
                rejected[order[k]] = 1;
        i = j;
    }
}

template <class Paths, class Clear>
int recover(Paths& paths, const std::string& q, const std::string& t, const std::string& rc,
            Clear clear) {
    std::vector<Addition> proposals;
    for (bool rev : {false, true}) {
        const auto& target = rev ? rc : t;
        std::vector<Run> runs;
        for (const auto& p : paths)
            if (p.reverse == rev)
                runs_of(p, int(t.size()), runs);
        std::sort(runs.begin(), runs.end(), [](const auto& a, const auto& b) {
            return std::tie(a.diag, a.lo, a.hi) < std::tie(b.diag, b.lo, b.hi);
        });
        Run prev{};
        bool have = false;
        for (size_t i = 0; i < runs.size();) {
            Run cur = runs[i++];
            // Only termini of sufficiently long original runs are eligible.
            auto qualify = [](Run r) {
                if (r.hi - r.lo < 16) {
                    r.starts_path = false;
                    r.ends_path = false;
                }
                return r;
            };
            cur = qualify(cur);
            while (i < runs.size() && runs[i].diag == cur.diag && runs[i].lo <= cur.hi) {
                Run s = qualify(runs[i++]);
                if (s.lo == cur.lo)
                    cur.starts_path |= s.starts_path;
                if (s.hi > cur.hi) {
                    cur.hi = s.hi;
                    cur.ends_path = s.ends_path;
                } else if (s.hi == cur.hi)
                    cur.ends_path |= s.ends_path;
            }
            Run left = prev;
            prev = cur;
            if (!have) {
                have = true;
                continue;
            }
            int gap = cur.lo - left.hi, d = cur.diag;
            if (d != left.diag || !left.ends_path || !cur.starts_path || gap <= 0 ||
                gap > std::min({64, left.hi - left.lo, cur.hi - cur.lo}))
                continue;
            if (!flank(q, target, left.hi - 16, d) || !flank(q, target, cur.lo, d))
                continue;
            if (!clear(rev, left.hi - 16, left.hi - 16 + d, gap + 32))
                continue;
            auto add = [&](int x, int n) {
                if (n > 0)
                    proposals.push_back({x, rev ? int(t.size()) - (x + d + n) : x + d, n, rev});
            };
            int a = left.hi, b = cur.lo;
            while (a < cur.lo && q[a] == target[a + d])
                ++a;
            if (a == cur.lo) {
                add(left.hi, gap);
                continue;
            }
            while (b > a && q[b - 1] == target[b - 1 + d])
                --b;
            if (a - left.hi >= 4)
                add(left.hi, a - left.hi);
            if (cur.lo - b >= 4)
                add(b, cur.lo - b);
        }
    }
    std::vector<unsigned char> rejected(proposals.size());
    conflicts(proposals, rejected, [](const Addition& a) { return a.q; });
    conflicts(proposals, rejected, [](const Addition& a) { return a.t; });
    int count = 0;
    for (size_t i = 0; i < proposals.size(); ++i)
        if (!rejected[i]) {
            auto a = proposals[i];
            typename Paths::value_type p{};
            p.qs = a.q;
            p.qe = a.q + a.n;
            p.ts = a.t;
            p.te = a.t + a.n;
            p.reverse = a.rev;
            p.cigar = std::to_string(a.n) + "M";
            p.id = "exact-join-" + std::to_string(count++);
            paths.push_back(std::move(p));
        }
    return count;
}
}  // namespace exact_joins
