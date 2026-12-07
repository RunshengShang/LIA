#pragma once
#include "lite_index.hpp"
#include <cstring>
#ifdef __SSE2__
#include <emmintrin.h>
#endif
namespace lite {
struct Run {
    char op;
    int n;
};
using Trace = vector<Run>;
inline void add(Trace& c, char op, int n) {
    if (n <= 0)
        return;
    if (!c.empty() && c.back().op == op)
        c.back().n += n;
    else
        c.push_back({op, n});
}
inline void append(Trace& x, const Trace& y) {
    for (auto r : y)
        add(x, r.op, r.n);
}
inline bool equal(char x, char y) {
    return x < 4 && x == y;
}
struct Target {
    const Packed& bases;
    bool reverse;
    int size() const {
        return int(bases.size());
    }
    char operator[](int p) const {
        return reverse ? complement(bases[size() - 1 - p]) : bases[p];
    }
};
// Furthest-reaching edit paths on each diagonal. Capture predecessor choices
// before extending exact runs to recover the actual base-level CIGAR.
inline bool wave(const string& q, int x, int n, const Target& t, int y, int m, int budget,
                 Trace& out) {
    int width = 2 * budget + 3, origin = budget + 1;
    vector<int> ends(size_t(budget + 1) * width, -1);
    vector<char> steps(ends.size());
    auto at = [&](int d, int k) { return size_t(d) * width + size_t(origin + k); };
    int first = 0;
    while (first < n && first < m && equal(q[x + first], t[y + first]))
        ++first;
    ends[at(0, 0)] = first;
    if (first == n && first == m) {
        add(out, 'm', n);
        return true;
    }
    for (int d = 1; d <= budget; ++d)
        for (int k = std::max(-d, -m); k <= std::min(d, n); ++k) {
            int best = -1;
            char op = 0;
            int p = ends[at(d - 1, k)];
            if (p >= 0 && p < n && p - k < m) {
                best = p + 1;
                op = 'm';
            }
            p = ends[at(d - 1, k - 1)];
            if (p >= 0 && p < n && p + 1 > best) {
                best = p + 1;
                op = 'i';
            }
            p = ends[at(d - 1, k + 1)];
            if (p >= 0 && p - (k + 1) < m && p > best) {
                best = p;
                op = 'd';
            }
            if (best < 0 || best - k < 0 || best - k > m)
                continue;
            int v = best;
            while (v < n && v - k < m && equal(q[x + v], t[y + v - k]))
                ++v;
            ends[at(d, k)] = v;
            steps[at(d, k)] = op;
            if (v != n || v - k != m)
                continue;
            Trace back;
            int diagonal = k;
            for (int level = d; level > 0; --level) {
                char s = steps[at(level, diagonal)];
                int prev = diagonal + (s == 'd') - (s == 'i');
                int last = ends[at(level - 1, prev)];
                add(back, 'm', v - last - (s != 'd'));
                add(back, s, 1);
                v = last;
                diagonal = prev;
            }
            add(back, 'm', v);
            for (auto it = back.rbegin(); it != back.rend(); ++it)
                add(out, it->op, it->n);
            return true;
        }
    return false;
}
inline bool gap(const string& q, int x, int n, const Target& t, int y, int m, Trace& out) {
    int prefix = 0, suffix = 0;
    while (prefix < std::min(n, m) && equal(q[x + prefix], t[y + prefix]))
        ++prefix;
    x += prefix;
    y += prefix;
    n -= prefix;
    m -= prefix;
    while (suffix < std::min(n, m) && equal(q[x + n - 1 - suffix], t[y + m - 1 - suffix]))
        ++suffix;
    n -= suffix;
    m -= suffix;
    Trace middle;
    if (!n || !m) {
        add(middle, n ? 'i' : 'd', std::max(n, m));
    } else {
        bool diagonal = false;
        if (n == m) {
            int errors = 0, limit = std::max(2, n / 32);
            for (int i = 0; i < n && errors <= limit; ++i)
                errors += !equal(q[x + i], t[y + i]);
            diagonal = errors <= limit;
        }
        if (diagonal)
            add(middle, 'm', n);
        else {
            // Test a single structural indel between two verified anchors.
            // Prefix/suffix mismatch counts evaluate every possible breakpoint
            // in linear time without allocating a matrix across the insertion.
            if (std::abs(n - m) >= 8) {
                int common = std::min(n, m), dx = n - common, dy = m - common;
                int errors = 0;
                for (int i = 0; i < common; ++i)
                    errors += !equal(q[x + dx + i], t[y + dy + i]);
                int best = errors, cut = 0;
                for (int i = 0; i < common; ++i) {
                    errors +=
                        int(!equal(q[x + i], t[y + i])) - int(!equal(q[x + dx + i], t[y + dy + i]));
                    if (errors < best) {
                        best = errors;
                        cut = i + 1;
                    }
                }
                if (best <= std::max(1, common / 14)) {
                    add(out, 'm', prefix + cut);
                    add(out, dx ? 'i' : 'd', dx + dy);
                    add(out, 'm', common - cut + suffix);
                    return true;
                }
            }
            int budget = std::min(160, 8 + std::abs(n - m) + std::max(n, m) / 9);
            if (std::abs(n - m) > budget || !wave(q, x, n, t, y, m, budget, middle))
                return false;
        }
    }
    add(out, 'm', prefix);
    append(out, middle);
    add(out, 'm', suffix);
    return true;
}
// Scan candidate skip lengths together. Exact comparison still decides each
// match and a query skip wins a tie, as in the original alternating loop.
template <int N> int first_skip(const char* haystack, const char* needle, int lo, int hi) {
    if (hi < lo)
        return 0;
    for (int j = 0; j < N; ++j)
        if (uint8_t(needle[j]) >= 4)
            return 0;
    int i = lo;
#ifdef __SSE2__
    auto first = _mm_set1_epi8(needle[0]), last = _mm_set1_epi8(needle[N - 1]);
    for (; i + 15 <= hi; i += 16) {
        auto a = _mm_loadu_si128(reinterpret_cast<const __m128i*>(haystack + i));
        auto b = _mm_loadu_si128(reinterpret_cast<const __m128i*>(haystack + i + N - 1));
        unsigned candidates =
            _mm_movemask_epi8(_mm_and_si128(_mm_cmpeq_epi8(a, first), _mm_cmpeq_epi8(b, last)));
        while (candidates) {
            int offset = i + __builtin_ctz(candidates);
            if (std::memcmp(haystack + offset, needle, N) == 0)
                return offset;
            candidates &= candidates - 1;
        }
    }
#endif
    for (; i <= hi; ++i)
        if (std::memcmp(haystack + i, needle, N) == 0)
            return i;
    return 0;
}
struct FlankCache {
    std::array<char, 1280> q, t;
    int nq = 0, nt = 0;
    template <int N>
    void skips(const string& seq, int x, const Target& target, int y, int step, int a, int b,
               int capq, int capt, int lo, int hi, int& skipq, int& skipt) {
        if (a + N > capq || b + N > capt)
            return;
        int endq = std::min(hi, capq - a - N), endt = std::min(hi, capt - b - N);
        if (std::max(endq, endt) < lo)
            return;
        int wantq = std::min(capq, (a + endq + N + 31) & ~31);
        int wantt = std::min(capt, (b + endt + N + 31) & ~31);
        for (; nq < wantq; ++nq)
            q[nq] = seq[x + step * nq];
        for (; nt < wantt; ++nt)
            t[nt] = target[y + step * nt];
        skipq = first_skip<N>(q.data() + a, t.data() + b, lo, endq);
        skipt =
            first_skip<N>(t.data() + b, q.data() + a, lo, skipq ? std::min(skipq - 1, endt) : endt);
        if (skipt)
            skipq = 0;
    }
};

struct End {
    int q = 0, t = 0;
    Trace ops;
};
inline End flank(const string& seq, int x, int qcap, const Target& target, int y, int tcap,
                 int step) {
    End e;
    int capq = std::min(qcap, 1280), capt = std::min(tcap, 1280), a = 0, b = 0;
    FlankCache cache;
    Trace path;
    int score = 0, best = 0;
    size_t saved = 0;
    int saved_length = 0;
    auto match = [&](int i, int j) { return equal(seq[x + step * i], target[y + step * j]); };
    while (a < capq && b < capt) {
        if (match(a, b)) {
            ++a;
            ++b;
            add(path, 'm', 1);
            ++score;
        } else {
            auto follows = [&](int i, int j) {
                if (i + 5 > capq || j + 5 > capt)
                    return false;
                for (int z = 0; z < 5; ++z)
                    if (!match(i + z, j + z))
                        return false;
                return true;
            };
            int skipq = 0, skipt = 0;
            if (!follows(a + 1, b + 1)) {
                cache.skips<5>(seq, x, target, y, step, a, b, capq, capt, 1, 20, skipq, skipt);
                if (!skipq && !skipt)
                    cache.skips<12>(seq, x, target, y, step, a, b, capq, capt, 21, 96, skipq,
                                    skipt);
            }
            if (skipq) {
                add(path, 'i', skipq);
                a += skipq;
                score -= 4 + skipq / 4;
            } else if (skipt) {
                add(path, 'd', skipt);
                b += skipt;
                score -= 4 + skipt / 4;
            } else {
                add(path, 'm', 1);
                ++a;
                ++b;
                score -= 3;
            }
        }
        if (score > best) {
            best = score;
            e.q = a;
            e.t = b;
            saved = path.size();
            saved_length = path.back().n;
        }
        if (best - score >= 24)
            break;
    }
    path.resize(saved);
    if (saved)
        path.back().n = saved_length;
    if (step < 0)
        std::reverse(path.begin(), path.end());
    e.ops = std::move(path);
    return e;
}
constexpr int hoxd[6][6] = {
    {91, -114, -31, -123, -100, -1000},    {-114, 100, -125, -31, -100, -1000},
    {-31, -125, 100, -114, -100, -1000},   {-123, -31, -114, 91, -100, -1000},
    {-100, -100, -100, -100, -100, -1000}, {-1000, -1000, -1000, -1000, -1000, -1000}};
struct Row {
    uint32_t rid;
    bool rev;
    int a, b, c, d;
    int64_t score;
    string cigar;
};
inline void emit(vector<Row>& rows, const Trace& path, int x, int y, const string& seq,
                 const Target& t, uint32_t rid, int lo, int hi) {
    int a = -1, b = 0, c = 0, d = 0, paired = 0, identical = 0;
    int64_t score = 0;
    Trace out;
    for (auto r : path) {
        if (r.op == 'd') {
            if (x >= lo && x < hi) {
                if (a < 0) {
                    a = x;
                    c = y;
                }
                b = x;
                d = y + r.n;
                add(out, 'd', r.n);
            }
            y += r.n;
            continue;
        }
        int start = std::max(lo - x, 0), end = std::min(hi - x, r.n);
        if (end > start) {
            if (a < 0) {
                a = x + start;
                c = y + (r.op == 'm' ? start : 0);
            }
            b = x + end;
            d = y + (r.op == 'm' ? end : 0);
            add(out, r.op, end - start);
            if (r.op == 'm')
                for (int i = start; i < end; ++i) {
                    int u = seq[x + i], v = t[y + i];
                    score += hoxd[u][v];
                    identical += equal(u, v);
                    ++paired;
                }
        }
        x += r.n;
        if (r.op == 'm')
            y += r.n;
    }
    if (paired < 12 || 5LL * identical < 4LL * paired)
        return;
    if (t.reverse) {
        int from = t.size() - d;
        d = t.size() - c;
        c = from;
        std::reverse(out.begin(), out.end());
    }
    string cigar;
    for (auto r : out) {
        cigar += std::to_string(r.n);
        cigar += r.op;
        if (r.op != 'm')
            score -= 400 + 30LL * r.n;
    }
    rows.push_back({rid, t.reverse, a, b, c, d, score, std::move(cigar)});
}
}  // namespace lite
