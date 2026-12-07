#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <vector>

namespace competitive {
inline const bool linear_endpoint_difference = std::getenv("LIA_NO_EXACT_PIPELINE") == nullptr;
inline bool enabled = true, discovery_enabled = true, coding_update = false;
struct Point {
    int q, t;
    bool reverse;
    bool operator<(const Point& x) const {
        return std::tie(q, t, reverse) < std::tie(x.q, x.t, x.reverse);
    }
    bool operator==(const Point& x) const {
        return q == x.q && t == x.t && reverse == x.reverse;
    }
};
struct Config {
    int seed = 12, max_span = 4096, max_imbalance = 128, band = 64, tail = 192;
    int gap_open = 400, gap_extend = 30, paired_prior = 0;
    int extension_xdrop = -1;
    bool extension_fixed_band = false, supported_run_anchors = false, supported_all_runs = false;
    int minimum_closed_score = std::numeric_limits<int>::min(), minimum_tail_score = 200;
    std::int64_t cell_budget = 32000000;
};
struct Stats {
    std::int64_t anchors = 0, attempts = 0, accepted = 0, cells = 0, blocked = 0, added = 0,
                 removed = 0, tails = 0, no_new_capacity = 0;
};
inline int base(char c) {
    static constexpr auto codes = [] {
        std::array<signed char, 256> values{};
        for (auto& v : values)
            v = -1;
        values['A'] = 0;
        values['C'] = 1;
        values['G'] = 2;
        values['T'] = 3;
        return values;
    }();
    return codes[static_cast<unsigned char>(c)];
}
inline char complement(char c) {
    int x = base(c);
    return x < 0 ? 'N' : "TGCA"[x];
}
inline std::string revcomp(const std::string& t) {
    static constexpr auto lookup = [] {
        std::array<char, 256> a{};
        for (char& c : a)
            c = 'N';
        a['A'] = 'T';
        a['C'] = 'G';
        a['G'] = 'C';
        a['T'] = 'A';
        return a;
    }();
    std::string r(t.size(), 'N');
    for (size_t i = 0; i < t.size(); ++i)
        r[i] = lookup[static_cast<unsigned char>(t[t.size() - 1 - i])];
    return r;
}
// HOXD70 as documented in https://lastz.github.io/lastz/#scoring .
inline int substitution(char a, char b) {
    static constexpr auto table = [] {
        std::array<std::array<int16_t, 32>, 32> values{};
        for (auto& row : values)
            for (auto& x : row)
                x = -1000;
        constexpr int s[4][4] = {{91, -114, -31, -123},
                                 {-114, 100, -125, -31},
                                 {-31, -125, 100, -114},
                                 {-123, -31, -114, 91}};
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                values["ACGT"[i] - 'A']["ACGT"[j] - 'A'] = s[i][j];
        return values;
    }();
    unsigned i = static_cast<unsigned char>(a) - unsigned('A'),
             j = static_cast<unsigned char>(b) - unsigned('A');
    return (i | j) < 32 ? table[i][j] : -1000;
}
struct Alignment {
    bool completed = false;
    int score = 0, nq = 0, nt = 0;
    std::string ops;
    std::int64_t cells = 0;
};
inline Alignment align(std::string_view q, std::string_view t, const Config& cfg,
                       bool extension = false) {
    const int m = int(q.size()), n = int(t.size()), neg = -1000000000;
    const int band = cfg.band + ((extension && cfg.extension_fixed_band) ? 0 : std::abs(m - n)),
              width = 2 * band + 1;
    const int rows = extension && cfg.extension_fixed_band ? std::min(m, n + band) : m;
    Alignment out;
    if (std::int64_t(rows + 1) * width > cfg.cell_budget)
        return out;
    // Exact diagonal is the unique all-base maximum with nonnegative gaps.
    // Retain the original admission test and charged cell count: budgets are
    // scientific search policy, not a count of instructions actually executed.
    if (m == n && cfg.gap_open >= 0 && cfg.gap_extend >= 0 && q == t) {
        bool exact = true;
        int score = 0;
        for (char c : q) {
            int x = base(c);
            if (x < 0) {
                exact = false;
                break;
            }
            score += ((x == 0 || x == 3) ? 91 : 100) + cfg.paired_prior;
        }
        if (exact) {
            out.completed = true;
            out.score = score;
            out.nq = m;
            out.nt = n;
            out.ops.assign(m, '=');
            for (int i = 1; i <= m; ++i)
                out.cells += std::min(n, i + band) - std::max(0, i - band) + 1;
            return out;
        }
    }
    static constexpr int scores[5][5] = {{91, -114, -31, -123, -1000},
                                         {-114, 100, -125, -31, -1000},
                                         {-31, -125, 100, -114, -1000},
                                         {-123, -31, -114, 91, -1000},
                                         {-1000, -1000, -1000, -1000, -1000}};
    std::vector<unsigned char> qb(m), tb(n);
    for (int i = 0; i < m; ++i) {
        int x = base(q[i]);
        qb[i] = x < 0 ? 4 : x;
    }
    for (int j = 0; j < n; ++j) {
        int x = base(t[j]);
        tb[j] = x < 0 ? 4 : x;
    }
    using Cell = std::array<int, 3>;
    const Cell absent{neg, neg, neg};
    std::vector<Cell> prev(n + 1, absent), curr(n + 1, absent);
    std::vector<unsigned char> trace(std::size_t(rows + 1) * width, 255);
    auto at = [&](int i, int j) -> unsigned char& {
        return trace[std::size_t(i) * width + j - i + band];
    };
    auto best = [](const Cell& c) {
        int s = 0;
        for (int k = 1; k < 3; ++k)
            if (c[k] > c[s])
                s = k;
        return s;
    };
    prev[0][0] = 0;
    at(0, 0) = 0;
    for (int j = 1; j <= std::min(n, band); ++j) {
        prev[j][2] = -cfg.gap_open - j * cfg.gap_extend;
        at(0, j) = static_cast<unsigned char>(j == 1 ? 0 : 2 << 4);
    }
    int bi = 0, bj = 0, bs = 0, peak = 0;
    for (int i = 1; i <= rows; ++i) {
        // Only the current band and its immediate boundary can be read.
        // Clearing the entire target-length row costs O(m*n) even though
        // the recurrence and trace visit O(m*band) cells.
        const int lo = std::max(0, i - band), hi = std::min(n, i + band);
        int row_peak = neg;
        std::fill(curr.begin() + std::max(0, lo - 1), curr.begin() + std::min(n + 1, hi + 2),
                  absent);
        for (int j = lo; j <= hi; ++j) {
            ++out.cells;
            Cell c = absent;
            int pm = 0, pi = 0, pd = 0;
            if (j) {
                pm = best(prev[j - 1]);
                c[0] = prev[j - 1][pm] + scores[qb[i - 1]][tb[j - 1]] +
                       (qb[i - 1] < 4 && tb[j - 1] < 4 ? cfg.paired_prior : 0);
            }
            int io = prev[j][0] - cfg.gap_open - cfg.gap_extend, ie = prev[j][1] - cfg.gap_extend;
            pi = ie > io ? 1 : 0;
            c[1] = std::max(io, ie);
            if (j) {
                int go = curr[j - 1][0] - cfg.gap_open - cfg.gap_extend,
                    ge = curr[j - 1][2] - cfg.gap_extend;
                pd = ge > go ? 2 : 0;
                c[2] = std::max(go, ge);
            }
            curr[j] = c;
            at(i, j) = static_cast<unsigned char>(pm | (pi << 2) | (pd << 4));
            if (extension) {
                int b = best(c);
                row_peak = std::max(row_peak, c[b]);
                if (c[b] > peak) {
                    peak = c[b];
                    bi = i;
                    bj = j;
                    bs = b;
                }
            }
        }
        prev.swap(curr);
        if (extension && cfg.extension_xdrop >= 0 && row_peak < peak - cfg.extension_xdrop)
            break;
    }
    if (!extension) {
        bi = m;
        bj = n;
        bs = best(prev[n]);
        peak = prev[n][bs];
        if (peak <= neg / 2)
            return out;
    }
    out.nq = bi;
    out.nt = bj;
    out.score = peak;
    int i = bi, j = bj, s = bs;
    while (i || j) {
        if (std::abs(i - j) > band)
            throw std::logic_error("Trace escaped affine band");
        auto packed = at(i, j);
        if (packed == 255)
            throw std::logic_error("Unvisited affine trace");
        int parent = (packed >> (2 * s)) & 3;
        if (s == 0) {
            if (!i || !j)
                throw std::logic_error("Invalid diagonal trace");
            out.ops += q[i - 1] == t[j - 1] && base(q[i - 1]) >= 0 ? '=' : 'X';
            --i;
            --j;
        } else if (s == 1) {
            if (!i)
                throw std::logic_error("Invalid insertion trace");
            out.ops += 'I';
            --i;
        } else {
            if (!j)
                throw std::logic_error("Invalid deletion trace");
            out.ops += 'D';
            --j;
        }
        s = parent;
    }
    std::reverse(out.ops.begin(), out.ops.end());
    out.completed = true;
    return out;
}
using Counts = std::unordered_map<std::uint32_t, unsigned char>;
inline std::vector<std::uint32_t> keys(const std::string& s, int k) {
    if (k < 1 || k > 15)
        throw std::invalid_argument("Seed size outside 1..15");
    std::vector<std::uint32_t> out(s.size(), UINT32_MAX);
    std::uint32_t a = 0, b = 0, mask = (1u << (2 * k)) - 1;
    int valid = 0;
    for (int i = 0; i < int(s.size()); ++i) {
        int x = base(s[i]);
        if (x < 0) {
            valid = 0;
            a = b = 0;
            continue;
        }
        a = ((a << 2) | x) & mask;
        b = (b >> 2) | (std::uint32_t(3 - x) << (2 * (k - 1)));
        if (++valid >= k)
            out[i - k + 1] = std::min(a, b);
    }
    return out;
}
inline Counts frequencies(const std::vector<std::uint32_t>& k) {
    Counts out;
    out.reserve(k.size());
    for (auto x : k)
        if (x != UINT32_MAX) {
            auto& n = out[x];
            if (n < 2)
                ++n;
        }
    return out;
}
struct Anchor {
    int qs, qe, us, ue;
    bool reverse;
};
inline std::vector<Point> refine(const std::string& q, const std::string& t,
                                 const std::vector<Point>& original, Stats& stats,
                                 const Config& cfg = {},
                                 const std::vector<Point>& protected_input = {}) {
    if (q.size() > INT32_MAX || t.size() > INT32_MAX)
        throw std::invalid_argument("Sequence exceeds candidate coordinate range");
    const int nq = int(q.size()), nt = int(t.size());
    const auto rc = revcomp(t);
    std::vector<int> mapping(nq, -1), owner(nt, -1);
    std::vector<bool> strand(nq, false);
    for (auto p : original) {
        if (p.q < 0 || p.q >= nq || p.t < 0 || p.t >= nt || mapping[p.q] >= 0 || owner[p.t] >= 0)
            throw std::invalid_argument("Invalid capacity-one primary");
        mapping[p.q] = p.t;
        owner[p.t] = p.q;
        strand[p.q] = p.reverse;
    }
    std::vector<int> protectedq(nq, -1);
    for (auto p : protected_input)
        protectedq[p.q] = p.t;
    bool all_protected = true;
    for (auto p : original)
        all_protected &= protectedq[p.q] == p.t;
    std::vector<Anchor> anchors;
    if (cfg.supported_run_anchors) {
        for (int a = 0; a < nq;) {
            if (mapping[a] < 0) {
                ++a;
                continue;
            }
            int b = a + 1, u = strand[a] ? nt - 1 - mapping[a] : mapping[a];
            const bool rev = strand[a];
            while (b < nq && mapping[b] >= 0 && strand[b] == rev &&
                   (rev ? nt - 1 - mapping[b] : mapping[b]) == u + b - a)
                ++b;
            // Previously selected relations can locate a neighboring gap even
            // when indels fragment the supporting path into short pair runs.
            // Each new gap/flank still pays its own HOXD acceptance threshold.
            if (cfg.supported_all_runs)
                anchors.push_back({a, b, u, u + b - a, rev});
            else if (b - a >= 24) {
                int matches = 0, counts[4]{};
                for (int x = a; x < b; ++x) {
                    int k = base(q[x]);
                    if (k >= 0) {
                        ++counts[k];
                        matches += q[x] == (rev ? complement(t[mapping[x]]) : t[mapping[x]]);
                    }
                }
                double h = 0;
                for (int n : counts)
                    if (n) {
                        double p = double(n) / (b - a);
                        h -= p * std::log2(p);
                    }
                if (matches * 10 >= (b - a) * 7 && h >= 1.2)
                    anchors.push_back({a, b, u, u + b - a, rev});
            }
            a = b;
        }
    } else {
        auto qkeys = keys(q, cfg.seed), tkeys = keys(t, cfg.seed);
        auto qc = frequencies(qkeys), tc = frequencies(tkeys);
        for (int i = 0; i < nq;) {
            if (mapping[i] < 0 || base(q[i]) < 0 ||
                q[i] != (strand[i] ? complement(t[mapping[i]]) : t[mapping[i]])) {
                ++i;
                continue;
            }
            int a = i, b = i + 1;
            bool rev = strand[i];
            int u = rev ? nt - 1 - mapping[i] : mapping[i];
            while (b < nq && mapping[b] >= 0 && strand[b] == rev &&
                   (rev ? nt - 1 - mapping[b] : mapping[b]) == u + b - a && base(q[b]) >= 0 &&
                   q[b] == (rev ? complement(t[mapping[b]]) : t[mapping[b]]))
                ++b;
            bool unique = false;
            for (int j = a; j + cfg.seed <= b; ++j) {
                auto k = qkeys[j];
                auto x = tc.find(k);
                if (k != UINT32_MAX && qc.at(k) == 1 && x != tc.end() && x->second == 1) {
                    unique = true;
                    break;
                }
            }
            if (unique)
                anchors.push_back({a, b, u, u + b - a, rev});
            i = b;
        }
    }
    stats.anchors = anchors.size();
    auto apply = [&](int qs, int us, bool rev, const Alignment& a) {
        for (int x = qs; x < qs + a.nq; ++x)
            if (mapping[x] >= 0) {
                owner[mapping[x]] = -1;
                mapping[x] = -1;
            }
        int x = qs, y = us;
        for (char op : a.ops) {
            if (op == '=' || op == 'X') {
                int z = rev ? nt - 1 - y : y;
                if (owner[z] >= 0)
                    throw std::logic_error("Affine transaction has external conflict");
                mapping[x] = z;
                owner[z] = x;
                strand[x] = rev;
            }
            if (op != 'D')
                ++x;
            if (op != 'I')
                ++y;
        }
    };
    for (std::size_t z = 1; z < anchors.size(); ++z) {
        const auto& l = anchors[z - 1];
        const auto& r = anchors[z];
        int m = r.qs - l.qe, n = r.us - l.ue;
        if (l.reverse != r.reverse || m < 0 || n < 0 || std::max(m, n) > cfg.max_span ||
            std::abs(m - n) > cfg.max_imbalance || m + n == 0)
            continue;
        if (all_protected && (m == 0 || n == 0)) {
            ++stats.no_new_capacity;
            continue;
        }
        bool internal = true, perfect = m == n;
        int oldscore = 0, x = l.qe, y = l.ue, freeq = m, freet = n;
        const auto& oriented = l.reverse ? rc : t;
        for (int i = l.qe; i < r.qs; ++i)
            if (mapping[i] >= 0) {
                int u = l.reverse ? nt - 1 - mapping[i] : mapping[i];
                if (strand[i] != l.reverse || u < y || u >= r.us) {
                    internal = false;
                    break;
                }
                --freeq;
                int dq = i - x, dt = u - y;
                if (dq)
                    oldscore -= cfg.gap_open + dq * cfg.gap_extend;
                if (dt)
                    oldscore -= cfg.gap_open + dt * cfg.gap_extend;
                oldscore += substitution(q[i], oriented[u]);
                perfect &= dq == 0 && dt == 0 && q[i] == oriented[u];
                x = i + 1;
                y = u + 1;
            }
        for (int u = l.ue; u < r.us && internal; ++u) {
            int pos = l.reverse ? nt - 1 - u : u;
            internal = owner[pos] < 0 || (owner[pos] >= l.qe && owner[pos] < r.qs);
            freet -= owner[pos] >= 0;
        }
        perfect &= x == r.qs && y == r.us;
        if (!internal) {
            ++stats.blocked;
            continue;
        }
        if (perfect)
            continue;
        if (all_protected && (!freeq || !freet)) {
            ++stats.no_new_capacity;
            continue;
        }
        if (r.qs > x)
            oldscore -= cfg.gap_open + (r.qs - x) * cfg.gap_extend;
        if (r.us > y)
            oldscore -= cfg.gap_open + (r.us - y) * cfg.gap_extend;
        Config local = cfg;
        local.cell_budget = cfg.cell_budget - stats.cells;
        if (local.cell_budget <= 0)
            break;
        auto a = align(std::string_view(q).substr(l.qe, m),
                       std::string_view(oriented).substr(l.ue, n), local);
        ++stats.attempts;
        stats.cells += a.cells;
        if (!a.completed || a.score < cfg.minimum_closed_score || a.score <= oldscore)
            continue;
        bool preserves = true;
        int px = l.qe, pu = l.ue;
        for (char op : a.ops) {
            if (op != 'D') {
                int pt = op == 'I' ? -1 : (l.reverse ? nt - 1 - pu : pu);
                if (protectedq[px] >= 0 && protectedq[px] != pt)
                    preserves = false;
                ++px;
            }
            if (op != 'I')
                ++pu;
        }
        if (!preserves) {
            ++stats.blocked;
            continue;
        }
        apply(l.qe, l.ue, l.reverse, a);
        ++stats.accepted;
    }
    // Sequence-supported open ends: operate only on free coordinates. This is
    // a supplementary local edge operation, never a whole-case fallback.
    for (const auto& a : anchors)
        for (int direction : {-1, 1}) {
            int x = direction < 0 ? a.qs - 1 : a.qe, u = direction < 0 ? a.us - 1 : a.ue;
            std::string qs, ts;
            for (int i = x, k = 0; k < cfg.tail && i >= 0 && i < nq && mapping[i] < 0;
                 ++k, i += direction)
                qs += q[i];
            const auto& oriented = a.reverse ? rc : t;
            for (int j = u, k = 0;
                 k < cfg.tail && j >= 0 && j < nt && owner[a.reverse ? nt - 1 - j : j] < 0;
                 ++k, j += direction)
                ts += oriented[j];
            if (qs.empty() || ts.empty())
                continue;
            Config local = cfg;
            local.cell_budget = cfg.cell_budget - stats.cells;
            if (local.cell_budget <= 0)
                continue;
            auto al = align(qs, ts, local, true);
            stats.cells += al.cells;
            if (!al.completed || al.score < cfg.minimum_tail_score || al.nq == 0 || al.nt == 0)
                continue;
            int i = x, j = u;
            for (char op : al.ops) {
                if (op == '=' || op == 'X') {
                    int pos = a.reverse ? nt - 1 - j : j;
                    if (owner[pos] >= 0 || mapping[i] >= 0)
                        throw std::logic_error("Extension conflict");
                    mapping[i] = pos;
                    owner[pos] = i;
                    strand[i] = a.reverse;
                }
                if (op != 'D')
                    i += direction;
                if (op != 'I')
                    j += direction;
            }
            ++stats.tails;
        }
    std::vector<Point> out;
    out.reserve(original.size());
    for (int i = 0; i < nq; ++i)
        if (mapping[i] >= 0)
            out.push_back({i, mapping[i], strand[i]});
    if (linear_endpoint_difference) {
        std::int64_t retained = 0;
        // The validated input and emitted output each have unique query coordinates.
        for (const auto p : original)
            retained += mapping[p.q] == p.t && strand[p.q] == p.reverse;
        stats.removed += std::int64_t(original.size()) - retained;
        stats.added += std::int64_t(out.size()) - retained;
    } else {
        auto old = original;
        std::sort(old.begin(), old.end());
        for (auto p : old)
            stats.removed += !std::binary_search(out.begin(), out.end(), p);
        for (auto p : out)
            stats.added += !std::binary_search(old.begin(), old.end(), p);
    }
    return out;
}
}  // namespace competitive
