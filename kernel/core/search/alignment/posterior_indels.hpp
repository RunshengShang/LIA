#pragma once
namespace domain_refine {
// Between two observed anchors, sum over alternative small indel placements.
// Decode the monotone set maximizing expected correct nucleotide pairs,
// then compare that expectation with the current matching in the same window.
struct IndelState {
    double m = 0, i = 0, d = 0;
};
inline bool posterior_window(Ledger& map, int x, int origin, int dy, int m, int n, int& budget) {
    const bool rev = dy < 0;
    int count = 0, ident = 0;
    for (int i = 0; i < m; ++i) {
        int old = map.to[x + i];
        if (old < 0)
            continue;
        int j = (old - origin) * dy;
        if (j < 0 || j >= n || map.rev[x + i] != rev)
            return false;
        ++count;
        ident += map.same({x + i, old, rev});
    }
    for (int j = 0; j < n; ++j) {
        int u = map.from[origin + dy * j];
        if (u >= 0 && (u < x || u >= x + m))
            return false;
    }
    if (count == m && count == n)
        return false;
    if (count < 2 || 3 * count < std::min(m, n) || (m + 1) * (n + 1) > budget)
        return false;
    budget -= (m + 1) * (n + 1);
    std::string b(n, ' ');
    for (int j = 0; j < n; ++j) {
        char z = map.t[origin + dy * j];
        b[j] = rev ? competitive::complement(z) : z;
        if (competitive::base(b[j]) < 0)
            return false;
    }
    for (int i = 0; i < m; ++i)
        if (competitive::base(map.q[x + i]) < 0)
            return false;
    const double err = std::clamp((count - ident + 2.) / (count + 14.), .04, .36);
    const double same = 4 * (1 - err), different = 4 * err / 3., open = .018, stay = .62;
    const int w = n + 1, size = (m + 1) * w;
    std::vector<IndelState> f(size), r(size);
    auto emission = [&](int i, int j) { return map.q[x + i] == b[j] ? same : different; };
    f[0].m = 1;
    for (int i = 0; i <= m; ++i)
        for (int j = 0; j <= n; ++j) {
            int u = i * w + j;
            auto& z = f[u];
            if (i && j) {
                auto a = f[u - w - 1];
                z.m = emission(i - 1, j - 1) * ((1 - 2 * open) * a.m + (1 - stay) * (a.i + a.d));
            }
            if (i)
                z.i = open * f[u - w].m + stay * f[u - w].i;
            if (j)
                z.d = open * f[u - 1].m + stay * f[u - 1].d;
        }
    r.back() = {1 - 2 * open, 1 - stay, 1 - stay};
    auto last = f.back();
    double norm = last.m * r.back().m + (last.i + last.d) * (1 - stay);
    if (!(norm > 0))
        return false;
    for (int i = m; i >= 0; --i)
        for (int j = n; j >= 0; --j) {
            if (i == m && j == n)
                continue;
            int u = i * w + j;
            double diag = i < m && j < n ? emission(i, j) * r[u + w + 1].m : 0;
            double down = i < m ? r[u + w].i : 0, right = j < n ? r[u + 1].d : 0;
            r[u] = {(1 - 2 * open) * diag + open * (down + right), (1 - stay) * diag + stay * down,
                    (1 - stay) * diag + stay * right};
        }
    std::vector<double> dp(size);
    std::vector<unsigned char> trace(size);
    double incumbent = 0;
    for (int i = 1; i <= m; ++i)
        for (int j = 1; j <= n; ++j) {
            int u = i * w + j;
            double posterior = f[u].m * r[u].m / norm;
            double reward = posterior - .18;
            if (map.agrees({x + i - 1, origin + (j - 1) * dy, rev}))
                incumbent += reward;
            double paired = dp[u - w - 1] + reward;
            dp[u] = std::max({paired, dp[u - w], dp[u - 1]});
            trace[u] = dp[u] == paired ? 1 : dp[u] == dp[u - w] ? 2 : 3;
        }
    if (dp.back() < incumbent + .35)
        return false;
    int i = m, j = n;
    std::vector<Point> next;
    while (i && j) {
        auto dir = trace[i * w + j];
        if (dir == 1) {
            --i;
            --j;
            next.push_back({x + i, origin + dy * j, rev});
        } else if (dir == 2)
            --i;
        else
            --j;
    }
    if (int(next.size()) < count)
        return false;
    for (auto p : next)
        if (map.terminal[p.q] && !map.agrees(p))
            return false;
    for (int u = x; u < x + m; ++u)
        if (map.terminal[u] && map.to[u] >= 0 &&
            std::none_of(next.begin(), next.end(),
                         [&](Point p) { return p.q == u && map.agrees(p); }))
            return false;
    for (int u = x; u < x + m; ++u)
        if (map.to[u] >= 0) {
            map.from[map.to[u]] = -1;
            map.to[u] = -1;
        }
    for (auto p : next) {
        map.to[p.q] = p.t;
        map.from[p.t] = p.q;
        map.rev[p.q] = rev;
    }
    return true;
}
inline bool supported_composition(const Ledger& map) {
    auto biased = [](const std::string& seq) {
        std::array<double, 4> counts{};
        double n = 0;
        for (char c : seq) {
            int b = competitive::base(c);
            if (b >= 0) {
                ++counts[b];
                ++n;
            }
        }
        double sum = 0;
        for (double k : counts)
            sum += k * k;
        return n == 0 || sum > .29 * n * n;
    };
    return !biased(map.q) && !biased(map.t);
}
inline int posterior_indels(Ledger& map) {
    int last = -1, run = 0, budget = 240000, changed = 0;
    for (int x = 0; x < int(map.to.size()) && budget > 0; ++x) {
        int y = map.to[x];
        if (y < 0 || competitive::base(map.q[x]) < 0 || !map.same({x, y, map.rev[x]})) {
            run = 0;
            continue;
        }
        int dy = map.rev[x] ? -1 : 1;
        if (!x || !run || map.to[x - 1] != y - dy || map.rev[x - 1] != map.rev[x])
            run = 0;
        ++run;
        if (run == 7 && last >= 0 && map.rev[last] == map.rev[x]) {
            int m = x - 6 - last - 1, origin = map.to[last] + dy, n = (y - 6 * dy - origin) * dy;
            if (m > 0 && n > 0 && std::max(m, n) <= 80 && std::abs(m - n) <= 30)
                changed += posterior_window(map, last + 1, origin, dy, m, n, budget);
        }
        if (run >= 7)
            last = x;
    }
    // A divergent tract may never contain seven consecutive identities.
    // Track aligned 12-mers in a rolling mask; accept their central two
    // bases as an anchor only with ten identities and a complex word.
    int bits = 0, span = 0, anchor = -1, extra = 90000, prev = -2, step = 0;
    for (int x = 0; x < int(map.to.size()) && extra > 0; ++x) {
        int y = map.to[x], dy = map.rev[x] ? -1 : 1;
        if (y < 0 || competitive::base(map.q[x]) < 0) {
            span = 0;
            continue;
        }
        if (!span || prev + dy != y || step != dy) {
            bits = 0;
            span = 0;
        }
        ++span;
        prev = y;
        step = dy;
        bits = ((bits << 1) | int(map.same({x, y, map.rev[x]}))) & 4095;
        if (span < 12 || (bits & 96) != 96 || __builtin_popcount(unsigned(bits)) < 10)
            continue;
        int center = x - 6;
        if (anchor >= 0 && center - anchor >= 5 && center - anchor <= 129 &&
            map.rev[anchor] == map.rev[x]) {
            int m = center - anchor - 1, orig = map.to[anchor] + dy,
                n = (map.to[center] - orig) * dy;
            if (n > 0 && n <= 128 && std::abs(m - n) <= 32) {
                int seen = 0;
                for (int u = x - 11; u <= x; ++u)
                    seen |= 1 << competitive::base(map.q[u]);
                if (__builtin_popcount(unsigned(seen)) >= 3)
                    changed += posterior_window(map, anchor + 1, orig, dy, m, n, extra);
            }
        }
        anchor = center;
    }
    return changed;
}
}  // namespace domain_refine
