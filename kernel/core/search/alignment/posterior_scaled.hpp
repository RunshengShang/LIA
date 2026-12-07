#pragma once
// Included inside coordinate_refine after the unchanged logarithmic reference.
// Row normalization changes arithmetic only. It does not change affine path
// weights, coding constraints, capacity, the decoder objective or tie order.
struct ScaledPosteriorStats {
    long long calls = 0, fallbacks = 0, forced = 0, cells = 0, numerical_ties = 0;
};
inline std::vector<std::pair<int, int>>
posterior_scaled(const std::string& q, const std::string& t, const Config& cfg,
                 const std::vector<std::pair<int, int>>& required = {},
                 ScaledPosteriorStats* stats = nullptr) {
    if (stats)
        ++stats->calls;
    const int m = q.size(), n = t.size(), band = cfg.band + std::abs(m - n), w = 2 * band + 1;
    constexpr double neg = -1e100;
    using Cell = std::array<double, 3>;
    const Cell zero{};
    std::vector<Cell> f, b;
    std::vector<double> fs, bs, dp;
    std::vector<unsigned char> trace, uncertain;
    std::vector<std::size_t> last_pair;
    auto fallback = [&] {
        // Release the attempted matrices before allocating the reference matrices.
        // The 66-byte cell budget below therefore remains a peak, not an overlap.
        std::vector<Cell>().swap(f);
        std::vector<Cell>().swap(b);
        std::vector<double>().swap(dp);
        std::vector<unsigned char>().swap(trace);
        std::vector<unsigned char>().swap(uncertain);
        std::vector<std::size_t>().swap(last_pair);
        if (stats) {
            ++stats->fallbacks;
        }
        return posterior_reference(q, t, cfg, required);
    };
    if (cfg.temperature < .25 || cfg.temperature > 4.)
        return fallback();
    auto valid = [&](int i, int j) {
        return i >= 0 && i <= m && j >= 0 && j <= n && std::abs(i - j) <= band;
    };
    auto at = [&](int i, int j) { return std::size_t(i) * w + j - i + band; };
    auto get = [&](const std::vector<Cell>& v, int i, int j) -> const Cell& {
        return valid(i, j) ? v[at(i, j)] : zero;
    };
    const bool constrained = !required.empty();
    std::vector<int> forced_q, forced_t;
    if (constrained) {
        forced_q.assign(m, -1);
        forced_t.assign(n, -1);
        std::set<std::pair<int, int>> ordered(required.begin(), required.end());
        int lastq = -1, lastt = -1;
        for (auto [x, y] : ordered) {
            if (x < 0 || y < 0 || x >= m || y >= n || x <= lastq || y <= lastt ||
                !valid(x + 1, y + 1))
                return {};
            forced_q[x] = y;
            forced_t[y] = x;
            lastq = x;
            lastt = y;
        }
        bool optional_pair = false;
        lastq = lastt = -1;
        for (auto [x, y] : ordered) {
            optional_pair |= x - lastq > 1 && y - lastt > 1;
            lastq = x;
            lastt = y;
        }
        optional_pair |= m - lastq > 1 && n - lastt > 1;
        if (!optional_pair) {
            if (stats)
                ++stats->forced;
            return {ordered.begin(), ordered.end()};
        }
    }
    const double go = std::exp(-4.3 / cfg.temperature), ge = std::exp(-.3 / cfg.temperature);
    std::array<std::array<double, 5>, 5> emission{};
    std::vector<int> qa(m), ta(n);
    for (int i = 0; i < m; ++i)
        qa[i] = std::max(0, competitive::base(q[i]) + 1);
    for (int j = 0; j < n; ++j)
        ta[j] = std::max(0, competitive::base(t[j]) + 1);
    for (int a = 0; a < 5; ++a)
        for (int b = 0; b < 5; ++b)
            emission[a][b] = std::exp(competitive::substitution("NACGT"[a], "NACGT"[b]) /
                                      (100. * cfg.temperature));
    f.assign(std::size_t(m + 1) * w, zero);
    b = f;
    fs.resize(m + 1);
    bs.resize(m + 1);
    // Tiny positive intermediate mass triggers the original log calculation
    // before it can underflow. This is a numerical fallback, not an admission gate.
    auto safe = [&](const Cell& v) {
        for (double x : v)
            if (x > 0. && x < 1e-250)
                return false;
        return true;
    };
    for (int i = 0; i <= m; ++i) {
        double largest = 0.;
        for (int j = std::max(0, i - band); j <= std::min(n, i + band); ++j) {
            auto& z = f[at(i, j)];
            if (i == 0 && j == 0)
                z[0] = 1.;
            if (i && j) {
                const auto& p = get(f, i - 1, j - 1);
                z[0] = (p[0] + p[1] + p[2]) * emission[qa[i - 1]][ta[j - 1]];
            }
            if (i) {
                const auto& p = get(f, i - 1, j);
                z[1] = p[0] * go + p[1] * ge;
            }
            if (j) {
                const auto& p = get(f, i, j - 1);
                z[2] = p[0] * go + p[2] * ge;
            }
            if (!safe(z)) {
                return fallback();
            }
            largest = std::max({largest, z[0], z[1], z[2]});
            if (stats)
                ++stats->cells;
        }
        if (!(largest > 0.) || !std::isfinite(largest))
            return fallback();
        fs[i] = (i ? fs[i - 1] : 0.) + std::log(largest);
        for (int j = std::max(0, i - band); j <= std::min(n, i + band); ++j)
            for (double& x : f[at(i, j)])
                x /= largest;
    }
    for (int i = m; i >= 0; --i) {
        double largest = 0.;
        for (int j = std::min(n, i + band); j >= std::max(0, i - band); --j) {
            auto& z = b[at(i, j)];
            if (i == m && j == n)
                z = {1., 1., 1.};
            else {
                double diag =
                    i < m && j < n ? get(b, i + 1, j + 1)[0] * emission[qa[i]][ta[j]] : 0.;
                const auto& ins = get(b, i + 1, j);
                const auto& del = get(b, i, j + 1);
                z = {diag + ins[1] * go + del[2] * go, diag + ins[1] * ge, diag + del[2] * ge};
            }
            if (!safe(z)) {
                return fallback();
            }
            largest = std::max({largest, z[0], z[1], z[2]});
            if (stats)
                ++stats->cells;
        }
        if (!(largest > 0.) || !std::isfinite(largest))
            return fallback();
        bs[i] = (i < m ? bs[i + 1] : 0.) + std::log(largest);
        for (int j = std::max(0, i - band); j <= std::min(n, i + band); ++j)
            for (double& x : b[at(i, j)])
                x /= largest;
    }
    const auto last = f[at(m, n)];
    double mass = last[0] + last[1] + last[2];
    if (!(mass > 0.) || !(b[at(0, 0)][0] > 0.))
        return fallback();
    const double logz = std::log(mass) + fs[m], backz = std::log(b[at(0, 0)][0]) + bs[0];
    if (!std::isfinite(logz) || std::abs(logz - backz) > 1e-9 * (1 + std::abs(logz)))
        return fallback();
    dp.assign(std::size_t(m + 1) * w, neg);
    trace.assign(dp.size(), 255);
    dp[at(0, 0)] = 0.;
    // A matched cell uniquely identifies its complete chosen paired prefix.
    // Gap steps retain that identity, so equal routes with the same coordinates
    // do not need fallback. Propagate ambiguity only along a competitive path.
    last_pair.resize(dp.size());
    uncertain.resize(dp.size());
    auto val = [&](int i, int j) { return valid(i, j) ? dp[at(i, j)] : neg; };
    for (int i = 0; i <= m; ++i) {
        const double delta = fs[i] + bs[i] - logz,
                     factor = std::abs(delta) < 640. ? std::exp(delta) : 0.;
        for (int j = std::max(0, i - band); j <= std::min(n, i + band); ++j) {
            if (!i && !j)
                continue;
            double best = neg;
            unsigned char op = 255;
            std::size_t identity = 0;
            bool ambiguous = false;
            if (i && j &&
                (!constrained || ((forced_q[i - 1] < 0 || forced_q[i - 1] == j - 1) &&
                                  (forced_t[j - 1] < 0 || forced_t[j - 1] == i - 1)))) {
                const double x = f[at(i, j)][0], y = b[at(i, j)][0], product = x * y;
                double p = 0.;
                if (x > 0. && y > 0.)
                    p = factor > 0. && product > 1e-280
                            ? product * factor
                            : std::exp(std::log(x) + std::log(y) + delta);
                if (!std::isfinite(p) || p > 1. + 1e-7) {
                    return fallback();
                }
                p = std::min(1., p);
                best = val(i - 1, j - 1) + p - cfg.posterior_threshold;
                op = 0;
                identity = at(i, j) + 1;
                ambiguous = uncertain[at(i - 1, j - 1)];
            }
            auto consider = [&](int x, int y, unsigned char move) {
                if (!valid(x, y))
                    return;
                const auto index = at(x, y);
                const double other = dp[index];
                const double epsilon =
                    1e-9 * (1. + m + n + std::max(std::abs(best), std::abs(other)));
                const bool tied =
                    best > -1e99 && other > -1e99 && std::abs(other - best) <= epsilon;
                const bool different = identity != last_pair[index];
                if (other >= best) {
                    bool prior = ambiguous;
                    best = other;
                    op = move;
                    identity = last_pair[index];
                    ambiguous = uncertain[index] || (tied && (different || prior));
                } else if (tied)
                    ambiguous = ambiguous || different || uncertain[index];
            };
            if (i && (!constrained || forced_q[i - 1] < 0))
                consider(i - 1, j, 1);
            if (j && (!constrained || forced_t[j - 1] < 0))
                consider(i, j - 1, 2);
            dp[at(i, j)] = best;
            trace[at(i, j)] = op;
            last_pair[at(i, j)] = identity;
            uncertain[at(i, j)] = ambiguous;
        }
    }
    if (dp[at(m, n)] < -1e99)
        return {};
    if (uncertain[at(m, n)]) {
        if (stats)
            ++stats->numerical_ties;
        return fallback();
    }
    std::vector<std::pair<int, int>> out;
    int i = m, j = n;
    while (i || j) {
        int op = trace[at(i, j)];
        if (op == 0)
            out.emplace_back(--i, --j);
        else if (op == 1)
            --i;
        else if (op == 2)
            --j;
        else
            return fallback();
    }
    std::reverse(out.begin(), out.end());
    return out;
}
inline std::vector<std::pair<int, int>>
posterior(const std::string& q, const std::string& t, const Config& cfg,
          const std::vector<std::pair<int, int>>& required = {}) {
    if (std::getenv("LIA_NO_SCALED_POSTERIOR"))
        return posterior_reference(q, t, cfg, required);
    return posterior_scaled(q, t, cfg, required);
}
