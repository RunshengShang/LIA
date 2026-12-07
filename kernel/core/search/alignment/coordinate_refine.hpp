#pragma once
#include <alignment/coding_rescue.hpp>
#include <atomic>
#include <exception>
#include <mutex>
#include <thread>

// Local nucleotide-coordinate refinement. Only sequences and current pairs
// enter this API. Coding evidence and exact anchors constrain replacements.
namespace coordinate_refine {
using competitive::Point;
inline bool enabled = true;
struct Config {
    int anchor = 12, max_span = 2048, band = 64, mode = 1;
    double temperature = 1., posterior_threshold = .25;
    long long cells = 64000000;
    unsigned threads = 1;
};
// These are normalized weights over affine-score paths, not a calibrated
// evolutionary likelihood. The decoder rewards a correct pair three times as
// much as it penalizes a false pair: P - .25, up to an irrelevant scale factor.
inline double add(double a, double b) {
    if (a < -1e99)
        return b;
    if (b < -1e99)
        return a;
    double m = std::max(a, b);
    return m + std::log1p(std::exp(-std::abs(a - b)));
}
inline double add(double a, double b, double c) {
    return add(add(a, b), c);
}
inline std::vector<std::pair<int, int>>
posterior_reference(const std::string& q, const std::string& t, const Config& cfg,
                    const std::vector<std::pair<int, int>>& required = {}) {
    const int m = q.size(), n = t.size(), band = cfg.band + std::abs(m - n), w = 2 * band + 1;
    constexpr double neg = -1e100;
    using Cell = std::array<double, 3>;
    Cell absent{neg, neg, neg};
    auto valid = [&](int i, int j) {
        return i >= 0 && i <= m && j >= 0 && j <= n && std::abs(i - j) <= band;
    };
    auto at = [&](int i, int j) { return std::size_t(i) * w + j - i + band; };
    auto get = [&](const std::vector<Cell>& v, int i, int j) {
        return valid(i, j) ? v[at(i, j)] : absent;
    };
    // Sequence path weights stay unchanged. Only the expected-accuracy
    // decoder must retain existing coding-protected relations. Crossing or
    // out-of-band constraints are infeasible, so the caller retains its input.
    const bool constrained = !required.empty();
    std::vector<int> forced_q, forced_t;
    if (constrained) {
        forced_q.assign(m, -1);
        forced_t.assign(n, -1);
        std::set<std::pair<int, int>> ordered(required.begin(), required.end());
        int lastq = -1, lastt = -1;
        for (auto [x, y] : ordered) {
            if (x < 0 || x >= m || y < 0 || y >= n || x <= lastq || y <= lastt ||
                !valid(x + 1, y + 1))
                return {};
            forced_q[x] = y;
            forced_t[y] = x;
            lastq = x;
            lastt = y;
        }
        // Each additional pair must lie between the same two consecutive required
        // pairs on both axes. If every such interval has one empty axis, there is
        // no optional paired coordinate. The decoder result is forced regardless
        // of posterior weights; avoid both probability matrices and all exp/log.
        bool optional_pair = false;
        lastq = lastt = -1;
        for (auto [x, y] : ordered) {
            optional_pair |= x - lastq > 1 && y - lastt > 1;
            lastq = x;
            lastt = y;
        }
        optional_pair |= m - lastq > 1 && n - lastt > 1;
        if (!optional_pair)
            return {ordered.begin(), ordered.end()};
    }
    std::vector<Cell> f(std::size_t(m + 1) * w, absent), b = f;
    double go = 4. / cfg.temperature, ge = .3 / cfg.temperature;
    auto score = [&](int i, int j) {
        return competitive::substitution(q[i], t[j]) / (100. * cfg.temperature);
    };
    f[at(0, 0)][0] = 0;
    for (int i = 0; i <= m; ++i)
        for (int j = std::max(0, i - band); j <= std::min(n, i + band); ++j) {
            auto& z = f[at(i, j)];
            if (i && j) {
                auto p = get(f, i - 1, j - 1);
                z[0] = add(p[0], p[1], p[2]) + score(i - 1, j - 1);
            }
            if (i) {
                auto p = get(f, i - 1, j);
                z[1] = add(p[0] - go - ge, p[1] - ge);
            }
            if (j) {
                auto p = get(f, i, j - 1);
                z[2] = add(p[0] - go - ge, p[2] - ge);
            }
        }
    b[at(m, n)] = {0, 0, 0};
    for (int i = m; i >= 0; --i)
        for (int j = std::min(n, i + band); j >= std::max(0, i - band); --j) {
            if (i == m && j == n)
                continue;
            double diag = i < m && j < n ? get(b, i + 1, j + 1)[0] + score(i, j) : neg;
            auto ins = get(b, i + 1, j), del = get(b, i, j + 1);
            b[at(i, j)] = {add(diag, ins[1] - go - ge, del[2] - go - ge), add(diag, ins[1] - ge),
                           add(diag, del[2] - ge)};
        }
    auto last = f[at(m, n)];
    double z = add(last[0], last[1], last[2]);
    if (std::abs(z - b[at(0, 0)][0]) > 1e-7 * (1 + std::abs(z)))
        throw std::logic_error("Posterior partition mismatch");
    std::vector<double> dp(std::size_t(m + 1) * w, neg);
    std::vector<unsigned char> trace(dp.size(), 255);
    dp[at(0, 0)] = 0;
    auto val = [&](int i, int j) { return valid(i, j) ? dp[at(i, j)] : neg; };
    for (int i = 0; i <= m; ++i)
        for (int j = std::max(0, i - band); j <= std::min(n, i + band); ++j) {
            if (!i && !j)
                continue;
            double best = neg;
            unsigned char op = 255;
            if (i && j &&
                (!constrained || ((forced_q[i - 1] < 0 || forced_q[i - 1] == j - 1) &&
                                  (forced_t[j - 1] < 0 || forced_t[j - 1] == i - 1)))) {
                double lp = f[at(i, j)][0] + b[at(i, j)][0] - z;
                if (lp > 1e-6)
                    throw std::logic_error("Posterior exceeds one");
                double p = std::exp(std::min(0., lp));
                best = val(i - 1, j - 1) + p - cfg.posterior_threshold;
                op = 0;
            }
            if (i && (!constrained || forced_q[i - 1] < 0) && val(i - 1, j) >= best) {
                best = val(i - 1, j);
                op = 1;
            }
            if (j && (!constrained || forced_t[j - 1] < 0) && val(i, j - 1) >= best) {
                best = val(i, j - 1);
                op = 2;
            }
            dp[at(i, j)] = best;
            trace[at(i, j)] = op;
        }
    if (dp[at(m, n)] < -1e99)
        return {};
    std::vector<std::pair<int, int>> out;
    int i = m, j = n;
    while (i || j) {
        int op = trace[at(i, j)];
        if (op == 0) {
            out.emplace_back(--i, --j);
        } else if (op == 1)
            --i;
        else if (op == 2)
            --j;
        else
            throw std::logic_error("Invalid posterior trace");
    }
    std::reverse(out.begin(), out.end());
    return out;
}
#include <alignment/posterior_scaled.hpp>
inline coding_rescue::Result refine(const std::string& q, const std::string& t,
                                    const std::vector<Point>& input, const Config& cfg = {}) {
    if (q.size() > INT32_MAX || t.size() > INT32_MAX)
        throw std::invalid_argument("Coordinate range");
    if (cfg.anchor < 1 || cfg.max_span < 1 || cfg.max_span > 4096 || cfg.band < 0 ||
        cfg.band > 256 || cfg.mode < 0 || cfg.mode > 1 || cfg.cells < 0 || cfg.threads < 1 ||
        cfg.threads > 64 || !std::isfinite(cfg.temperature) || cfg.temperature <= 0 ||
        !std::isfinite(cfg.posterior_threshold) || cfg.posterior_threshold < 0 ||
        cfg.posterior_threshold > 1)
        throw std::invalid_argument("Invalid coordinate refinement configuration");
    auto old = input;
    if (!std::is_sorted(old.begin(), old.end()))
        std::sort(old.begin(), old.end());
    coding_rescue::Result out;
    auto& counts = out.counts;
    std::vector<int> qm(q.size(), -1), tm(t.size(), -1);
    for (std::size_t i = 0; i < old.size(); ++i) {
        auto p = old[i];
        if (p.q < 0 || p.t < 0 || p.q >= int(q.size()) || p.t >= int(t.size()) || qm[p.q] >= 0 ||
            tm[p.t] >= 0)
            throw std::invalid_argument("Invalid input capacity");
        qm[p.q] = i;
        tm[p.t] = i;
    }
    ns_make_tables(1);
    protein_splice::Config pc;
    pc.min_orf = 30;
    protein_splice::Stats st;
    auto jobs = protein_splice::jobs(q, t, old, pc, st);
    std::vector<bool> protect(q.size());
    long long protected_pairs = 0;
    std::vector<int> protected_q(q.size() + 1), protected_t(t.size() + 1);
    // Protection is deliberately more inclusive than coding rescue: ambiguous
    // reading frames may veto nucleotide-only edits, without authorizing new CDS.
    for (const auto& j : jobs) {
        ++counts["coding_jobs"];
        int n = (j.source_q ? q : t).size(), lo = std::max(0, j.start - 90),
            hi = std::min(n, j.end + 90);
        if (j.rev) {
            int x = n - hi;
            hi = n - lo;
            lo = x;
        }
        auto& delta = j.source_q ? protected_q : protected_t;
        ++delta[lo];
        --delta[hi];
    }
    for (std::size_t i = 1; i < protected_q.size(); ++i)
        protected_q[i] += protected_q[i - 1];
    for (std::size_t i = 1; i < protected_t.size(); ++i)
        protected_t[i] += protected_t[i - 1];
    for (auto p : old)
        if (protected_q[p.q] || protected_t[p.t]) {
            protect[p.q] = true;
            ++protected_pairs;
        }
    counts["protected_pairs"] = protected_pairs;
    const auto rc = competitive::revcomp(t);
    struct Anchor {
        int q0, q1, u0, u1;
        bool rev;
    };
    std::vector<Anchor> anchors;
    for (std::size_t a = 0; a < old.size();) {
        auto p = old[a];
        auto& g = p.reverse ? rc : t;
        int u = p.reverse ? int(t.size()) - 1 - p.t : p.t;
        if (competitive::base(q[p.q]) < 0 || q[p.q] != g[u]) {
            ++a;
            continue;
        }
        auto b = a + 1;
        while (b < old.size()) {
            auto z = old[b];
            if (z.reverse != p.reverse || z.q != p.q + int(b - a) ||
                z.t != p.t + (p.reverse ? -1 : 1) * int(b - a) || competitive::base(q[z.q]) < 0 ||
                q[z.q] != g[u + int(b - a)])
                break;
            ++b;
        }
        if (b - a >= std::size_t(cfg.anchor))
            anchors.push_back({p.q, p.q + int(b - a), u, u + int(b - a), p.reverse});
        a = b;
    }
    counts["anchors"] = anchors.size();
    long long cells = 0;
    // Admission uses only the immutable original mapping and its original serial
    // cell budget. Adjacent anchor windows have disjoint query interiors.
    struct Window {
        Anchor a, b;
        std::vector<Point> before;
        std::vector<std::pair<int, int>> required, aligned;
        long long cost;
        bool completed = false;
    };
    std::vector<Window> windows;
    for (std::size_t k = 1; k < anchors.size(); ++k) {
        auto a = anchors[k - 1], b = anchors[k];
        int nq = b.q0 - a.q1, nt = b.u0 - a.u1;
        if (a.rev != b.rev || nq < 8 || nt < 8 || nq > cfg.max_span || nt > cfg.max_span ||
            std::abs(nq - nt) > 128)
            continue;
        std::vector<Point> before;
        bool good = true;
        int matches = 0;
        for (int x = a.q1; x < b.q0; ++x)
            if (qm[x] >= 0) {
                auto p = old[qm[x]];
                int u = a.rev ? int(t.size()) - 1 - p.t : p.t;
                if (p.reverse != a.rev || u < a.u1 || u >= b.u0) {
                    good = false;
                    break;
                }
                before.push_back(p);
                matches += q[p.q] == (a.rev ? rc : t)[u];
            }
        if (!good || before.empty() || matches > 0.80 * before.size())
            continue;
        // Refinement assumes an already established homologous corridor. Sparse
        // anchor-to-anchor occupancy can instead be a structural/nonhomology gap;
        // do not turn it into a new global nucleotide alignment here.
        if (5LL * before.size() < 4LL * std::max(nq, nt)) {
            ++counts["sparse_corridor_rejected"];
            continue;
        }
        for (int u = a.u1; u < b.u0; ++u) {
            int y = a.rev ? int(t.size()) - 1 - u : u;
            if (tm[y] >= 0) {
                int x = old[tm[y]].q;
                if (x < a.q1 || x >= b.q0)
                    good = false;
            }
        }
        if (!good) {
            ++counts["external_conflict"];
            continue;
        }
        long long cost = 1LL * (nq + 1) * (2 * (cfg.band + std::abs(nq - nt)) + 1);
        if (cells + cost > cfg.cells) {
            ++counts["budget_rejected"];
            continue;
        }
        cells += cost;
        ++counts["windows"];
        Window job{a, b, std::move(before), {}, {}, cost};
        if (cfg.mode != 0) {
            for (auto p : job.before)
                if (protect[p.q])
                    job.required.emplace_back(p.q - a.q1,
                                              (a.rev ? int(t.size()) - 1 - p.t : p.t) - a.u1);
            if (!job.required.empty())
                ++counts["constrained_windows"];
        }
        windows.push_back(std::move(job));
    }
    auto compute = [&](std::size_t index) {
        auto& job = windows[index];
        const auto a = job.a, b = job.b;
        auto qs = q.substr(a.q1, b.q0 - a.q1), ts = (a.rev ? rc : t).substr(a.u1, b.u0 - a.u1);
        if (cfg.mode == 0) {
            competitive::Config ac;
            ac.band = cfg.band;
            auto r = competitive::align(qs, ts, ac);
            if (!r.completed)
                return;
            int x = 0, y = 0;
            for (char op : r.ops) {
                if (op == '=' || op == 'X')
                    job.aligned.emplace_back(x++, y++);
                else if (op == 'I')
                    ++x;
                else
                    ++y;
            }
        } else
            job.aligned = posterior(qs, ts, cfg, job.required);
        job.completed = true;
    };
    // Bound simultaneous probability matrices to 32 MiB (or one unavoidable
    // larger window). Results, counts and transactions remain in serial order.
    long long largest = 1;
    for (const auto& job : windows)
        largest = std::max(largest, job.cost);
    const auto workers =
        std::min<std::size_t>({std::size_t(cfg.threads), windows.size(),
                               std::size_t(std::max(1LL, 33554432 / (66 * largest)))});
    if (workers < 2 || cells < 65536) {
        for (std::size_t i = 0; i < windows.size(); ++i)
            compute(i);
    } else {
        std::atomic<std::size_t> index{0};
        std::exception_ptr failure;
        std::mutex mutex;
        auto worker = [&] {
            for (;;) {
                auto i = index.fetch_add(1);
                if (i >= windows.size())
                    return;
                try {
                    compute(i);
                } catch (...) {
                    std::lock_guard<std::mutex> lock(mutex);
                    if (!failure)
                        failure = std::current_exception();
                }
            }
        };
        std::vector<std::thread> pool;
        try {
            for (std::size_t i = 1; i < workers; ++i)
                pool.emplace_back(worker);
        } catch (...) {
            for (auto& t : pool)
                t.join();
            throw;
        }
        worker();
        for (auto& t : pool)
            t.join();
        if (failure)
            std::rethrow_exception(failure);
    }
    std::vector<int> workq(q.size(), -1);
    std::vector<bool> work_reverse(q.size());
    for (auto p : old) {
        workq[p.q] = p.t;
        work_reverse[p.q] = p.reverse;
    }
    for (const auto& job : windows) {
        if (!job.completed)
            continue;
        const auto a = job.a;
        const auto& before = job.before;
        bool good = true;
        std::vector<Point> next;
        next.reserve(job.aligned.size());
        for (auto [x, u] : job.aligned) {
            int y = a.u1 + u;
            next.push_back({a.q1 + x, a.rev ? int(t.size()) - 1 - y : y, a.rev});
        }
        for (auto p : before)
            if (protect[p.q] && !std::binary_search(next.begin(), next.end(), p)) {
                good = false;
                break;
            }
        if (!good) {
            ++counts["coding_rejected"];
            continue;
        }
        if (before == next)
            continue;
        for (auto p : before) {
            workq[p.q] = -1;
            if (!std::binary_search(next.begin(), next.end(), p))
                ++counts["removed_pairs"];
        }
        for (auto p : next) {
            if (workq[p.q] >= 0)
                throw std::logic_error("Coordinate refinement query conflict");
            workq[p.q] = p.t;
            work_reverse[p.q] = p.reverse;
            if (!std::binary_search(before.begin(), before.end(), p))
                ++counts["added_pairs"];
        }
        ++counts["accepted"];
    }
    std::vector<bool> used_t(t.size());
    out.pairs.reserve(old.size());
    for (int x = 0; x < int(q.size()); ++x)
        if (workq[x] >= 0) {
            int y = workq[x];
            if (y >= int(t.size()) || used_t[y])
                throw std::logic_error("Coordinate refinement capacity conflict");
            used_t[y] = true;
            out.pairs.push_back({x, y, work_reverse[x]});
        }
    counts["cells"] = cells;
    return out;
}
}  // namespace coordinate_refine
