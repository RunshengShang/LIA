#pragma once
namespace domain_refine {
struct AnchoredWindow {
    int x, y, step, m, n, count, ident, rank;
};
inline bool reconcile_window(const AnchoredWindow& win, Ledger& map) {
    const int m = win.m, n = win.n, w = n + 1, step = win.step;
    std::string a = map.q.substr(win.x, m), b;
    b.reserve(n);
    for (int j = 0; j < n; ++j) {
        char c = map.t[win.y + step * j];
        b += step < 0 ? competitive::complement(c) : c;
    }
    if (a.find_first_not_of("ACGT") != std::string::npos ||
        b.find_first_not_of("ACGT") != std::string::npos)
        return false;
    std::vector<int> prev(w), cur(w), vert(w, -99999);
    std::vector<unsigned char> trace((m + 1) * w);
    // A gap opening costs three matching bases. Substitutions inside the
    // already bracketed segment are less costly than reopening two gaps.
    for (int j = 1; j < w; ++j)
        prev[j] = -10 - j;
    for (int i = 1; i <= m; ++i) {
        cur[0] = -10 - i;
        int hor = -99999;
        for (int j = 1; j <= n; ++j) {
            int diag = prev[j - 1] + (a[i - 1] == b[j - 1] ? 4 : -2);
            bool ev = vert[j] - 1 > prev[j] - 11, eh = hor - 1 > cur[j - 1] - 11;
            vert[j] = std::max(vert[j] - 1, prev[j] - 11);
            hor = std::max(hor - 1, cur[j - 1] - 11);
            int best = std::max({diag, vert[j], hor});
            cur[j] = best;
            trace[i * w + j] = (best == diag      ? 1
                                : best == vert[j] ? 2
                                                  : 3) |
                               (ev ? 4 : 0) | (eh ? 8 : 0);
        }
        prev.swap(cur);
    }
    int i = m, j = n, state = 0, ident = 0, new_matches = 0, retained = 0;
    std::vector<Point> ps;
    while (i && j) {
        unsigned mark = trace[i * w + j];
        if (!state)
            state = mark & 3;
        if (state == 2) {
            --i;
            state = (mark & 4) ? 2 : 0;
        } else if (state == 3) {
            --j;
            state = (mark & 8) ? 3 : 0;
        } else {
            --i;
            --j;
            state = 0;
            Point p{win.x + i, win.y + step * j, step < 0};
            bool match = a[i] == b[j], same = map.agrees(p);
            retained += same;
            new_matches += match && !same;
            ident += match;
            ps.push_back(p);
        }
    }
    int gain = int(ps.size()) - win.count;
    if (gain <= 0 || ident < win.ident || new_matches < 2 ||
        2 * new_matches + 1 < int(ps.size()) - retained || 2 * ident < int(ps.size()))
        return false;
    for (int x = win.x; x < win.x + m; ++x)
        if (map.terminal[x] && map.to[x] >= 0 &&
            std::none_of(ps.begin(), ps.end(), [&](Point p) { return p.q == x && map.agrees(p); }))
            return false;
    for (int x = win.x; x < win.x + m; ++x)
        if (map.to[x] >= 0) {
            map.from[map.to[x]] = -1;
            map.to[x] = -1;
        }
    for (auto p : ps) {
        map.to[p.q] = p.t;
        map.from[p.t] = p.q;
        map.rev[p.q] = p.reverse;
    }
    return true;
}
inline int reconcile_anchored_intervals(Ledger& map, bool outer = false) {
    const int nq = map.to.size();
    int previous = -1;
    std::vector<AnchoredWindow> windows;
    for (int x = 0; x < nq;) {
        int t = map.to[x];
        if (t < 0) {
            ++x;
            continue;
        }
        int step = map.rev[x] ? -1 : 1, end = x + 1, matched = map.same({x, t, step < 0});
        unsigned letters = 0;
        while (end < nq && map.rev[end] == (step < 0) && map.to[end] >= 0 &&
               map.to[end] == t + step * (end - x)) {
            if (map.same({end, map.to[end], step < 0})) {
                ++matched;
                int base = competitive::base(map.q[end]);
                if (base >= 0)
                    letters |= 1u << base;
            }
            ++end;
        }
        if (end - x >= (outer ? 27 : 12) &&
            (outer ? 4 * matched >= 3 * (end - x) : 3 * matched >= 2 * (end - x)) &&
            __builtin_popcount(letters) >= 3) {
            if (previous >= 0 && map.rev[previous] == (step < 0)) {
                int lo = previous + 1, y = map.to[previous] + step, m = x - lo, n = (t - y) * step;
                if (m > 0 && n > 0 && std::max(m, n) <= (outer ? 480 : 220) &&
                    std::abs(m - n) <= (outer ? 260 : 90)) {
                    bool valid = true;
                    int count = 0, ident = 0;
                    for (int u = lo; u < x; ++u) {
                        int v = map.to[u];
                        if (v < 0)
                            continue;
                        int j = (v - y) * step;
                        if (j < 0 || j >= n || map.rev[u] != (step < 0)) {
                            valid = false;
                            break;
                        }
                        ++count;
                        ident += map.same({u, v, step < 0});
                    }
                    int room = std::min(m, n) - count;
                    // A wider window must contain existing sequence evidence in its
                    // interior. Flank identity by itself cannot support a structural gap.
                    if (valid && room > 0 && (!outer || (ident >= 7 && count >= 12))) {
                        for (int j = 0; j < n; ++j) {
                            int u = map.from[y + step * j];
                            if (u >= 0 && (u < lo || u >= x)) {
                                valid = false;
                                break;
                            }
                        }
                        if (valid)
                            windows.push_back(
                                {lo, y, step, m, n, count, ident,
                                 1000 * room / (std::max(m, n) + 5) + std::min(30, ident)});
                    }
                }
            }
            previous = end - 1;
        }
        x = end;
    }
    std::stable_sort(windows.begin(), windows.end(),
                     [](const auto& a, const auto& b) { return a.rank > b.rank; });
    int budget = outer ? 400000 : 1200000, changed = 0;
    for (const auto& w : windows) {
        int cost = (w.m + 1) * (w.n + 1);
        if (cost > budget)
            continue;
        // Different query windows can overlap an as-yet-unpaired target
        // interval after a structural rearrangement. Recheck ownership.
        bool valid = true;
        for (int j = 0; j < w.n; ++j) {
            int u = map.from[w.y + w.step * j];
            if (u >= 0 && (u < w.x || u >= w.x + w.m)) {
                valid = false;
                break;
            }
        }
        if (valid) {
            budget -= cost;
            changed += reconcile_window(w, map);
        }
    }
    return changed;
}
}  // namespace domain_refine
