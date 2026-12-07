#pragma once
namespace domain_refine {
struct BilateralWindow {
    int x, y, m, n, step, rank;
};
inline int bilateral_trace(const BilateralWindow& win, Ledger& map) {
    int m = win.m, n = win.n, w = n + 1;
    std::vector<int> row(w), prev(w), vertical(w, -999999);
    std::vector<unsigned char> trace((m + 1) * w);
    std::string a = map.q.substr(win.x, m), b;
    for (int j = 0; j < n; ++j) {
        char c = map.t[win.y + win.step * j];
        b += win.step < 0 ? competitive::complement(c) : c;
    }
    if (a.find_first_not_of("ACGT") != a.npos || b.find_first_not_of("ACGT") != b.npos)
        return 0;
    for (int j = 1; j <= n; ++j)
        prev[j] = -9 - j;
    for (int i = 1; i <= m; ++i) {
        row[0] = -9 - i;
        int horiz = -999999;
        for (int j = 1; j <= n; ++j) {
            int x = win.x + i - 1, y = win.y + win.step * (j - 1);
            int value = a[i - 1] == b[j - 1] ? 4 : -2;
            int diag = prev[j - 1] + value + (map.to[x] == y);
            bool vext = vertical[j] - 1 > prev[j] - 10, hext = horiz - 1 > row[j - 1] - 10;
            vertical[j] = vext ? vertical[j] - 1 : prev[j] - 10;
            horiz = hext ? horiz - 1 : row[j - 1] - 10;
            row[j] = std::max({diag, vertical[j], horiz});
            trace[i * w + j] = (row[j] == diag          ? 1
                                : row[j] == vertical[j] ? 2
                                                        : 3) |
                               (vext ? 4 : 0) | (hext ? 8 : 0);
        }
        prev.swap(row);
    }
    int i = m, j = n, state = 0, ident = 0, old_ident = 0, old = 0, agreed = 0;
    std::vector<Point> path;
    while (i && j) {
        unsigned char flags = trace[i * w + j];
        if (!state)
            state = flags & 3;
        if (state == 2) {
            --i;
            state = flags & 4 ? 2 : 0;
            continue;
        }
        if (state == 3) {
            --j;
            state = flags & 8 ? 3 : 0;
            continue;
        }
        --i;
        --j;
        state = 0;
        Point p{win.x + i, win.y + win.step * j, win.step < 0};
        path.push_back(p);
        ident += map.same(p);
        agreed += map.agrees(p);
    }
    int aligned = path.size();
    for (int x = win.x; x < win.x + m; ++x)
        if (map.to[x] >= 0) {
            int offset = (map.to[x] - win.y) * win.step;
            if (offset < 0 || offset >= n || map.rev[x] != (win.step < 0))
                return 0;
            ++old;
            old_ident += map.same({x, map.to[x], map.rev[x]});
        }
    for (int j = 0; j < n; ++j) {
        int x = map.from[win.y + win.step * j];
        if (x >= 0 && (x < win.x || x >= win.x + m))
            return 0;
    }
    if (aligned <= old || ident < old_ident || (aligned >= 6 && 5 * ident < 2 * aligned))
        return 0;
    if (aligned > 18 && agreed < 4 && 2 * ident < aligned)
        return 0;
    // Split at unchanged protected pairs; every transaction remains capacity-one.
    int gain = 0;
    std::vector<Point> section;
    for (auto p : path) {
        if (map.agrees(p) && map.terminal[p.q]) {
            gain += map.add(section);
            section.clear();
        } else
            section.push_back(p);
    }
    return gain + map.add(section);
}

inline int bilateral_repair(Ledger& map) {
    std::vector<BilateralWindow> windows;
    int last = -1;
    for (int x = 0; x < int(map.q.size());) {
        int y = map.to[x];
        if (y < 0) {
            ++x;
            continue;
        }
        int step = map.rev[x] ? -1 : 1, end = x, ident = 0;
        unsigned letters = 0;
        while (end < int(map.q.size()) && map.to[end] >= 0 && map.to[end] == y + step * (end - x) &&
               map.rev[end] == (step < 0)) {
            if (map.same({end, map.to[end], step < 0})) {
                int b = competitive::base(map.q[end]);
                if (b >= 0) {
                    ++ident;
                    letters |= 1u << b;
                }
            }
            ++end;
        }
        if (end - x >= 9 && ident * 3 >= 2 * (end - x) && __builtin_popcount(letters) >= 3) {
            if (last >= 0 && map.rev[last] == (step < 0)) {
                int m = x - last - 1, n = (y - map.to[last]) * step - 1;
                if (m > 0 && n > 0 && std::max(m, n) <= 300 &&
                    std::max(m, n) <= 4 * std::min(m, n) + 18) {
                    int old = 0;
                    for (int u = last + 1; u < x; ++u)
                        old += map.to[u] >= 0;
                    int room = std::min(m, n) - old;
                    if (room > 0)
                        windows.push_back(
                            {last + 1, map.to[last] + step, m, n, step,
                             400 * room / (std::max(m, n) + 6) + std::min(24, ident)});
                }
            }
            last = end - 1;
        }
        x = end;
    }
    std::stable_sort(windows.begin(), windows.end(),
                     [](auto a, auto b) { return a.rank > b.rank; });
    int budget = 540000, gain = 0;
    for (const auto& w : windows) {
        int cost = w.m * w.n;
        if (cost > budget)
            continue;
        budget -= cost;
        gain += bilateral_trace(w, map);
    }
    return gain;
}
}  // namespace domain_refine
