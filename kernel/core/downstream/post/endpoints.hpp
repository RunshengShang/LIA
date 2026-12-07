#pragma once
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <cstddef>
#include <numeric>
#include <vector>

namespace endpoint {
using I = int64_t;
struct Fragment {
    I x, y, xe, ye, bp, id;
    size_t begin, end;
    int next = -1;
};
struct Path {
    int head, tail;
    I bp;
};
// Paths are in increasing first-axis start order. Score a bounded set
// of predecessors, then peel disjoint paths from highest score down.
inline std::vector<Path> connect(std::vector<Fragment>& f, I paired, I chromosomeSize) {
    const bool dense = paired * 20 >= chromosomeSize;
    std::vector<Path> paths;
    for (int i = 0; i < int(f.size()); ++i) {
        if (!dense && i && f[i].id == f[i - 1].id) {
            f[i - 1].next = i;
            paths.back().tail = i;
            paths.back().bp += f[i].bp;
        } else
            paths.push_back({i, i, f[i].bp});
    }
    // Isolated matches on an otherwise unsupported chromosome provide
    // too little background to infer new structural links.
    if (paired * 1000 < chromosomeSize)
        return paths;
    for (int pass = 0; pass < 4; ++pass) {
        std::vector<I> score(paths.size());
        std::vector<int> prev(paths.size(), -1), order(paths.size());
        // Index by end so nested paths cannot hide a long predecessor.
        std::iota(order.begin(), order.end(), 0);
        auto end = [&](int j) { return f[paths[j].tail].xe; };
        std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return end(a) < end(b); });
        size_t ready = 0;
        std::vector<int> longEnds;
        for (int i = 0; i < int(paths.size()); ++i) {
            auto& b = f[paths[i].head];
            while (ready < order.size() && end(order[ready]) <= b.x) {
                if (paths[order[ready]].bp >= 10000)
                    longEnds.push_back(order[ready]);
                ++ready;
            }
            score[i] = paths[i].bp;
            auto consider = [&](int j) {
                auto& a = f[paths[j].tail];
                I dx = b.x - a.xe, dy = b.y - a.ye;
                if (dx > 5000000)
                    return false;
                if (dy < 0 || dy > 5000000)
                    return true;
                I cost = std::max(dx, dy) / 256 + std::abs(dx - dy) / 64;
                if (!dense && cost >= std::min(paths[j].bp, paths[i].bp))
                    return true;
                I value = score[j] + paths[i].bp - cost;
                if (value > score[i]) {
                    score[i] = value;
                    prev[i] = j;
                }
                return true;
            };
            for (size_t k = ready; k && ready - k < 256;)
                if (!consider(order[--k]))
                    break;
            // Dense nests of short fragments can exhaust the local window.
            if (ready > 256)
                for (size_t k = longEnds.size(); k && longEnds.size() - k < 64;)
                    if (!consider(longEnds[--k]))
                        break;
        }
        std::stable_sort(order.begin(), order.end(),
                         [&](int a, int b) { return score[a] > score[b]; });
        std::vector<bool> taken(paths.size());
        std::vector<Path> merged;
        for (int i : order) {
            if (taken[i])
                continue;
            auto path = paths[i];
            taken[i] = true;
            // A stronger path may already own the original prefix.
            // Trim any residual prefix whose support cannot pay its gaps.
            int first = i;
            for (int j = prev[i]; j >= 0 && !taken[j]; j = prev[j])
                if (score[j] - paths[j].bp < score[first] - paths[first].bp)
                    first = j;
            for (int j = i; j != first;) {
                j = prev[j];
                taken[j] = true;
                f[paths[j].tail].next = path.head;
                path.head = paths[j].head;
                path.bp += paths[j].bp;
            }
            merged.push_back(path);
        }
        if (merged.size() == paths.size())
            break;
        std::sort(merged.begin(), merged.end(), [](Path a, Path b) { return a.head < b.head; });
        paths.swap(merged);
    }
    return paths;
}

inline bool split(I dx, I dy) {
    return std::max(dx, dy) > 1000 || std::abs(dx - dy) > 400;
}

}  // namespace endpoint
