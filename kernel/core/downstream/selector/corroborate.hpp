// Evaluate an isolated short path against independent collinear runs within
// the same local rectangle. The caller supplies query-sorted, disjoint runs.
std::vector<bool> corroborated_runs(const std::vector<Block>& blocks, const std::vector<Run>& runs,
                                    std::int64_t independent_bp = 192) {
    constexpr int radius = 64000;
    std::vector<bool> supported(runs.size(), false);
    using Cell = std::tuple<int, int, int>;
    std::map<Cell, std::vector<size_t>> recent;
    for (size_t i = 0; i < runs.size(); ++i) {
        const auto& run = runs[i];
        const auto& first = blocks[run.begin];
        const auto& last = blocks[run.end - 1];
        if (run.paired >= independent_bp || run.seed)
            supported[i] = true;
        const int tile = first.t / radius;
        for (int t = std::max(0, tile - 1); t <= tile; ++t) {
            auto found = recent.find({first.target, first.reverse, t});
            if (found == recent.end())
                continue;
            auto& candidates = found->second;
            auto start = std::lower_bound(candidates.begin(), candidates.end(), first.q - radius,
                                          [&](size_t k, int q) {
                                              const auto& b = blocks[runs[k].end - 1];
                                              return b.q + b.length < q;
                                          });
            for (auto it = start; it != candidates.end(); ++it) {
                const auto k = *it;
                const auto& b = blocks[runs[k].end - 1];
                const int tgap = first.t - (b.t + b.length);
                if (tgap < 0 || tgap > radius || runs[k].paired + run.paired < independent_bp)
                    continue;
                supported[k] = supported[i] = true;
            }
        }
        recent[{last.target, last.reverse, (last.t + last.length) / radius}].push_back(i);
    }
    std::vector<bool> keep(runs.size(), true);
    size_t left = runs.size();
    for (size_t right = 0; right < runs.size(); ++right) {
        if (!supported[right])
            continue;
        if (left < right && right - left > 1) {
            const auto& a = blocks[runs[left].end - 1];
            const auto& b = blocks[runs[right].begin];
            const int tgap = b.t - (a.t + a.length);
            if (a.target == b.target && a.reverse == b.reverse && tgap >= 0 && tgap <= 4 * radius &&
                b.q - (a.q + a.length) <= 4 * radius) {
                int end = a.t + a.length;
                for (size_t k = left + 1; k < right; ++k) {
                    const auto& first = blocks[runs[k].begin];
                    const auto& last = blocks[runs[k].end - 1];
                    keep[k] = first.target == a.target && first.reverse == a.reverse &&
                              first.t >= end && last.t + last.length <= b.t;
                    if (keep[k])
                        end = last.t + last.length;
                }
            }
        }
        left = right;
    }
    return keep;
}
