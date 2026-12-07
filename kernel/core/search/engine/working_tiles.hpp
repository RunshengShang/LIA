struct ActiveTiles {
    std::atomic<size_t> slots[64];
    std::atomic<size_t> query_loads{0}, target_loads{0}, stolen{0}, early_stolen{0};
    ActiveTiles() {
        for (auto& s : slots)
            s.store(SIZE_MAX);
    }
};
struct Portion {
    size_t tile, begin, end;
};
// Look only at the at-most-64 active owners. A helper takes consecutive
// pairs to amortize rebuilding a query index. The unclaimed remainder stays
// with the owner. The threshold includes the first pair's index setup cost.
inline Portion help_tile(const ActiveTiles& active, unsigned workers,
                         const std::vector<TargetTile>& tiles, const std::atomic<size_t>* cursor,
                         const std::vector<double>& prefix, size_t next) {
    size_t best = SIZE_MAX, pos = 0;
    double best_cost = 0;
    for (unsigned k = 0; k < workers; ++k) {
        size_t i = active.slots[k].load(std::memory_order_relaxed);
        if (i >= tiles.size())
            continue;
        size_t p = cursor[i].load(std::memory_order_relaxed);
        if (p >= tiles[i].end)
            continue;
        double remaining = prefix[tiles[i].end] - prefix[p];
        if (next < tiles.size() &&
            (tiles[i].end - p < 3 ||
             remaining <= 2 * (tiles[next].total + prefix[p + 1] - prefix[p])))
            continue;
        if (remaining > best_cost) {
            best = i;
            best_cost = remaining;
            pos = p;
        }
    }
    if (best == SIZE_MAX)
        return {SIZE_MAX, 0, 0};
    size_t count = std::clamp<size_t>((tiles[best].end - pos) / 2, 1, 3);
    return {best, pos, pos + count};
}
