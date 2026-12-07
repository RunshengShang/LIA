// Chromosome pairs reuse the query's nucleotide and peptide indices.
// Short scaffolds reuse the target's orientations and sampled peptides.
inline std::vector<TargetTile> axis_tiles(std::vector<size_t>& order,
                                          const std::vector<double>& cost,
                                          const std::vector<Record>& queries, size_t targets,
                                          unsigned workers, bool tiled) {
    if (!tiled)
        return target_tiles(order, cost, targets, workers, false);
    std::vector<std::vector<size_t>> long_queries(queries.size()), small_by_target(targets);
    size_t large_pairs = 0;
    for (size_t pair : order) {
        size_t q = pair / targets;
        if (queries[q].bytes > 4000000) {
            long_queries[q].push_back(pair);
            ++large_pairs;
        } else {
            small_by_target[pair % targets].push_back(pair);
        }
    }
    std::vector<TargetTile> tiles;
    size_t at = 0;
    auto append = [&](const auto& lane, size_t first, size_t end, size_t step) {
        size_t begin = at;
        double total = 0;
        for (size_t i = first; i < end; i += step) {
            order[at++] = lane[i];
            total += cost[lane[i]];
        }
        double heaviest = 0;
        for (size_t p = begin; p < at; ++p)
            heaviest = std::max(heaviest, cost[order[p]]);
        tiles.push_back({begin, at, heaviest, total});
    };
    // Keep several runnable tiles per worker. Stripe the heaviest targets
    // across tiles so that one chromosome does not hold the entire queue.
    size_t max_width = 24;
    if (const char* n = std::getenv("LIA_SCHED_WIDTH")) {
        int requested = std::atoi(n);
        if (requested > 0)
            max_width = std::min(requested, 64);
    }
    size_t width = std::clamp<size_t>(large_pairs / workers, 1, max_width);
    size_t lane_rank = 0;
    for (auto& lane : long_queries) {
        if (lane.empty())
            continue;
        size_t offset = lane_rank++ % lane.size();
        std::rotate(lane.begin(), lane.begin() + offset, lane.end());
        size_t stripes = (lane.size() + width - 1) / width;
        for (size_t first = 0; first < stripes; ++first)
            append(lane, first, lane.size(), stripes);
    }
    for (const auto& lane : small_by_target) {
        for (size_t first = 0; first < lane.size(); first += 12)
            append(lane, first, std::min(first + 12, lane.size()), 1);
    }
    std::stable_sort(tiles.begin(), tiles.end(), [](const auto& a, const auto& b) {
        return a.heaviest != b.heaviest ? a.heaviest > b.heaviest : a.total > b.total;
    });
    return tiles;
}
