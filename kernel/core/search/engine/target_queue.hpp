// Included in assembly_batch. Every batch keeps its original Cartesian ordinals.
struct TargetTile {
    size_t begin, end;
    double heaviest, total;
};

// Use the physical cores first. Allow up to 2 extra SMT siblings to
// host independent chromosome pairs, and lend the rest to window refinement.
inline unsigned chromosome_workers(unsigned workers, unsigned threads) {
#ifndef __linux__
    (void)threads;
    return workers;
#else
    cpu_set_t allowed;
    if (sched_getaffinity(0, sizeof(allowed), &allowed) != 0)
        return workers;
    std::unordered_set<std::string> cores;
    for (int cpu = 0; cpu < CPU_SETSIZE; ++cpu) {
        if (!CPU_ISSET(cpu, &allowed))
            continue;
        std::ifstream topology("/sys/devices/system/cpu/cpu" + std::to_string(cpu) +
                               "/topology/thread_siblings_list");
        std::string siblings;
        if (!std::getline(topology, siblings) || siblings.empty())
            return workers;
        cores.insert(siblings);
    }
    unsigned physical = std::min<unsigned>(threads, cores.size());
    unsigned extra = threads - physical;
    unsigned cap = physical + std::min<unsigned>((extra + 2) / 5, 2);
    if (const char* n = std::getenv("LIA_SCHED_OUTER")) {
        int requested = std::atoi(n);
        if (requested > 0)
            cap = std::min<unsigned>(threads, requested);
    }
    return std::min(workers, cap);
#endif
}

// Bound the serial work in a tile. Chromosome pairs start early, while many
// small scaffolds can share the same prepared target late in the run.
inline std::vector<TargetTile> target_tiles(std::vector<size_t>& order,
                                            const std::vector<double>& cost, size_t targets,
                                            unsigned workers, bool tiled) {
    std::vector<TargetTile> tiles;
    if (!tiled) {
        for (size_t i = 0; i < order.size(); ++i)
            tiles.push_back({i, i + 1, cost[order[i]], cost[order[i]]});
        return tiles;
    }
    std::vector<std::vector<size_t>> lanes(targets);
    for (size_t i : order)
        lanes[i % targets].push_back(i);
    double budget = std::accumulate(cost.begin(), cost.end(), 0.) / (8.0 * workers);
    size_t at = 0;
    for (const auto& lane : lanes) {
        size_t begin = at;
        double total = 0.;
        for (size_t i : lane) {
            if (at > begin && (total + cost[i] > budget || at - begin >= 16)) {
                tiles.push_back({begin, at, cost[order[begin]], total});
                begin = at;
                total = 0.;
            }
            order[at++] = i;
            total += cost[i];
        }
        if (at > begin)
            tiles.push_back({begin, at, cost[order[begin]], total});
    }
    std::stable_sort(tiles.begin(), tiles.end(), [](const auto& a, const auto& b) {
        if (a.heaviest != b.heaviest)
            return a.heaviest > b.heaviest;
        return a.total > b.total;
    });
    return tiles;
}
