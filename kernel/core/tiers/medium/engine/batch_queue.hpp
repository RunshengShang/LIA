// Included inside assembly_batch on Linux. Workers never share a mutable
// alignment cache. Only counters and per-job timings occupy shared memory.
struct Record {
    std::streamoff offset, bytes;
    std::string name;
    size_t sampled = 0, clear = 0;
    double searchable() const {
        // Retain a length-dependent I/O and normalization cost even for an
        // entirely softmasked chromosome.
        return bytes * (0.25 + 0.75 * double(clear + 1) / (sampled + 1));
    }
};
inline std::vector<Record> roster(const fs::path& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in)
        throw std::runtime_error("Cannot open " + path.string());
    std::unordered_set<std::string> names;
    std::vector<Record> records;
    std::string line;
    std::streamoff offset = 0;
    while (std::getline(in, line)) {
        auto next = offset + std::streamoff(line.size()) + 1;
        if (!offset && line.compare(0, 3, "\xef\xbb\xbf") == 0)
            line.erase(0, 3);
        if (!line.empty() && line.front() == '>') {
            std::istringstream header(line.substr(1));
            std::string id;
            if (!(header >> id) || !names.insert(id).second)
                throw std::runtime_error("Invalid FASTA identifier in " + path.string());
            if (!records.empty())
                records.back().bytes = offset - records.back().offset;
            records.push_back({offset, 0, id});
        } else if (records.empty()) {
            if (std::any_of(line.begin(), line.end(), [](char c) { return !whitespace(c); }))
                throw std::runtime_error("Missing FASTA header in " + path.string());
        } else {
            // Use the same sampling rate for wrapped and unwrapped FASTA.
            for (size_t k = size_t((-offset) & 127); k < line.size(); k += 128) {
                char c = line[k];
                ++records.back().sampled;
                records.back().clear += c == 'A' || c == 'C' || c == 'G' || c == 'T';
            }
        }
        offset = next;
    }
    if (in.bad() || records.empty())
        throw std::runtime_error("Unreadable or empty FASTA: " + path.string());
    records.back().bytes = fs::file_size(path) - records.back().offset;
    return records;
}
inline Axis load_axis(const fs::path& path, const Record& r) {
    std::optional<Axis> axis;
    read_records(
        path,
        [&](const auto& name, std::string dna, bool) {
            if (name != r.name)
                throw std::runtime_error("FASTA changed while reading");
            axis.emplace(name, std::move(dna));
        },
        r.offset, r.bytes);
    return std::move(axis.value());
}
#include <engine/target_queue.hpp>
#include <engine/axis_tiles.hpp>
#include <engine/working_tiles.hpp>
struct SharedQueue {
    ActiveTiles active;
    std::atomic<size_t> next{0};
    std::atomic<int> spare{0};
    std::atomic<bool> failed{false};
};
static_assert(std::atomic<size_t>::is_always_lock_free && std::atomic<int>::is_always_lock_free &&
              std::atomic<bool>::is_always_lock_free);
inline void parallel_batch(const fs::path& qpath, const fs::path& tpath, const fs::path& stage,
                           unsigned threads, unsigned pair_limit) {
    auto start = Clock::now();
    auto qs = roster(qpath), ts = roster(tpath);
    if (qs.size() > SIZE_MAX / ts.size())
        throw std::length_error("Too many pairs");
    size_t count = qs.size() * ts.size();
    if (count > (SIZE_MAX - sizeof(SharedQueue)) / (2 * sizeof(double)))
        throw std::length_error("Job table overflow");
    size_t bytes = sizeof(SharedQueue) + 2 * count * sizeof(double);
#ifdef _WIN32
    auto storage = std::make_unique<unsigned char[]>(bytes);
    void* mem = storage.get();
#else
    void* mem = mmap(nullptr, bytes, PROT_READ | PROT_WRITE, MAP_SHARED | MAP_ANONYMOUS, -1, 0);
    if (mem == MAP_FAILED)
        throw std::runtime_error("Cannot allocate batch queue");
    struct Release {
        void* p;
        size_t n;
        ~Release() {
            munmap(p, n);
        }
    } release{mem, bytes};
#endif
    auto& queue = *new (mem) SharedQueue;
    auto times = reinterpret_cast<double*>(&queue + 1);
    std::vector<size_t> order(count);
    std::iota(order.begin(), order.end(), size_t(0));
    std::vector<double> cost(count);
    for (size_t i = 0; i < count; ++i) {
        auto a = qs[i / ts.size()].searchable(), b = ts[i % ts.size()].searchable();
        // Both axes must be scanned, while refinement work needs evidence on
        // their shared span. A long common target should not make every
        // short query appear as expensive as another complete chromosome.
        auto overlap = std::min(a, b);
        cost[i] = a + b + overlap * std::log2(2. + overlap);
    }
    std::stable_sort(order.begin(), order.end(),
                     [&](size_t a, size_t b) { return cost[a] > cost[b]; });
    auto filename = [&](size_t i) {
        return "q" + std::to_string(i / ts.size() + 1) + "_t" + std::to_string(i % ts.size() + 1) +
               lia_compact::suffix();
    };
    unsigned workers = std::min<size_t>(threads, count);
    size_t heavy = order.front();
    if (count > 1 && std::max(qs[heavy / ts.size()].bytes, ts[heavy % ts.size()].bytes) > 4000000) {
        double outer_parallelism = std::accumulate(cost.begin(), cost.end(), 0.) / cost[heavy];
        // Smoothly split the core budget between pair and window concurrency.
        // Similar jobs retain all outer workers. For a heavy tail the largest
        // chromosome gets window workers immediately, with fewer live axes.
        workers = std::min(workers, unsigned(std::ceil(std::sqrt(threads * outer_parallelism))));
    }

    bool tiled = ts.size() > 1 && qs.size() > 1 && count / workers >= 4 &&
                 std::max(qs[heavy / ts.size()].bytes, ts[heavy % ts.size()].bytes) > 4000000;
    if (tiled)
        workers = chromosome_workers(workers, threads);
#ifdef _WIN32
    // The pair scheduler relies on process isolation for mutable search state.
    // On Windows the pair owns the entire thread budget for inner refinement.
    workers = 1;
#endif
    if (pair_limit)
        workers = std::min(workers, pair_limit);
    auto tiles = axis_tiles(order, cost, qs, ts.size(), workers, tiled);
    // Spare workers can take an unstarted pair from an already-issued tile.
    // An owner and a thief claim positions through the same process-shared atomic.
    size_t cursor_bytes = tiles.size() * sizeof(std::atomic<size_t>);
#ifdef _WIN32
    (void)cursor_bytes;
    auto cursor_storage = std::make_unique<std::atomic<size_t>[]>(tiles.size());
    auto cursor = cursor_storage.get();
#else
    void* ptr =
        mmap(nullptr, cursor_bytes, PROT_READ | PROT_WRITE, MAP_SHARED | MAP_ANONYMOUS, -1, 0);
    if (ptr == MAP_FAILED)
        throw std::runtime_error("Cannot allocate tile cursors");
    Release cursor_release{ptr, cursor_bytes};
    auto cursor = static_cast<std::atomic<size_t>*>(ptr);
#endif
    for (size_t k = 0; k < tiles.size(); ++k)
        new (cursor + k) std::atomic<size_t>(tiles[k].begin);
    queue.spare = threads - workers;
    // Prepare a common chromosome target once. Workers inherit the immutable
    // bases, mask, both orientations and sampled peptides by copy-on-write.
    std::optional<Axis> common_target;
    chr::TargetWordDemand seed_demand;
    if (ts.size() == 1 && (workers > 1 || qs.size() >= 16) && ts[0].bytes >= 4000000) {
        common_target.emplace(load_axis(tpath, ts[0]));
        auto& t = *common_target;
        if (t.input_size > 4000000 && !std::getenv("LIA_REFERENCE_SCAN")) {

            ns_make_tables(1);
            seed_demand.train(
                qs.size(), [&](size_t i) { return qs[i].bytes; },
                [&](size_t i, auto add) {
                    auto axis = load_axis(qpath, qs[i]);
                    axis.prepare_chromosome(true, false);
                    axis.runs->words(axis.dna, 4, [&](int, uint32_t k) { add(k); });
                    for (unsigned rev = 0; rev < 2; ++rev) {
                        chr::Translation frame(axis.dna, axis.dna,
                                               rev ? &*axis.reverse_runs : &*axis.runs, rev);
                        frame.sample([&](uint32_t h, int) { add(h); });
                    }
                });
            t.prepare_chromosome(true);
            ns_make_tables(1);
            lia_parallel::strands(threads, [&](bool rev) {
                if (qs.size() >= 16)
                    (rev ? *t.reverse_runs : *t.runs)
                        .prepare_postings(rev ? t.reverse : t.dna, &seed_demand);
                auto& words = t.target_samples[rev].emplace();
                chr::TargetCodons(rev ? t.reverse : t.dna, rev ? *t.reverse_runs : *t.runs)
                    .sample([&](uint32_t h, int y) {
                        if (!seed_demand.complete || seed_demand.has(h))
                            words.push_back({h, uint32_t(y)});
                    });
                if (qs.size() >= 16)
                    t.target_samples.directory[rev].prepare(words);
            });
        }
    }
    std::vector<double> prefix(order.size() + 1);
    for (size_t i = 0; i < order.size(); ++i)
        prefix[i + 1] = prefix[i] + cost[order[i]];
    auto worker = [&](unsigned worker_id) {
        lia_parallel::spare = &queue.spare;
        struct Reset {
            ~Reset() {
                lia_parallel::spare = nullptr;
            }
        } reset;
        size_t qid = SIZE_MAX, tid = SIZE_MAX;
        std::optional<Axis> q, t;
        QueryIndex index;
        while (!queue.failed.load()) {
            size_t next = queue.next.load(std::memory_order_relaxed);
            Portion helped{SIZE_MAX, 0, 0};
            if (tiled && next >= workers)
                helped = help_tile(queue.active, workers, tiles, cursor, prefix, next);
            bool steal = helped.tile != SIZE_MAX;
            size_t slot, claimed = 0, limit = 0;
            if (steal) {
                slot = helped.tile;
                size_t n = helped.end - helped.begin;
                claimed = cursor[slot].fetch_add(n, std::memory_order_relaxed);
                if (claimed >= tiles[slot].end)
                    continue;
                limit = std::min(claimed + n, tiles[slot].end);
                queue.active.stolen.fetch_add(limit - claimed);
                if (next < tiles.size())
                    queue.active.early_stolen.fetch_add(limit - claimed);
            } else {
                slot = queue.next.fetch_add(1);
                if (slot >= tiles.size())
                    break;
                limit = tiles[slot].end;
                queue.active.slots[worker_id].store(slot, std::memory_order_relaxed);
            }
            while (!queue.failed.load()) {
                size_t pos =
                    steal ? claimed++ : cursor[slot].fetch_add(1, std::memory_order_relaxed);
                if (pos >= limit)
                    break;
                size_t i = order[pos], qi = i / ts.size(), ti = i % ts.size();
                auto tick = Clock::now();
                times[count + i] = std::chrono::duration<double>(tick - start).count();
                if (qi != qid) {
                    ++queue.active.query_loads;
                    index.nucleotide.reset();
                    index.peptide.reset();
                    q.reset();
                    q.emplace(load_axis(qpath, qs[qi]));
                    qid = qi;
                }
                if (!common_target && ti != tid) {
                    ++queue.active.target_loads;
                    t.reset();
                    t.emplace(load_axis(tpath, ts[ti]));
                    tid = ti;
                }
                lia_compact::PairFile out(stage / filename(i));
                bool next_local = pos + 1 < limit;
                bool same_t = next_local && order[pos + 1] % ts.size() == ti;
                bool same_q = next_local && order[pos + 1] / ts.size() == qi;
                align_one(*q, common_target ? *common_target : *t, index, out.output(), same_t,
                          ts.size() == 1 || (tiled && !same_q), threads);
                out.close();
                times[i] = std::chrono::duration<double>(Clock::now() - tick).count();
            }
            if (!steal)
                queue.active.slots[worker_id].store(SIZE_MAX, std::memory_order_relaxed);
        }
        queue.spare.fetch_add(1);
    };
#ifdef _WIN32
    worker(0);
#else
    std::vector<pid_t> children;
    for (unsigned k = 1; k < workers; ++k) {
        pid_t pid = fork();
        if (pid < 0) {
            queue.failed = true;
            break;
        }
        if (pid == 0) {
            try {
                worker(k);
                _exit(0);
            } catch (const std::exception& e) {
                queue.failed = true;
                std::cerr << e.what() << '\n';
                _exit(1);
            }
        }
        children.push_back(pid);
    }
    std::exception_ptr error;
    try {
        worker(0);
    } catch (...) {
        queue.failed = true;
        error = std::current_exception();
    }
    for (pid_t child : children) {
        int status = 0;
        pid_t got;
        do {
            got = waitpid(child, &status, 0);
        } while (got < 0 && errno == EINTR);
        if (got != child || !WIFEXITED(status) || WEXITSTATUS(status))
            queue.failed = true;
    }
    if (error)
        std::rethrow_exception(error);
#endif
    if (queue.failed)
        throw std::runtime_error("Batch worker failed");
    std::ofstream manifest(stage / "pairs.tsv");
    manifest.exceptions(std::ios::badbit | std::ios::failbit);
    manifest << ((lia_compact::enabled || lia_compact::biological_json)
                     ? "query\ttarget\toutput\n"
                     : "query\ttarget\toutput\tpair_seconds\n")
             << std::setprecision(12);
    if (lia_compact::enabled || lia_compact::biological_json) {
        for (size_t i = 0; i < count; ++i)
            manifest << qs[i / ts.size()].name << '\t' << ts[i % ts.size()].name << '\t'
                     << filename(i) << '\n';
        manifest.close();
        return;
    }
    for (size_t i = 0; i < count; ++i)
        manifest << qs[i / ts.size()].name << '\t' << ts[i % ts.size()].name << '\t' << filename(i)
                 << '\t' << times[i] << '\n';
    manifest.close();
    std::ofstream schedule(stage / "schedule.tsv");
    schedule.exceptions(std::ios::badbit | std::ios::failbit);
    schedule << "query\ttarget\tpriority\tstart_s\tfinish_s\n" << std::setprecision(12);
    size_t rank = 0;
    for (const auto& tile : tiles)
        for (size_t pos = tile.begin; pos < tile.end; ++pos) {
            size_t i = order[pos];
            schedule << qs[i / ts.size()].name << '\t' << ts[i % ts.size()].name << '\t' << ++rank
                     << '\t' << times[count + i] << '\t' << times[count + i] + times[i] << '\n';
        }
    schedule.close();
    std::ofstream summary(stage / "batch.json");
    summary.exceptions(std::ios::badbit | std::ios::failbit);
    summary << "{\"threads\":" << threads << ",\"workers\":" << workers
            << ",\"tiles\":" << tiles.size()
            << ",\"query_loads\":" << queue.active.query_loads.load()
            << ",\"target_loads\":" << queue.active.target_loads.load()
            << ",\"stolen_pairs\":" << queue.active.stolen.load()
            << ",\"early_stolen_pairs\":" << queue.active.early_stolen.load()
            << ",\"query_records\":" << qs.size() << ",\"target_records\":" << ts.size()
            << ",\"pairs\":" << count
            << ",\"total_seconds\":" << std::chrono::duration<double>(Clock::now() - start).count()
            << "}\n";
    summary.close();
}
