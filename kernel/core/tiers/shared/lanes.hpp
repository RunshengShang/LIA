// Fixed-width reference lanes reserve their ordinary pair workers up front.
// Finished workers publish permits immediately for active pairs in either lane.
struct PairBudget {
    std::atomic<int> free;
    std::atomic<unsigned> waiting{0};
    std::atomic<bool> failed{false};
    size_t low = 0, high;
    std::atomic_flag lock = ATOMIC_FLAG_INIT;
    unsigned total;
    explicit PairBudget(unsigned threads, size_t n) : free(threads), high(n), total(threads) {
    }
};
inline PairBudget* pair_budget = nullptr;
#ifdef _WIN32
template <class Run>
void target_lanes(const std::vector<Record>& fixed, unsigned threads, Run run) {
    PairBudget budget(threads, fixed.size());
    struct Reset {
        ~Reset() {
            pair_budget = nullptr;
            lia_parallel::waiting = nullptr;
        }
    } reset;
    pair_budget = &budget;
    lia_parallel::waiting = &budget.waiting;
    for (size_t i = 0; i < fixed.size(); ++i) {
        budget.free = 0;
        run(i, threads);
    }
}
#else
// A process can be killed while owning permits. Detect a dead peer while waiting.
inline pid_t lane_child = -1, lane_parent = -1;
inline void check_lane_peer() {
    if (lane_child > 0) {
        siginfo_t info{};
        if (!waitid(P_PID, lane_child, &info, WEXITED | WNOHANG | WNOWAIT) && info.si_pid &&
            (info.si_code != CLD_EXITED || info.si_status != 0))
            pair_budget->failed = true;
    } else if (lane_parent > 0 && getppid() != lane_parent)
        pair_budget->failed = true;
}
inline void reserve_lane(unsigned width) {
    ++pair_budget->waiting;
    for (;;) {
        if (pair_budget->failed) {
            --pair_budget->waiting;
            throw std::runtime_error("Reference worker failed");
        }
        int free = pair_budget->free.load();
        if (free >= int(width) && pair_budget->free.compare_exchange_weak(free, free - int(width)))
            break;
        check_lane_peer();
        std::this_thread::sleep_for(std::chrono::microseconds(200));
    }
    --pair_budget->waiting;
}
template <class Run>
void target_lanes(const std::vector<Record>& fixed, unsigned threads, Run run) {
    const bool dual = fixed.size() >= 2 && threads >= 4 && option("LIA_TARGET_LANES", true);
    void* storage = mmap(nullptr, sizeof(PairBudget), PROT_READ | PROT_WRITE,
                         MAP_SHARED | MAP_ANONYMOUS, -1, 0);
    if (storage == MAP_FAILED)
        throw std::runtime_error("Cannot allocate reference queue");
    struct Reset {
        void* p;
        ~Reset() {
            pair_budget = nullptr;
            lia_parallel::waiting = nullptr;
            munmap(p, sizeof(PairBudget));
        }
    } reset{storage};
    pair_budget = new (storage) PairBudget(threads, fixed.size());
    lia_parallel::waiting = &pair_budget->waiting;
    std::vector<size_t> order(fixed.size());
    std::iota(order.begin(), order.end(), size_t{0});
    if (dual)
        std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
            return fixed[a].searchable() > fixed[b].searchable();
        });
    if (dual && option("LIA_LEARN_ORDER", true))
        if (const char* dir = std::getenv("LIA_HISTORY_IN")) {
            std::vector<uint64_t> costs(fixed.size());
            for (size_t j = 0; j < fixed.size(); ++j)
                costs[j] = ReferenceProfile::reference_cost(dir, j, fixed[j], threads / 2);
            if (std::all_of(costs.begin(), costs.end(), [](uint64_t v) { return v != 0; }))
                std::stable_sort(order.begin(), order.end(),
                                 [&](size_t a, size_t b) { return costs[a] > costs[b]; });
        }
    auto lane = [&](bool small, unsigned width) {
        try {
            for (;;) {
                while (pair_budget->lock.test_and_set(std::memory_order_acquire)) {
                    check_lane_peer();
                    if (pair_budget->failed)
                        throw std::runtime_error("Reference queue failed");
                    std::this_thread::yield();
                }
                size_t slot = SIZE_MAX;
                if (pair_budget->low < pair_budget->high)
                    slot = small ? --pair_budget->high : pair_budget->low++;
                pair_budget->lock.clear(std::memory_order_release);
                if (slot == SIZE_MAX)
                    break;
                reserve_lane(width);
                run(order[slot], width);
            }
        } catch (...) {
            pair_budget->failed = true;
            throw;
        }
    };
    if (!dual) {
        lane(false, threads);
        return;
    }
    const auto parent = getpid();
    auto child = fork();
    if (child < 0)
        throw std::runtime_error("Cannot fork reference lane");
    if (!child) {
        lane_parent = parent;
        try {
            lane(true, threads / 2);
            _exit(0);
        } catch (const std::exception& e) {
            std::cerr << e.what() << '\n';
            _exit(1);
        }
    }
    lane_child = child;
    std::exception_ptr error;
    try {
        lane(false, threads - threads / 2);
    } catch (...) {
        error = std::current_exception();
    }
    int status = 0;
    pid_t done;
    do {
        done = waitpid(child, &status, 0);
    } while (done < 0 && errno == EINTR);
    lane_child = -1;
    if (error)
        std::rethrow_exception(error);
    if (done != child || !WIFEXITED(status) || WEXITSTATUS(status))
        throw std::runtime_error("Reference lane failed");
}

#endif
