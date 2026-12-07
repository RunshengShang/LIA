// Learn a partner's wall time per million searchable target bases. Unseen
// records use the median measured rate in their size class, then the overall
// rate. The first reference retains the usual length ordering.
class DispatchHistory {
    using Cell = std::atomic<uint64_t>;
    Cell* cells = nullptr;
    size_t n;
    static unsigned bucket(double length) {
        unsigned k = 0;
        while (length >= 2 && k < 31) {
            length *= 0.5;
            ++k;
        }
        return k;
    }

  public:
    DispatchHistory(size_t count, bool enabled) : n(count) {
        if (!enabled || !n)
            return;
        if (n > SIZE_MAX / sizeof(Cell))
            throw std::length_error("Partner count");
#ifdef _WIN32
        cells = new Cell[n];
        for (size_t i = 0; i < n; ++i)
            cells[i].store(0, std::memory_order_relaxed);
#else
        void* mem = mmap(nullptr, n * sizeof(Cell), PROT_READ | PROT_WRITE,
                         MAP_SHARED | MAP_ANONYMOUS, -1, 0);
        if (mem == MAP_FAILED)
            throw std::runtime_error("Cannot allocate dispatch history");
        cells = static_cast<Cell*>(mem);
        for (size_t i = 0; i < n; ++i)
            new (cells + i) Cell(0);
#endif
    }
    DispatchHistory(const DispatchHistory&) = delete;
    ~DispatchHistory() {
#ifdef _WIN32
        delete[] cells;
#else
        if (cells)
            munmap(cells, n * sizeof(Cell));
#endif
    }
    bool enabled() const {
        return cells != nullptr;
    }
    void observe(size_t i, double target, std::chrono::steady_clock::duration elapsed) {
        if (!cells)
            return;
        double micros = std::chrono::duration<double, std::micro>(elapsed).count();
        // A 1 Mb offset keeps setup time finite on short reference records.
        uint64_t sample = uint64_t(std::clamp(micros / (1 + target / 1e6), 1., double(UINT32_MAX)));
        uint64_t old = cells[i].load(std::memory_order_relaxed);
        for (;;) {
            auto count = uint32_t(old >> 32);
            uint64_t weight = std::min(count, 3u);
            uint64_t rate = (weight * uint32_t(old) + sample) / (1 + weight);
            uint64_t next = (uint64_t(std::min(count, UINT32_MAX - 1) + 1) << 32) | rate;
            if (cells[i].compare_exchange_weak(old, next, std::memory_order_relaxed))
                return;
        }
    }
    size_t rank(std::vector<size_t>& order, const std::vector<PartnerRecord>& partners) const {
        if (!cells)
            return 0;
        std::vector<uint64_t> sample(n);
        std::array<std::vector<double>, 32> rates;
        std::vector<double> all;
        for (size_t i = 0; i < n; ++i) {
            sample[i] = cells[i].load(std::memory_order_relaxed);
            if (!sample[i])
                continue;
            double bytes = std::max(1., partners[i].record.searchable());
            double rate = uint32_t(sample[i]) / bytes;
            rates[bucket(bytes)].push_back(rate);
            all.push_back(rate);
        }
        if (all.empty())
            return 0;
        auto median = [](std::vector<double>& v) {
            auto it = v.begin() + v.size() / 2;
            std::nth_element(v.begin(), it, v.end());
            return *it;
        };
        auto common = median(all);
        std::array<double, 32> prior{};
        for (size_t b = 0; b < prior.size(); ++b)
            prior[b] = rates[b].size() >= 3 ? median(rates[b]) : common;
        std::vector<double> predicted(n);
        for (size_t i = 0; i < n; ++i) {
            double bytes = std::max(1., partners[i].record.searchable());
            auto guess = bytes * prior[bucket(bytes)];
            // Direct observations outweigh the broad size-class prior.
            predicted[i] = sample[i] ? 0.875 * uint32_t(sample[i]) + 0.125 * guess : guess;
        }
        std::stable_sort(order.begin(), order.end(),
                         [&](size_t a, size_t b) { return predicted[a] > predicted[b]; });
        return all.size();
    }
};
