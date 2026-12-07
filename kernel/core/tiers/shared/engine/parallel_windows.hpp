#pragma once
namespace lia_parallel {
// Independent processes share spare core permits. A finished pair can give
// its core to a later phase of a chromosome still running in another process.
inline std::atomic<int>* spare = nullptr;
inline std::atomic<unsigned>* waiting = nullptr;
struct Lease {
    unsigned extra = 0;
    explicit Lease(unsigned wanted) {
        if (!spare) {
            extra = wanted;
            return;
        }
        if (waiting && waiting->load())
            return;
        int available = spare->load();
        while (available > 0) {
            int claim = std::min<int>(wanted, available);
            if (spare->compare_exchange_weak(available, available - claim)) {
                extra = claim;
                break;
            }
        }
    }
    ~Lease() {
        if (spare)
            spare->fetch_add(extra);
    }
};

template <class Work> void strands(unsigned threads, Work work) {
    Lease lease(threads > 1 ? 1 : 0);
    if (lease.extra)
        jobs({[&] { work(false); }, [&] { work(true); }}, 2);
    else {
        work(false);
        work(true);
    }
}

template <class Item, class Hit, class Work>
void windows(const std::vector<Item>& regions, unsigned threads, std::vector<Hit>& out, Work work) {
    if (regions.empty())
        return;
    if (threads == 1 || regions.size() == 1) {
        for (const auto& region : regions)
            work(region, out);
        return;
    }
    std::vector<size_t> order(regions.size());
    std::iota(order.begin(), order.end(), size_t(0));
    auto weight = [&](size_t i) {
        const auto& r = regions[i];
        return int64_t(r.qe - r.qs) * (r.te - r.ts);
    };
    std::stable_sort(order.begin(), order.end(),
                     [&](size_t a, size_t b) { return weight(a) > weight(b); });
    std::vector<std::vector<Hit>> parts(regions.size());
    std::atomic<size_t> next{0};
    std::atomic<bool> failed{false};
    std::exception_ptr error;
    std::mutex mutex;
    auto one = [&] {
        if (failed.load())
            return false;
        auto slot = next.fetch_add(1);
        if (slot >= order.size())
            return false;
        auto i = order[slot];
        try {
            work(regions[i], parts[i]);
        } catch (...) {
            std::lock_guard<std::mutex> lock(mutex);
            if (!error)
                error = std::current_exception();
            failed = true;
        }
        return true;
    };
    std::vector<std::thread> helpers;
    auto join = [&] {
        for (auto& helper : helpers)
            helper.join();
    };
    try {
        do {
            // Recheck after every window. Permits returned by shorter jobs
            // can accelerate a long phase that is already in progress.
            while (helpers.size() + 1 < std::min<size_t>(threads, order.size()) &&
                   next.load() + 1 < order.size()) {
                Lease claim(1);
                if (!claim.extra)
                    break;
                helpers.emplace_back([&] {
                    while (one()) {
                    }
                    if (spare)
                        spare->fetch_add(1);
                });
                claim.extra = 0;
            }
        } while (one());
    } catch (...) {
        failed = true;
        join();
        throw;
    }
    join();
    if (error)
        std::rethrow_exception(error);
    // Stable priority ties in the downstream selector depend on input order.
    for (auto& part : parts)
        out.insert(out.end(), std::make_move_iterator(part.begin()),
                   std::make_move_iterator(part.end()));
}
}  // namespace lia_parallel
