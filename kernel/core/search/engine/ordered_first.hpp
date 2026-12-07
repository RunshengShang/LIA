#pragma once
#include <atomic>
#include <exception>
#include <mutex>
#include <optional>
#include <thread>

// Precompute ONLY first rectangles that the serial budget policy is guaranteed
// to admit. Each predecessor is charged its maximum possible grant for this
// proof. Actual cell accounting, subdivision, selection and output stay serial.
// No rectangle is searched speculatively and no first rectangle is computed twice.
namespace standalone {
template <class Result> class OrderedFirst {
    unsigned threads_;
    std::size_t end_ = 0;
    std::vector<std::optional<Result>> ready_;

  public:
    OrderedFirst(std::size_t count, unsigned threads) : threads_(threads), ready_(count) {
    }
    template <class Area, class Cap, class Compute>
    void prepare(std::size_t begin, i64 remaining, Area area, Cap cap, Compute compute) {
        if (threads_ < 2 || begin < end_)
            return;
        std::vector<std::size_t> jobs;
        const auto limit = std::min(ready_.size(), begin + 4 * std::size_t(threads_));
        end_ = begin;
        for (auto i = begin; i < limit; ++i) {
            const auto size = area(i), maximum = cap(i);
            if (size > maximum) {
                end_ = i + 1;
                continue;
            }
            if (size > remaining) {
                if (i == begin) {
                    end_ = i + 1;
                    continue;
                }  // known serial rejection
                break;  // later admission depends on actual predecessor work
            }
            jobs.push_back(i);
            remaining -= maximum;
            end_ = i + 1;
        }
        if (jobs.empty())
            return;
        std::atomic<std::size_t> next{0};
        std::exception_ptr failure;
        std::mutex mutex;
        auto worker = [&] {
            for (;;) {
                auto index = next.fetch_add(1);
                if (index >= jobs.size())
                    return;
                try {
                    ready_[jobs[index]] = compute(jobs[index]);
                } catch (...) {
                    std::lock_guard<std::mutex> guard(mutex);
                    if (!failure)
                        failure = std::current_exception();
                }
            }
        };
        std::vector<std::thread> workers;
        // Join already-created workers even if thread creation itself fails.
        try {
            for (unsigned i = 1; i < std::min<std::size_t>(threads_, jobs.size()); ++i)
                workers.emplace_back(worker);
        } catch (...) {
            for (auto& w : workers)
                w.join();
            throw;
        }
        worker();
        for (auto& w : workers)
            w.join();
        if (failure)
            std::rethrow_exception(failure);
    }
    std::optional<Result> take(std::size_t index) {
        auto result = std::move(ready_[index]);
        ready_[index].reset();
        return result;
    }
};
}  // namespace standalone
