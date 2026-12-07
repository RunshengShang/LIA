#pragma once
#include "input.hpp"
#include <functional>

namespace rawsynteny {

// Per active pair, the caller and its native workers share the same input
// mapping and row vectors. The pool persists across dependent pair stages.
class PairTeam {
    std::vector<std::thread> workers_;
    std::mutex mutex_;
    std::condition_variable wake_, done_;
    std::function<void(std::size_t)> task_;
    std::atomic<std::size_t> cursor_{0};
    std::size_t count_ = 0, generation_ = 0, waiting_ = 0;
    bool stopping_ = false;
    std::exception_ptr failure_;

    void consume() {
        try {
            for (auto i = cursor_.fetch_add(1); i < count_; i = cursor_.fetch_add(1))
                task_(i);
        } catch (...) {
            std::lock_guard<std::mutex> lock(mutex_);
            if (!failure_)
                failure_ = std::current_exception();
        }
    }
    void worker() {
        std::size_t seen = 0;
        std::unique_lock<std::mutex> lock(mutex_);
        for (;;) {
            wake_.wait(lock, [&] { return stopping_ || generation_ != seen; });
            if (stopping_)
                return;
            seen = generation_;
            lock.unlock();
            consume();
            lock.lock();
            if (!--waiting_)
                done_.notify_one();
        }
    }
    void stop() {
        {
            std::lock_guard<std::mutex> lock(mutex_);
            stopping_ = true;
        }
        wake_.notify_all();
        for (auto& w : workers_)
            w.join();
    }

  public:
    explicit PairTeam(int slots) {
        try {
            for (int k = 1; k < slots; ++k)
                workers_.emplace_back([this] { worker(); });
        } catch (...) {
            stop();
            throw;
        }
    }
    ~PairTeam() {
        stop();
    }
    int size() const {
        return int(workers_.size()) + 1;
    }
    template <class F> void run(std::size_t count, F&& operation) {
        if (count < 2 || workers_.empty()) {
            for (std::size_t k = 0; k < count; ++k)
                operation(k);
            return;
        }
        {
            std::lock_guard<std::mutex> lock(mutex_);
            task_ = std::forward<F>(operation);
            count_ = count;
            cursor_ = 0;
            failure_ = nullptr;
            waiting_ = workers_.size();
            ++generation_;
        }
        wake_.notify_all();
        consume();
        std::unique_lock<std::mutex> lock(mutex_);
        done_.wait(lock, [&] { return !waiting_; });
        task_ = nullptr;
        if (failure_)
            std::rethrow_exception(failure_);
    }
};

struct PairLayout {
    int outer, inner;
    PairLayout(const std::vector<projection::Pair>& pairs, int budget) {
        const auto large = std::count_if(pairs.begin(), pairs.end(),
                                         [](const auto& p) { return p.bytes >= 1048576; });
        int target = large ? (pairs.size() <= 2 ? budget : std::min(4, budget)) : 1;
        outer = std::max(1, std::min(int(pairs.size()), budget / target));
        inner = budget / outer;
    }
    int slots(std::size_t bytes) const {
        return bytes >= 262144 ? inner : 1;
    }
};

inline std::vector<std::size_t> boundaries(const projection::Mapping& file, int slots) {
    std::size_t n =
        std::max<std::size_t>(1, std::min<std::size_t>(slots * 4, (file.size + 65535) / 65536));
    std::vector<std::size_t> offset{0};
    for (std::size_t k = 1; k < n; ++k) {
        auto p = file.size / n * k;
        if (p <= offset.back())
            continue;
        while (p < file.size && file.data[p - 1] != '\n')
            ++p;
        if (p < file.size)
            offset.push_back(p);
    }
    offset.push_back(file.size);
    return offset;
}
template <class F>
void parse_slice(const projection::Mapping& file, const projection::Seq& q,
                 const projection::Seq& t, std::size_t start, std::size_t end, F consume) {
    struct View {
        const char* data;
        std::size_t size;
    };
    if (end == start)
        return;
    projection::parse(View{file.data + start, end - start}, q, t, [&](projection::Block b) {
        b.off += start;
        consume(b);
    });
}
}  // namespace rawsynteny
