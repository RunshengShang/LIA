#pragma once
#include <engine/value.hpp>
#include <chrono>
#include <mutex>

namespace standalone {
class Timings {
    using Clock = std::chrono::steady_clock;
    Clock::time_point start_ = Clock::now();
    std::map<std::string, double> values_;
    std::mutex mutex_;

  public:
    template <class F> void run(const std::string& name, F&& function) {
        const auto begin = Clock::now();
        function();
        const double seconds = std::chrono::duration<double>(Clock::now() - begin).count();
        std::lock_guard<std::mutex> lock(mutex_);
        values_[name] += seconds;
    }
    Value value() {
        std::lock_guard<std::mutex> lock(mutex_);
        auto out = Value::object();
        for (const auto& item : values_)
            out[item.first] = item.second;
        out["pipeline_seconds_before_output"] =
            std::chrono::duration<double>(Clock::now() - start_).count();
        return out;
    }
};
}  // namespace standalone
