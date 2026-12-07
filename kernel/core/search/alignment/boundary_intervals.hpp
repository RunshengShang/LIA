#pragma once
#include <alignment/affine.hpp>
#include <utility>

namespace locus_graph {
// Exact interval representation of the original per-base short-indel mask.
class BoundaryIntervals {
    std::vector<std::pair<int, int>> spans_;

  public:
    BoundaryIntervals() = default;
    BoundaryIntervals(const std::vector<competitive::Point>& path, int nq, int nt) {
        for (std::size_t j = 1; j < path.size(); ++j) {
            auto a = path[j - 1], b = path[j];
            int au = a.reverse ? nt - 1 - a.t : a.t, bu = b.reverse ? nt - 1 - b.t : b.t;
            int dq = b.q - a.q - 1, dt = bu - au - 1, gap = std::max(dq, dt);
            if (a.reverse == b.reverse && dq >= 0 && dt >= 0 && gap > 0 && gap <= 32 &&
                (dq == 0 || dt == 0)) {
                int lo = std::max(0, a.q - gap + 1), hi = std::min(nq, b.q + gap);
                if (lo < hi)
                    spans_.emplace_back(lo, hi);
            }
        }
        std::sort(spans_.begin(), spans_.end());
        std::size_t used = 0;
        for (auto interval : spans_) {
            if (used && interval.first <= spans_[used - 1].second)
                spans_[used - 1].second = std::max(spans_[used - 1].second, interval.second);
            else
                spans_[used++] = interval;
        }
        spans_.resize(used);
    }
    bool contains(int x) const {
        auto p =
            std::lower_bound(spans_.begin(), spans_.end(), x, [](const auto& interval, int value) {
                return interval.second <= value;
            });
        return p != spans_.end() && p->first <= x;
    }
};
}  // namespace locus_graph
