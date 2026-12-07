#pragma once
#include <alignment/affine.hpp>

namespace locus_graph {
// Preserve the exact original query order of every selected context.
class PointContextIndex {
    const std::vector<competitive::Point>& points_;
    int nq_, nt_;
    std::vector<int> target_;

  public:
    PointContextIndex(const std::vector<competitive::Point>& points, int nq, int nt)
        : points_(points), nq_(nq), nt_(nt) {
    }
    std::vector<competitive::Point> between(bool source_query, bool reverse, int start, int end) {
        int length = source_query ? nq_ : nt_, lo = reverse ? length - end : start,
            hi = reverse ? length - start : end;
        lo = std::max(0, lo);
        hi = std::min(length, hi);
        if (lo >= hi)
            return {};
        std::vector<competitive::Point> out;
        if (source_query) {
            auto first = std::lower_bound(points_.begin(), points_.end(), lo,
                                          [](auto p, int x) { return p.q < x; });
            for (auto p = first; p != points_.end() && p->q < hi; ++p)
                out.push_back(*p);
        } else {
            if (target_.empty()) {
                target_.assign(nt_, -1);
                for (std::size_t i = 0; i < points_.size(); ++i)
                    target_[points_[i].t] = int(i);
            }
            std::vector<int> indices;
            for (int y = lo; y < hi; ++y)
                if (target_[y] >= 0)
                    indices.push_back(target_[y]);
            std::sort(indices.begin(), indices.end());
            out.reserve(indices.size());
            for (int i : indices)
                out.push_back(points_[i]);
        }
        return out;
    }
};
}  // namespace locus_graph
