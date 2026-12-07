#pragma once
#include <algorithm>
#include <cstdint>
#include <vector>

namespace rawsynteny {

// Disjoint, unclaimed half-open intervals. Queries have direct page lookup;
// only modified pages need an interval list. User callbacks always see maximal
// intervals, including intervals that cross an internal page boundary.
class TileFree {
    static constexpr int width = 8192;
    struct Range {
        std::uint16_t begin, end;
    };
    struct Page {
        std::vector<Range> free;
        bool touched = false;
    };
    int length_, remaining_;
    std::vector<Page> pages_;
    static auto first_after(const std::vector<Range>& ranges, int x) {
        return std::lower_bound(ranges.begin(), ranges.end(), x,
                                [](Range r, int v) { return r.end <= v; });
    }
    template <class F> void part(int index, int a, int b, F&& f) const {
        const auto& p = pages_[index];
        if (!p.touched) {
            f(a, b);
            return;
        }
        for (auto it = first_after(p.free, a); it != p.free.end() && it->begin < b; ++it)
            f(std::max(a, int(it->begin)), std::min(b, int(it->end)));
    }
    void erase(int index, int a, int b) {
        auto& page = pages_[index];
        auto& v = page.free;
        if (!page.touched) {
            page.touched = true;
            const int n = std::min(width, length_ - index * width);
            if (a)
                v.push_back({0, static_cast<std::uint16_t>(a)});
            if (b < n)
                v.push_back({static_cast<std::uint16_t>(b), static_cast<std::uint16_t>(n)});
            return;
        }
        auto i = std::size_t(first_after(v, a) - v.cbegin()), j = i;
        while (j < v.size() && v[j].begin < b)
            ++j;
        if (i == j)
            return;
        auto lo = v[i].begin, hi = v[j - 1].end;
        if (lo < a && b < hi && j == i + 1) {
            v[i].end = static_cast<std::uint16_t>(a);
            v.insert(v.begin() + j, {static_cast<std::uint16_t>(b), hi});
            return;
        }
        if (lo < a)
            v[i++] = {lo, static_cast<std::uint16_t>(a)};
        if (b < hi)
            v[--j] = {static_cast<std::uint16_t>(b), hi};
        v.erase(v.begin() + i, v.begin() + j);
    }

  public:
    explicit TileFree(int n)
        : length_(n), remaining_(n), pages_((static_cast<std::size_t>(n) + width - 1) / width) {
    }
    bool empty() const {
        return !remaining_;
    }
    bool possible(int lo, int hi) const {
        if (lo >= hi || !remaining_)
            return false;
        for (int i = lo / width, last = (hi - 1) / width; i <= last; ++i) {
            const auto& p = pages_[i];
            if (!p.touched)
                return true;
            const int base = i * width;
            const auto it = first_after(p.free, std::max(0, lo - base));
            if (it != p.free.end() && it->begin < hi - base)
                return true;
        }
        return false;
    }
    template <class F> void visit(int lo, int hi, F&& f) const {
        if (lo >= hi || !remaining_)
            return;
        const int first = lo / width, last = (hi - 1) / width;
        if (first == last) {
            const int base = first * width;
            part(first, lo - base, hi - base, [&](int a, int b) { f(base + a, base + b); });
            return;
        }
        int left = -1, right = -1;
        for (int i = first; i <= last; ++i) {
            int base = i * width;
            part(i, std::max(0, lo - base), std::min(width, hi - base), [&](int a, int b) {
                a += base;
                b += base;
                if (left < 0 || right != a) {
                    if (left >= 0)
                        f(left, right);
                    left = a;
                }
                right = b;
            });
        }
        if (left >= 0)
            f(left, right);
    }
    template <class F> void take(int lo, int hi, F&& f) {
        if (lo >= hi || !remaining_)
            return;
        int removed = 0;
        visit(lo, hi, [&](int a, int b) {
            f(a, b);
            removed += b - a;
        });
        if (!removed)
            return;
        for (int i = lo / width, last = (hi - 1) / width; i <= last; ++i) {
            const int base = i * width;
            erase(i, std::max(0, lo - base), std::min(width, hi - base));
        }
        remaining_ -= removed;
    }
};
}  // namespace rawsynteny
