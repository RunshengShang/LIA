#pragma once
#include <algorithm>
#include <cstdint>
#include <limits>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>

namespace lia_native {
using Integer = std::int64_t;
struct WavefrontResult {
    bool completed = false;
    Integer states = 0, comparisons = 0;
    std::string operations;
};

// Banded unit-edit wavefront alignment with work-budget accounting.
inline WavefrontResult bounded_gap(std::string_view query, std::string_view target, Integer band,
                                   Integer remaining) {
    WavefrontResult out;
    const Integer n = query.size(), m = target.size();
    if (std::abs(n - m) > band)
        return out;
    for (auto seq : {query, target})
        for (char c : seq)
            if (c != 'A' && c != 'C' && c != 'G' && c != 'T')
                return out;
    auto charge = [&](Integer& counter) {
        if (remaining <= 0)
            return false;
        --remaining;
        ++counter;
        return true;
    };
    struct Cell {
        Integer q = -1, parent = 0, run = 0;
        char op = 0;
    };
    struct Row {
        Integer lo;
        std::vector<Cell> cells;
        const Cell* get(Integer d) const {
            if (d < lo || static_cast<std::uint64_t>(d - lo) >= cells.size())
                return nullptr;
            const auto& cell = cells[d - lo];
            return cell.q < 0 ? nullptr : &cell;
        }
    };
    auto snake = [&](Integer& q, Integer diagonal, Integer& run) {
        const Integer start = q;
        Integer t = q - diagonal;
        while (q < n && t < m) {
            if (!charge(out.comparisons))
                return false;
            if (query[q] != target[t])
                break;
            ++q;
            ++t;
        }
        run = q - start;
        return true;
    };
    if (!charge(out.states))
        return out;
    Cell first;
    first.q = 0;
    if (!snake(first.q, 0, first.run))
        return out;
    std::vector<Row> trace;
    trace.push_back({0, {first}});
    Integer final_score = 0, final_diagonal = 0;
    bool found = first.q == n && n == m;
    for (Integer score = 1; !found && score <= n + m; ++score) {
        const auto& previous = trace.back();
        Integer lo = std::max({-score, -band, -m}), hi = std::min({score, band, n});
        Row current{lo, {}};
        // Capacity cannot exceed the admitted remaining work, even for a huge band.
        current.cells.reserve(
            static_cast<std::size_t>(std::max<Integer>(0, std::min(hi - lo + 1, remaining))));
        bool any = false;
        for (Integer diagonal = lo; diagonal <= hi; ++diagonal) {
            if (!charge(out.states))
                return out;
            bool has = false;
            std::tuple<Integer, bool, Integer, char> best;
            for (auto [pd, op, dq] : {std::tuple<Integer, char, Integer>{diagonal, 'X', 1},
                                      {diagonal - 1, 'I', 1},
                                      {diagonal + 1, 'D', 0}}) {
                auto* old = previous.get(pd);
                if (!old)
                    continue;
                const Integer oldt = old->q - pd;
                if ((op != 'D' && old->q >= n) || (op != 'I' && oldt >= m))
                    continue;
                Integer q = old->q + dq;
                if (q < 0 || q > n || q - diagonal < 0 || q - diagonal > m)
                    continue;
                auto option = std::make_tuple(q, op == 'X', pd, op);
                if (!has || option > best) {
                    best = option;
                    has = true;
                }
            }
            Cell cell;
            if (has) {
                cell.q = std::get<0>(best);
                cell.parent = std::get<2>(best);
                cell.op = std::get<3>(best);
                if (!snake(cell.q, diagonal, cell.run))
                    return out;
                any = true;
                if (cell.q == n && cell.q - diagonal == m) {
                    found = true;
                    final_score = score;
                    final_diagonal = diagonal;
                }
            }
            current.cells.push_back(cell);
            if (found)
                break;
        }
        if (!any)
            return out;
        trace.push_back(std::move(current));
    }
    if (!found)
        return out;
    for (Integer score = final_score, d = final_diagonal;; --score) {
        const auto& cell = *trace[score].get(d);
        out.operations.append(static_cast<std::size_t>(cell.run), '=');
        if (!cell.op)
            break;
        out.operations.push_back(cell.op);
        d = cell.parent;
    }
    std::reverse(out.operations.begin(), out.operations.end());
    out.completed = true;
    return out;
}
}  // namespace lia_native
