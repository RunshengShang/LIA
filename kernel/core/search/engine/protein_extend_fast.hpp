#pragma once
#include <engine/fast_budget.hpp>

namespace standalone::fast {
// The production extension uses radius <=256 and band=8. Fixed storage keeps
// the same dynamic, row-major X-drop recurrence while avoiding one score and
// trace allocation per row. Other explicit kernel shapes use the old kernel.
template <class W>
inline std::pair<std::string, i64> extend_fast_kernel(Codons& codons, int a, int b, i64 qs, i64 ts,
                                                      int direction, i64 radius, i64 band,
                                                      i64 xdrop, W& w) {
    if (radius < 0 || radius > 256 || band < 0 || band > 8)
        return extend_kernel(codons, a, b, qs, ts, direction, radius, band, xdrop, w);
    constexpr std::size_t radius_limit = 256, width = 17;
    std::array<std::array<char, radius_limit>, 2> amino;
    std::array<i64, 2> length{};
    // Deliberately finish query lookup before beginning target lookup. A query
    // barrier does not waive the target lookups or any attempted charge.
    for (int axis = 0; axis < 2; ++axis) {
        const int strand = axis ? b : a;
        const i64 start = axis ? ts : qs;
        for (i64 i = 0; i < radius; ++i) {
            const i64 pos = direction == 1 ? start + 3 * i : start - 3 * (i + 1);
            Codon c;
            if (!codons.get(axis, strand, pos, w, c) || !c.amino || c.amino == '*')
                break;
            amino[axis][std::size_t(length[axis]++)] = c.amino;
        }
    }
    if (!length[0] || !length[1] || !w.charge(2))
        return {"", 0};
    constexpr i64 floor = -1000000000;
    std::array<std::array<i64, width>, 2> scores;
    i64* previous = scores[0].data();
    i64* current = scores[1].data();
    i64 previous_lo = 0, previous_size = 1;
    previous[0] = 0;
    std::array<char, (radius_limit + 1) * width> trace;
    std::array<i64, radius_limit + 1> trace_sizes;
    trace[0] = 0;
    i64 best = 0, bi = 0, bj = 0;
    for (i64 j = 1; j <= std::min({length[1], band, xdrop / 4}); ++j) {
        if (!w.charge(2))
            break;
        previous[previous_size++] = -4 * j;
        trace[std::size_t(j)] = 'D';
    }
    trace_sizes[0] = previous_size;
    bool exhausted = false;
    i64 traced_rows = 1;
    auto get = [floor](const i64* row, i64 lo, i64 count, i64 j) {
        return j >= lo && j - lo < count ? row[j - lo] : floor;
    };
    for (i64 i = 1; i <= length[0]; ++i) {
        const i64 lo = std::max(i64(0), i - band), hi = std::min(length[1], i + band),
                  count = std::max(i64(0), hi - lo + 1);
        std::fill_n(current, std::size_t(count), floor);
        char* tr = trace.data() + std::size_t(i) * width;
        std::fill_n(tr, std::size_t(count), char(0));
        bool any = false;
        for (i64 j = lo; j <= hi; ++j) {
            if (!w.charge(2)) {
                exhausted = true;
                break;
            }
            i64 score = get(previous, previous_lo, previous_size, j) - 4;
            char op = 'I';
            if (j) {
                const i64 deletion = get(current, lo, count, j - 1) - 4;
                if (deletion >= score) {
                    score = deletion;
                    op = 'D';
                }
                const char diagonal =
                    amino[0][std::size_t(i - 1)] == amino[1][std::size_t(j - 1)] ? '=' : 'X';
                const i64 value =
                    get(previous, previous_lo, previous_size, j - 1) + (diagonal == '=' ? 3 : -2);
                if (value >= score) {
                    score = value;
                    op = diagonal;
                }
            }
            if (score < best - xdrop)
                continue;
            current[j - lo] = score;
            tr[j - lo] = op;
            any = true;
            if (score > best) {
                best = score;
                bi = i;
                bj = j;
            }
        }
        trace_sizes[std::size_t(i)] = count;
        traced_rows = i + 1;
        if (exhausted || !any)
            break;
        std::swap(previous, current);
        previous_lo = lo;
        previous_size = count;
    }
    std::array<char, 2 * radius_limit> backward;
    i64 count = 0;
    while (bi || bj) {
        const i64 lo = bi ? std::max(i64(0), bi - band) : 0, index = bj - lo;
        require(bi < traced_rows && index >= 0 && index < trace_sizes[std::size_t(bi)],
                "missing traceback row");
        const char op = trace[std::size_t(bi) * width + std::size_t(index)];
        require(op != 0, "missing traceback");
        backward[std::size_t(count++)] = op;
        bi -= op != 'D';
        bj -= op != 'I';
    }
    std::string ops(std::size_t(count), char(0));
    for (i64 i = 0; i < count; ++i)
        ops[std::size_t(i)] = backward[std::size_t(count - 1 - i)];
    return {std::move(ops), best};
}
inline std::pair<std::string, i64> extend_fast(Codons& codons, int a, int b, i64 qs, i64 ts,
                                               int direction, Budget& budget) {
    return extend_fast_kernel(codons, a, b, qs, ts, direction,
                              std::min<i64>(256, std::max<i64>(0, budget.limit / 25)), 8, 20,
                              budget);
}
}  // namespace standalone::fast
