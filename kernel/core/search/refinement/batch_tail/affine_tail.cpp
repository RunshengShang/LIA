// Exact port of affine_tail_experiment.affine_extend. Preserve visited cells,
// anchored origin, band, X-drop, state ties and best endpoint traversal order.
#include <algorithm>
#include <array>
#include <cstdint>
#include <vector>
using I = std::int64_t;
constexpr I F = -1000000000000LL;
using Cell = std::array<I, 3>;
static int first_max(const Cell& a) {
    int k = 0;
    for (int s = 1; s < 3; ++s)
        if (a[s] > a[k])
            k = s;
    return k;
}
extern "C" int lia_affine_tail(const char* q, int m, const char* t, int n, int band, I xdrop,
                               I limit, char* ops, int capacity, I* output) {
    if (m < 0 || n < 0 || band < 0 || xdrop < 0 || capacity < m + n)
        return -1;
    output[0] = output[1] = 0;
    if (!m || !n || limit < 1)
        return 0;
    const Cell absent = {F, F, F};
    std::vector<Cell> previous(n + 1, absent), current(n + 1, absent);
    std::vector<std::uint8_t> trace(
        (static_cast<std::size_t>(m) + 1) * (static_cast<std::size_t>(n) + 1) * 3, 255);
    auto slot = [n](int i, int j, int state) {
        return (static_cast<std::size_t>(i) * (n + 1) + j) * 3 + state;
    };
    previous[0] = {0, F, F};
    I used = 1, best = 0;
    int bi = 0, bj = 0, bs = 0;
    for (int j = 1; j <= std::min(n, band); ++j) {
        if (used >= limit)
            break;
        ++used;
        I score = -4 - (j - 1);
        if (score < -xdrop)
            break;
        previous[j] = {F, F, score};
        trace[slot(0, j, 2)] = j > 1 ? 2 : 0;
    }
    bool done = false;
    for (int i = 1; i <= m; ++i) {
        std::fill(current.begin(), current.end(), absent);
        bool any = false;
        for (int j = std::max(0, i - band); j <= std::min(n, i + band); ++j) {
            if (used >= limit) {
                done = true;
                break;
            }
            ++used;
            Cell values = absent;
            int parents[3] = {0, 0, 0};
            if (j) {
                const Cell& scores = previous[j - 1];
                int p = first_max(scores);
                values[0] = scores[p] + (q[i - 1] == t[j - 1] ? 2 : -3);
                parents[0] = p;
            }
            const Cell& up = previous[j];
            Cell choices = {up[0] - 4, up[1] - 1, up[2] - 4};
            parents[1] = first_max(choices);
            values[1] = choices[parents[1]];
            if (j) {
                const Cell& left = current[j - 1];
                choices = {left[0] - 4, left[1] - 4, left[2] - 1};
                parents[2] = first_max(choices);
                values[2] = choices[parents[2]];
            }
            int top = first_max(values);
            if (values[top] > best) {
                best = values[top];
                bi = i;
                bj = j;
                bs = top;
            }
            bool kept = false;
            for (int state = 0; state < 3; ++state) {
                if (values[state] < best - xdrop || values[state] <= F / 2)
                    values[state] = F;
                else {
                    trace[slot(i, j, state)] = static_cast<std::uint8_t>(parents[state]);
                    kept = true;
                }
            }
            if (kept) {
                current[j] = values;
                any = true;
            }
        }
        if (done || !any)
            break;
        previous.swap(current);
    }
    int i = bi, j = bj, state = bs, size = 0;
    while (i || j) {
        int parent = trace[slot(i, j, state)];
        if (parent > 2 || size >= capacity)
            return -2;
        if (state == 0) {
            if (!i || !j)
                return -3;
            ops[size++] = q[i - 1] == t[j - 1] ? '=' : 'X';
            --i;
            --j;
        } else if (state == 1) {
            if (!i)
                return -4;
            ops[size++] = 'I';
            --i;
        } else {
            if (!j)
                return -5;
            ops[size++] = 'D';
            --j;
        }
        state = parent;
    }
    std::reverse(ops, ops + size);
    output[0] = best;
    output[1] = used;
    return size;
}
