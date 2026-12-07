// Fixed-origin affine alignment, either fixed end or best-scoring extension.
// DNA substitution: match +2, transition -1, transversion -2; gaps 4+(n-1).
#include <vector>
#include <algorithm>
#include <cstdint>
extern "C" int lia_anchored_dp(const char* q, int m, const char* t, int n, int extension, int* ends,
                               char* ops, int capacity) {
    if (m < 1 || n < 1 || capacity < m + n || extension < 0 || extension > 1)
        return -1;
    const int neg = -1000000000;
    std::vector<int> prev(n + 1), cur(n + 1), vert(n + 1, neg);
    std::vector<uint8_t> trace((size_t)(m + 1) * (n + 1));
    prev[0] = 0;
    for (int j = 1; j <= n; ++j) {
        prev[j] = -4 - (j - 1);
        trace[j] = 3 | (j > 1 ? 8 : 0);
    }
    int best = 0, bi = 0, bj = 0;
    for (int i = 1; i <= m; ++i) {
        cur[0] = -4 - (i - 1);
        trace[(size_t)i * (n + 1)] = 2 | (i > 1 ? 4 : 0);
        int horiz = neg;
        for (int j = 1; j <= n; ++j) {
            bool ie = vert[j] - 1 > prev[j] - 4;
            vert[j] = ie ? vert[j] - 1 : prev[j] - 4;
            bool de = horiz - 1 > cur[j - 1] - 4;
            horiz = de ? horiz - 1 : cur[j - 1] - 4;
            char a = q[i - 1], b = t[j - 1];
            bool valid = (a == 'A' || a == 'C' || a == 'G' || a == 'T') &&
                         (b == 'A' || b == 'C' || b == 'G' || b == 'T');
            bool tr = (a == 'A' && b == 'G') || (a == 'G' && b == 'A') || (a == 'C' && b == 'T') ||
                      (a == 'T' && b == 'C');
            int v = valid ? prev[j - 1] + (a == b ? 2 : tr ? -1 : -2) : neg;
            uint8_t state = 1;
            if (vert[j] > v) {
                v = vert[j];
                state = 2;
            }
            if (horiz > v) {
                v = horiz;
                state = 3;
            }
            cur[j] = v;
            trace[(size_t)i * (n + 1) + j] = state | (ie ? 4 : 0) | (de ? 8 : 0);
            if (extension && v > best) {
                best = v;
                bi = i;
                bj = j;
            }
        }
        prev.swap(cur);
    }
    if (!extension) {
        best = prev[n];
        bi = m;
        bj = n;
    }
    int i = bi, j = bj, k = 0, state = 0;
    while (i > 0 || j > 0) {
        uint8_t tr = trace[(size_t)i * (n + 1) + j];
        if (state == 0)
            state = tr & 3;
        if (state == 1) {
            if (i < 1 || j < 1)
                return -2;
            ops[k++] = q[i - 1] == t[j - 1] ? '=' : 'X';
            --i;
            --j;
            state = 0;
        } else if (state == 2) {
            if (i < 1)
                return -3;
            ops[k++] = 'I';
            --i;
            state = (tr & 4) ? 2 : 0;
        } else if (state == 3) {
            if (j < 1)
                return -4;
            ops[k++] = 'D';
            --j;
            state = (tr & 8) ? 3 : 0;
        } else
            return -5;
    }
    std::reverse(ops, ops + k);
    ends[0] = 0;
    ends[1] = bi;
    ends[2] = 0;
    ends[3] = bj;
    ends[4] = best;
    return k;
}
