// Local, fixed-origin codon extension and sequence-only codon evidence score.
#include <algorithm>
#include <cstdint>
#include <vector>
namespace {
int base(char c) {
    switch (c) {
    case 'T':
        return 0;
    case 'C':
        return 1;
    case 'A':
        return 2;
    case 'G':
        return 3;
    default:
        return -1;
    }
}
char amino(const char* s) {
    const char* table = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
    int a = base(s[0]), b = base(s[1]), c = base(s[2]);
    return a < 0 || b < 0 || c < 0 ? '?' : table[a * 16 + b * 4 + c];
}
int sub(char a, char b) {
    if (base(a) < 0 || base(b) < 0)
        return -1000000;
    if (a == b)
        return 2;
    return ((a == 'A' && b == 'G') || (a == 'G' && b == 'A') || (a == 'C' && b == 'T') ||
            (a == 'T' && b == 'C'))
               ? -1
               : -2;
}
int paired(const char* q, const char* t) {
    char a = amino(q), b = amino(t);
    if (a == '?' || b == '?' || a == '*' || b == '*')
        return -1000000;
    return sub(q[0], t[0]) + sub(q[1], t[1]) + sub(q[2], t[2]) + (a == b ? 4 : -2);
}
}  // namespace
extern "C" int lia_codon_extend(const char* q, int m, const char* t, int n, char* ops, int capacity,
                                int* ends) {
    if (!q || !t || !ops || !ends || m < 0 || n < 0 || m > 256 || n > 256 || capacity < m + n)
        return -1;
    const int neg = -100000000;
    std::vector<int> prev(n + 1), cur(n + 1), v(n + 1, neg);
    std::vector<uint8_t> trace((m + 1) * (n + 1));
    prev[0] = 0;
    for (int j = 1; j <= n; ++j) {
        prev[j] = -10 - 2 * (j - 1);
        trace[j] = 3 | (j > 1 ? 8 : 0);
    }
    int best = 0, bi = 0, bj = 0;
    for (int i = 1; i <= m; ++i) {
        cur[0] = -10 - 2 * (i - 1);
        trace[i * (n + 1)] = 2 | (i > 1 ? 4 : 0);
        int h = neg;
        for (int j = 1; j <= n; ++j) {
            bool ie = v[j] - 2 > prev[j] - 10;
            v[j] = ie ? v[j] - 2 : prev[j] - 10;
            bool de = h - 2 > cur[j - 1] - 10;
            h = de ? h - 2 : cur[j - 1] - 10;
            int z = prev[j - 1] + paired(q + 3 * (i - 1), t + 3 * (j - 1));
            uint8_t st = 1;
            if (v[j] > z) {
                z = v[j];
                st = 2;
            }
            if (h > z) {
                z = h;
                st = 3;
            }
            cur[j] = z;
            trace[i * (n + 1) + j] = st | (ie ? 4 : 0) | (de ? 8 : 0);
            if (z > best) {
                best = z;
                bi = i;
                bj = j;
            }
        }
        prev.swap(cur);
    }
    int i = bi, j = bj, k = 0, st = 0;
    while (i || j) {
        uint8_t tr = trace[i * (n + 1) + j];
        if (!st)
            st = tr & 3;
        if (st == 1) {
            if (i < 1 || j < 1)
                return -2;
            ops[k++] = 'M';
            --i;
            --j;
            st = 0;
        } else if (st == 2) {
            if (i < 1)
                return -3;
            ops[k++] = 'I';
            --i;
            st = (tr & 4) ? 2 : 0;
        } else if (st == 3) {
            if (j < 1)
                return -4;
            ops[k++] = 'D';
            --j;
            st = (tr & 8) ? 3 : 0;
        } else
            return -5;
    }
    std::reverse(ops, ops + k);
    ends[0] = bi;
    ends[1] = bj;
    ends[2] = best;
    return k;
}
// mapping gives absolute coding-oriented target positions, -1 for unpaired.
extern "C" int64_t lia_codon_score(const char* q, int n, const char* t, int tn,
                                   const int64_t* mapping, int target_frame, int64_t* stats) {
    if (!q || !t || !mapping || !stats || n < 0 || n % 3 || target_frame < 0 || target_frame > 2)
        return INT64_MIN;
    int64_t dna = 0, protein = 0, coherent = 0, broken = 0, prevq = -1, prevt = -1, count = 0;
    for (int i = 0; i < n; ++i) {
        int64_t j = mapping[i];
        if (j < 0)
            continue;
        if (j >= tn)
            return INT64_MIN;
        ++count;
        dna += sub(q[i], t[j]);
        if (prevq >= 0 && j > prevt) {
            int64_t qg = i - prevq - 1, tg = j - prevt - 1, mx = std::max(qg, tg),
                    mn = std::min(qg, tg);
            if (mx <= 4096 && mx <= 8 * std::max(int64_t(32), mn)) {
                dna -= qg ? qg + 3 : 0;
                dna -= tg ? tg + 3 : 0;
            }
        }
        prevq = i;
        prevt = j;
    }
    for (int i = 0; i < n; i += 3) {
        int64_t j = mapping[i];
        bool any = j >= 0 || mapping[i + 1] >= 0 || mapping[i + 2] >= 0;
        if (j >= 0 && j + 2 < tn && j % 3 == target_frame && mapping[i + 1] == j + 1 &&
            mapping[i + 2] == j + 2) {
            char a = amino(q + i), b = amino(t + j);
            if (a != '?' && b != '?' && a != '*' && b != '*') {
                protein += a == b ? 4 : -2;
                ++coherent;
                continue;
            }
        }
        if (any) {
            protein -= 6;
            ++broken;
        }
    }
    stats[0] = dna;
    stats[1] = protein;
    stats[2] = coherent;
    stats[3] = broken;
    stats[4] = count;
    return dna + protein;
}