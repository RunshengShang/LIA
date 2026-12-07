#pragma once

// Recognize end-to-end exact runs separated by isolated, short indels.
// A competing offset, short flank or ambiguous base falls back to the general search.
namespace lia_indels {
inline bool complex_flank(std::string_view sequence) {
    uint64_t words = 0;
    unsigned key = 0;
    for (size_t i = 0; i < sequence.size(); ++i) {
        unsigned char c = sequence[i];
        if (c != 'A' && c != 'C' && c != 'G' && c != 'T')
            return false;
        key = ((key << 2) | (((c >> 1) ^ (c >> 2)) & 3)) & 63;
        if (i >= 2)
            words |= uint64_t(1) << key;
    }
    return __builtin_popcountll(words) >= 16;
}
inline std::string trace(std::string_view q, std::string_view t) {
    constexpr int flank = 48, max_gap = 24;
    const int n = int(q.size()), m = int(t.size());
    if (std::min(n, m) < 8192 || std::abs(n - m) > std::min(n, m) / 16 ||
        q.substr(0, flank) != t.substr(0, flank))
        return {};
    int x = 0, y = 0, carry = 0;
    std::string cigar;
    auto run = [&](int count, char op) {
        cigar += std::to_string(count);
        cigar += op;
    };
    while (x < n && y < m) {
        const int start = x;
        while (x < n && y < m && q[x] == t[y]) {
            ++x;
            ++y;
        }
        const int exact = x - start;
        if (exact < flank || !complex_flank(q.substr(start, flank)) ||
            !complex_flank(q.substr(x - flank, flank)))
            return {};
        if (x == n && y == m) {
            run(exact + carry, 'M');
            if (q.find_first_not_of("ACGT") != q.npos || t.find_first_not_of("ACGT") != t.npos)
                return {};
            return cigar;
        }
        int dx = 0, dy = 0;
        for (int gap = 1; gap <= max_gap; ++gap)
            for (bool insert : {false, true}) {
                const int a = x + (insert ? gap : 0), b = y + (insert ? 0 : gap);
                if (a + flank > n || b + flank > m || q.compare(a, flank, t, b, flank))
                    continue;
                if (dx || dy)
                    return {};
                dx = a - x;
                dy = b - y;
            }
        if (!dx && !dy)
            return {};
        // Center the gap in the interval of sequence-indistinguishable cuts.
        int width = 0;
        while (width < exact && q[x + dx - width - 1] == t[y + dy - width - 1])
            ++width;
        if (width > flank / 2)
            return {};
        const int shift = width / 2;
        run(exact + carry - shift, 'M');
        run(dx + dy, dx ? 'I' : 'D');
        carry = shift;
        x += dx;
        y += dy;
    }
    return {};
}
}  // namespace lia_indels
