#pragma once

// Called inside the chromosome kernel, after final path selection. Join only
// the intervening sequence to the left row. The original right row survives.
namespace firstpass_bridges {
struct End {
    bool reverse, start;
    int diagonal, x;
    size_t row;
};
struct Bridge {
    size_t row;
    int x, y, length;
    bool reverse;
};

inline bool clean_pair(char a, char b) {
    return a == b && (a == 'A' || a == 'C' || a == 'G' || a == 'T');
}
inline bool anchor(const std::string& q, const std::string& t, int x, int y) {
    int matches = 0;
    for (int i = 0; i < 16; ++i)
        matches += clean_pair(q[x + i], t[y + i]);
    return matches >= 15;
}
inline bool supported(const std::string& q, const std::string& t, int x, int y, int length) {
    for (int offset = 0; offset < length;) {
        int n = std::min(32, length - offset), matches = 0;
        for (int i = 0; i < n; ++i) {
            char a = q[x + offset + i], b = t[y + offset + i];
            if (base(a) < 0 || base(b) < 0)
                return false;
            matches += a == b;
        }
        if (8 * matches < 7 * n)
            return false;
        offset += n;
    }
    return true;
}

// Only proposed query intervals need an occupation bitmap. The prefix count
// lets rows outside all of those blocks skip CIGAR decoding altogether.
class QueryMask {
    static constexpr int block = 1024;
    std::vector<size_t> prefix;
    std::vector<uint64_t> bits;

  public:
    QueryMask(size_t n, const std::vector<Bridge>& proposals)
        : prefix((n + block - 1) / block + 1) {
        for (const auto& p : proposals)
            for (int i = p.x / block; i <= (p.x + p.length - 1) / block; ++i)
                prefix[i + 1] = 1;
        std::partial_sum(prefix.begin(), prefix.end(), prefix.begin());
        bits.resize(prefix.back() * (block / 64));
    }
    bool overlaps(int begin, int end) const {
        return begin < end && prefix[begin / block] != prefix[(end - 1) / block + 1];
    }
    int visit(int lo, int hi, bool write) {
        int fresh = 0;
        while (lo < hi) {
            int k = lo / block;
            if (prefix[k] == prefix[k + 1]) {
                lo += std::min(hi - lo, block - lo % block);
                continue;
            }
            int n = std::min(hi - lo, 64 - lo % 64);
            uint64_t mask = (~uint64_t(0) >> (64 - n)) << (lo % 64);
            auto& word = bits[prefix[k] * (block / 64) + (lo % block) / 64];
            if (write)
                word |= mask;
            else
                fresh += __builtin_popcountll(mask & ~word);
            lo += n;
        }
        return fresh;
    }
};

template <class Paths>
void extend(Paths& rows, const std::string& q, const std::string& t, const std::string& rc) {
    std::vector<End> ends;
    for (size_t i = 0; i < rows.size(); ++i) {
        const auto& p = rows[i];
        if (std::min(p.qe - p.qs, p.te - p.ts) < 64)
            continue;
        const auto& strand = p.reverse ? rc : t;
        int ts = p.reverse ? int(t.size()) - p.te : p.ts,
            te = p.reverse ? int(t.size()) - p.ts : p.te;
        int first = -1, last = 0;
        lia_encoded::each(p.cigar, [&](int n, char op) {
            last = op == 'I' || op == 'D' ? 0 : n;
            if (first < 0)
                first = last;
        });
        if (first >= 16 && anchor(q, strand, p.qs, ts))
            ends.push_back({p.reverse, true, int(ts - p.qs), int(p.qs), i});
        if (last >= 16 && anchor(q, strand, p.qe - 16, te - 16))
            ends.push_back({p.reverse, false, int(te - p.qe), int(p.qe), i});
    }
    std::sort(ends.begin(), ends.end(), [](const End& a, const End& b) {
        return std::tie(a.reverse, a.diagonal, a.x, a.start, a.row) <
               std::tie(b.reverse, b.diagonal, b.x, b.start, b.row);
    });
    std::vector<Bridge> proposals;
    const End* left = nullptr;
    for (const auto& e : ends) {
        if (!e.start) {
            if (!left || std::tie(left->reverse, left->diagonal, left->x) !=
                             std::tie(e.reverse, e.diagonal, e.x))
                left = &e;
            continue;
        }
        if (!left || e.reverse != left->reverse || e.diagonal != left->diagonal)
            continue;
        int gap = e.x - left->x;
        if (gap <= 0 || gap > 4096)
            continue;
        int y = left->x + e.diagonal;
        if (supported(q, e.reverse ? rc : t, left->x, y, gap))
            proposals.push_back({left->row, left->x, y, gap, e.reverse});
        left = nullptr;
    }
    std::vector<End>().swap(ends);
    if (proposals.empty())
        return;
    QueryMask mask(q.size(), proposals);
    for (const auto& p : rows) {
        if (!mask.overlaps(p.qs, p.qe))
            continue;
        int x = p.qs;
        lia_encoded::each(p.cigar, [&](int n, char op) {
            if (op != 'D') {
                if (op != 'I')
                    mask.visit(x, x + n, true);
                x += n;
            }
        });
    }
    for (const auto& b : proposals) {
        if (4 * mask.visit(b.x, b.x + b.length, false) < b.length)
            continue;
        auto& p = rows[b.row];
        // The right endpoint is already an M run. Merge the edit operations so
        // the serialized representation stays canonical on either strand.
        std::string cigar;
        int pending = 0;
        char prev = 0;
        auto flush = [&] {
            if (pending) {
                cigar += std::to_string(pending);
                cigar += prev;
            }
        };
        auto add = [&](int n, char op) {
            if (op == '=' || op == 'X')
                op = 'M';
            if (op != prev) {
                flush();
                prev = op;
                pending = 0;
            }
            pending += n;
        };
        lia_encoded::each(p.cigar, add);
        add(b.length, 'M');
        flush();
        p.cigar = cigar;
        p.qe += b.length;
        if (p.reverse)
            p.ts -= b.length;
        else
            p.te += b.length;
        mask.visit(b.x, b.x + b.length, true);
    }
}
}  // namespace firstpass_bridges
