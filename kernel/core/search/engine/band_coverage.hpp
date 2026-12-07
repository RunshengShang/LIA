#pragma once
// Read-only for all band workers. M intervals are stored on the physical axes.
struct BandCoverageAxis {
    std::vector<uint64_t> bits;
    explicit BandCoverageAxis(size_t length) : bits((length + 63) / 64, 0) {
    }
    static uint64_t mask(int a, int b) {
        return (~uint64_t(0) << (a % 64)) & (~uint64_t(0) >> (63 - (b - 1) % 64));
    }
    void mark(int a, int b) {
        while (a < b) {
            int n = std::min(b - a, 64 - a % 64);
            bits[size_t(a) / 64] |= mask(a, a + n);
            a += n;
        }
    }
    bool full(int a, int b) const {
        while (a < b) {
            int n = std::min(b - a, 64 - a % 64);
            if ((~bits[size_t(a) / 64]) & mask(a, a + n))
                return false;
            a += n;
        }
        return true;
    }
};
struct BandCoverage {
    int policy, nt;
    BandCoverageAxis q, t;
    static int selected() {
        const char* v = std::getenv("LIA_BAND_COVERAGE");
        if (!v || std::string_view(v) == "0")
            return 0;
        if (std::string_view(v) == "1")
            return 1;
        if (std::string_view(v) == "2")
            return 2;
        throw std::invalid_argument("Expected band coverage policy 0, 1 or 2");
    }
    template <class Paths>
    BandCoverage(const Paths& paths, int nq, int n)
        : policy(selected()), nt(n), q(policy ? nq : 0), t(policy ? n : 0) {
        if (!policy)
            return;
        for (const auto& p : paths) {
            int x = p.qs, y = p.reverse ? nt - p.te : p.ts;
            lia_encoded::each(p.cigar, [&](int len, char op) {
                if (op != 'D' && op != 'I') {
                    q.mark(x, x + len);
                    if (p.reverse)
                        t.mark(nt - y - len, nt - y);
                    else
                        t.mark(y, y + len);
                }
                if (op != 'D')
                    x += len;
                if (op != 'I')
                    y += len;
            });
        }
    }
    bool covered(int a, int b, int c, int d, bool rev) const {
        return q.full(a, b) && (rev ? t.full(nt - d, nt - c) : t.full(c, d));
    }
};
