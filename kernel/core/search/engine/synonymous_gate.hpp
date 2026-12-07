#pragma once
#include <array>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

namespace lia_synonymous {
// Diagnostic conditional coding preference, not an orthology posterior.
// TCAG indexing is shared with the pinned standard genetic code reference.
inline int base(char c) {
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
inline int reverse_codon(int c) {
    return ((c & 3) ^ 2) * 16 + (((c >> 2) & 3) ^ 2) * 4 + ((c >> 4) ^ 2);
}
inline int codon(char a, char b, char c) {
    int x = base(a), y = base(b), z = base(c);
    return x < 0 || y < 0 || z < 0 ? -1 : x * 16 + y * 4 + z;
}
inline char complement(char c) {
    switch (c) {
    case 'A':
        return 'T';
    case 'C':
        return 'G';
    case 'G':
        return 'C';
    case 'T':
        return 'A';
    default:
        return c;
    }
}
struct Table {
    const char* aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
    std::array<std::array<int, 4>, 64> total{}, same{};
    Table() {
        for (int q = 0; q < 64; ++q)
            if (aa[q] != '*')
                for (int t = 0; t < 64; ++t)
                    if (aa[t] != '*') {
                        int d = 0;
                        for (int shift : {0, 2, 4})
                            d += ((q >> shift) & 3) != ((t >> shift) & 3);
                        ++total[q][d];
                        same[q][d] += aa[q] == aa[t];
                    }
    }
};
inline const Table& table() {
    static const Table t;
    return t;
}
inline std::array<double, 64> synonymous_probabilities(double rho) {
    std::array<double, 4> terms;
    for (int d = 0; d < 4; ++d)
        terms[d] = std::pow(rho, 3 - d) * std::pow((1 - rho) / 3, d);
    std::array<double, 64> out{};
    const auto& t = table();
    for (int q = 0; q < 64; ++q)
        if (t.aa[q] != '*') {
            double numerator = 0, denominator = 0;
            for (int d = 0; d < 4; ++d) {
                numerator += t.same[q][d] * terms[d];
                denominator += t.total[q][d] * terms[d];
            }
            out[q] = numerator / denominator;
        }
    return out;
}
struct Counts {
    std::array<i64, 128> count{};
    std::array<int, 128> order{};
    std::size_t used = 0;
    void add(int c, bool same) {
        int key = 2 * c + int(same);
        if (!count[key])
            order[used++] = key;
        ++count[key];
    }
};
struct Direction {
    i64 codons = 0, matching = 0, identical = 0;
    double rho = 0, forward = -std::numeric_limits<double>::infinity(), backward = forward,
           score = forward;
};
inline double logmean(const std::array<double, 3>& v) {
    double top = *std::max_element(v.begin(), v.end()), sum = 0;
    for (double x : v)
        sum += std::exp(x - top);
    return top + std::log(sum / 3);
}
inline Direction score_codons(const std::vector<std::pair<int, int>>& pairs, bool reverse) {
    Direction out;
    Counts forward, backward;
    const auto& t = table();
    for (auto [a, b] : pairs) {
        if (reverse) {
            a = reverse_codon(a);
            b = reverse_codon(b);
        }
        if (t.aa[a] == '*' || t.aa[b] == '*')
            continue;
        ++out.codons;
        bool same = t.aa[a] == t.aa[b];
        out.identical += same;
        for (int shift : {0, 2, 4})
            out.matching += ((a >> shift) & 3) == ((b >> shift) & 3);
        forward.add(a, same);
        backward.add(b, same);
    }
    if (!out.codons)
        return out;
    out.rho = (double(out.matching) + .5) / (3. * double(out.codons) + 1.);
    auto probabilities = synonymous_probabilities(out.rho);
    auto direction = [&](const Counts& counts) {
        std::array<double, 3> scores{};
        int i = 0;
        for (double omega : {.125, .25, .5}) {
            double score = 0;
            for (std::size_t j = 0; j < counts.used; ++j) {
                int key = counts.order[j], c = key / 2;
                bool same = key % 2;
                score += double(counts.count[key]) *
                         ((same ? 0. : std::log(omega)) -
                          std::log(probabilities[c] + omega * (1 - probabilities[c])));
            }
            scores[i++] = score;
        }
        return logmean(scores);
    };
    out.forward = direction(forward);
    out.backward = direction(backward);
    out.score = std::min(out.forward, out.backward);
    return out;
}
struct PathScore {
    Direction positive, negative;
    double score = -std::numeric_limits<double>::infinity();
};
struct Workspace {
    std::vector<i64> mapping;
    std::vector<std::pair<int, int>> pairs;
};
template <class Path> inline bool whole_frame_gaps(const Path& p) {
    i64 n = 0;
    for (char c : p.cigar) {
        if (c >= '0' && c <= '9') {
            require(n <= (std::numeric_limits<i64>::max() - (c - '0')) / 10,
                    "coding CIGAR overflow");
            n = 10 * n + c - '0';
            continue;
        }
        require(n > 0 && (c == 'M' || c == '=' || c == 'X' || c == 'I' || c == 'D'),
                "invalid coding CIGAR");
        if ((c == 'I' || c == 'D') && n % 3)
            return false;
        n = 0;
    }
    require(n == 0, "truncated coding CIGAR");
    return true;
}
template <class Path>
inline PathScore score_path(const std::string& q, const std::string& t, const Path& p,
                            Workspace& work) {
    require(p.qs >= 0 && p.qe > p.qs && p.ts >= 0 && p.te > p.ts &&
                std::uint64_t(p.qe) <= q.size() && std::uint64_t(p.te) <= t.size(),
            "coding path outside sequence");
    const auto nq = p.qe - p.qs, nt = p.te - p.ts;
    work.mapping.assign(std::size_t(nq), -1);
    work.pairs.clear();
    i64 x = 0, y = 0, n = 0;
    for (char c : p.cigar) {
        if (c >= '0' && c <= '9') {
            require(n <= (std::numeric_limits<i64>::max() - (c - '0')) / 10,
                    "coding CIGAR overflow");
            n = 10 * n + c - '0';
            continue;
        }
        require(n > 0 && (c == 'M' || c == '=' || c == 'X' || c == 'I' || c == 'D'),
                "invalid coding CIGAR");
        require((c == 'D' || n <= nq - x) && (c == 'I' || n <= nt - y),
                "coding CIGAR outside span");
        if (c != 'I' && c != 'D')
            for (i64 j = 0; j < n; ++j)
                work.mapping[std::size_t(x + j)] = p.reverse ? p.te - 1 - (y + j) : p.ts + (y + j);
        if (c != 'D')
            x += n;
        if (c != 'I')
            y += n;
        n = 0;
    }
    require(n == 0 && x == nq && y == nt, "coding CIGAR span mismatch");
    int step = p.reverse ? -1 : 1;
    for (i64 i = 0; i + 2 < nq; i += 3) {
        auto a = work.mapping[std::size_t(i)], b = work.mapping[std::size_t(i + 1)],
             c = work.mapping[std::size_t(i + 2)];
        if (a < 0 || b < 0 || c < 0 || b - a != step || c - b != step)
            continue;
        int qc = codon(q[std::size_t(p.qs + i)], q[std::size_t(p.qs + i + 1)],
                       q[std::size_t(p.qs + i + 2)]);
        char u = t[std::size_t(a)], v = t[std::size_t(b)], w = t[std::size_t(c)];
        if (p.reverse) {
            u = complement(u);
            v = complement(v);
            w = complement(w);
        }
        int tc = codon(u, v, w);
        if (qc >= 0 && tc >= 0)
            work.pairs.push_back({qc, tc});
    }
    PathScore out;
    out.positive = score_codons(work.pairs, false);
    out.negative = score_codons(work.pairs, true);
    out.score = std::max(out.positive.score, out.negative.score) - std::log(2.);
    return out;
}
inline bool translated_source(const std::string& id) {
    return id.compare(0, 11, "translated-") == 0 || id.find("-aa-") != std::string::npos;
}
}  // namespace lia_synonymous
