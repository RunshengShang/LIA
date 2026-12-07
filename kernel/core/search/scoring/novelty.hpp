#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <unordered_set>
#include <vector>

namespace lia_native {
struct Path {
    std::int64_t qs, qe, ts, te;
    bool reverse;
    std::string cigar;
};
struct Column {
    std::int64_t q, t;
    char op;
    bool operator==(const Column& b) const {
        return q == b.q && t == b.t && op == b.op;
    }
};
struct ColumnHash {
    std::size_t operator()(const Column& c) const {
        auto mix = [](std::uint64_t x) {
            x ^= x >> 30;
            x *= 0xbf58476d1ce4e5b9ULL;
            x ^= x >> 27;
            x *= 0x94d049bb133111ebULL;
            return x ^ (x >> 31);
        };
        return mix(c.q) ^ mix(c.t + 0x9e3779b97f4a7c15ULL) ^ mix(c.op);
    }
};
inline bool paired(char c) {
    return c == '=' || c == 'X' || c == 'M';
}
inline std::vector<Column> columns(const Path& p) {
    std::vector<Column> out;
    auto q = p.qs, t = p.reverse ? p.te - 1 : p.ts;
    int step = p.reverse ? -1 : 1;
    for (std::size_t i = 0; i < p.cigar.size();) {
        if (p.cigar[i] < '0' || p.cigar[i] > '9') {
            ++i;
            continue;
        }
        std::int64_t n = 0;
        while (i < p.cigar.size() && p.cigar[i] >= '0' && p.cigar[i] <= '9') {
            int d = p.cigar[i++] - '0';
            if (n > (std::numeric_limits<std::int64_t>::max() - d) / 10)
                throw std::overflow_error("CIGAR length overflow");
            n = n * 10 + d;
        }
        if (i == p.cigar.size())
            break;
        char op = p.cigar[i++];
        if (!paired(op) && op != 'I' && op != 'D')
            continue;
        for (std::int64_t k = 0; k < n; ++k) {
            out.push_back({q, t, op});
            q += op != 'D';
            t += step * (op != 'I');
        }
    }
    return out;
}
inline char sequence_at(std::string_view s, std::int64_t i) {
    if (i < 0)
        i += s.size();
    if (i < 0 || static_cast<std::uint64_t>(i) >= s.size())
        throw std::out_of_range("Sequence coordinate out of bounds");
    return s[i];
}
inline double nucleotide_score(std::string_view q, std::string_view t, const Column& c,
                               bool reverse, double match, double mismatch) {
    char a = sequence_at(q, c.q), b = sequence_at(t, c.t);
    if (reverse)
        switch (b) {
        case 'A':
            b = 'T';
            break;
        case 'C':
            b = 'G';
            break;
        case 'G':
            b = 'C';
            break;
        case 'T':
            b = 'A';
            break;
        }
    auto base = [](char x) { return x == 'A' || x == 'C' || x == 'G' || x == 'T'; };
    return base(a) && base(b) ? (a == b ? match : mismatch)
                              : -std::numeric_limits<double>::infinity();
}
inline double column_score(std::string_view q, std::string_view t, const std::vector<Column>& cs,
                           bool reverse, double match, double mismatch) {
    double score = 0.;
    char previous = 0;
    for (auto c : cs) {
        if (paired(c.op)) {
            double v = nucleotide_score(q, t, c, reverse, match, mismatch);
            if (!std::isfinite(v))
                return v;
            score += v;
        } else
            score -= previous == c.op ? .5 : 2.;
        previous = c.op;
    }
    return score;
}
inline void trim(const std::vector<Column>& cs, std::size_t& a, std::size_t& b) {
    while (a < b && !paired(cs[a].op))
        ++a;
    while (a < b && !paired(cs[b - 1].op))
        --b;
}
inline Path from_columns(const std::vector<Column>& cs, std::size_t a, std::size_t b,
                         bool reverse) {
    Path p{INT64_MAX, INT64_MIN, INT64_MAX, INT64_MIN, reverse, {}};
    char previous = 0;
    std::int64_t n = 0;
    for (std::size_t i = a; i < b; ++i) {
        auto c = cs[i];
        if (c.op != 'D') {
            p.qs = std::min(p.qs, c.q);
            p.qe = std::max(p.qe, c.q + 1);
        }
        if (c.op != 'I') {
            p.ts = std::min(p.ts, c.t);
            p.te = std::max(p.te, c.t + 1);
        }
        if (previous == c.op)
            ++n;
        else {
            if (n)
                p.cigar += std::to_string(n) + previous;
            previous = c.op;
            n = 1;
        }
    }
    if (n)
        p.cigar += std::to_string(n) + previous;
    return p;
}
struct Excursion {
    std::size_t start, end;
    double score;
};
struct NovelHit {
    std::size_t source;
    double score, rival;
    std::vector<Excursion> runs;
    std::vector<Path> parts;
};

// Both existing novelty policies, preserving scalar FP order and all rivals.
// Paths are expanded once per invocation, not once per rival comparison.
inline std::vector<NovelHit> discover_novel(std::string_view q, std::string_view t,
                                            const std::vector<Path>& old,
                                            const std::vector<Path>& raw, bool continuous,
                                            double match, double mismatch, double threshold,
                                            double margin, double deficit) {
    std::unordered_set<std::int64_t> usedq, usedt;
    for (const auto& p : old)
        for (auto c : columns(p))
            if (paired(c.op)) {
                usedq.insert(c.q);
                usedt.insert(c.t);
            }
    std::vector<std::vector<Column>> expanded;
    expanded.reserve(raw.size());
    for (const auto& p : raw)
        expanded.push_back(columns(p));
    std::vector<NovelHit> hits;
    for (std::size_t index = 0; index < raw.size(); ++index) {
        const auto& p = raw[index];
        const auto& cs = expanded[index];
        auto novel = [&](const Column& c) {
            return !paired(c.op) || (!usedq.count(c.q) && !usedt.count(c.t));
        };
        std::vector<Column> retained;
        std::vector<Excursion> runs;
        double v = 0.;
        if (continuous) {
            std::size_t start = 0, end = 0;
            double running = 0., best = 0.;
            char previous = 0;
            auto emit = [&]() { runs.push_back({start, end, best}); };
            for (std::size_t i = 0; i < cs.size(); ++i) {
                auto c = cs[i];
                double inc =
                    paired(c.op)
                        ? (novel(c) ? nucleotide_score(q, t, c, p.reverse, match, mismatch) : 0.)
                        : (previous == c.op ? -.5 : -2.);
                previous = c.op;
                running += inc;
                if (running > best) {
                    best = running;
                    end = i + 1;
                }
                if (running <= 0. || best - running > deficit) {
                    if (best > 0.)
                        emit();
                    start = i + 1;
                    running = best = 0.;
                    end = start;
                    previous = 0;
                }
            }
            if (best > 0.)
                emit();
            for (auto run : runs) {
                v += run.score;
                for (auto i = run.start; i < run.end; ++i)
                    if (novel(cs[i]))
                        retained.push_back(cs[i]);
            }
        } else {
            std::vector<Column> available;
            for (auto c : cs)
                if (novel(c))
                    available.push_back(c);
            for (std::size_t i = 0; i < available.size(); i += 64) {
                auto end = std::min(i + 64, available.size());
                std::vector<Column> chunk(available.begin() + i, available.begin() + end);
                if (column_score(q, t, chunk, p.reverse, match, mismatch) > 0.)
                    retained.insert(retained.end(), chunk.begin(), chunk.end());
            }
            v = column_score(q, t, retained, p.reverse, match, mismatch);
        }
        if (v < threshold)
            continue;
        std::array<std::size_t, 256> counts{};
        std::vector<unsigned char> order;
        std::size_t total = 0;
        std::unordered_set<std::int64_t> wanted;
        for (auto c : retained)
            if (paired(c.op)) {
                auto base = static_cast<unsigned char>(sequence_at(q, c.q));
                if (!counts[base])
                    order.push_back(base);
                ++counts[base];
                ++total;
                wanted.insert(c.q);
            }
        if (!total)
            continue;
        double entropy = 0.;
        for (auto base : order) {
            double f = double(counts[base]) / total;
            entropy += f * std::log2(f);
        }
        entropy = -entropy;
        if (entropy < 1.2)
            continue;
        double rival = -std::numeric_limits<double>::infinity();
        for (std::size_t other_index = 0; other_index < raw.size(); ++other_index) {
            const auto& other = raw[other_index];
            if (other.ts < p.te && p.ts < other.te)
                continue;
            if (other.qs > p.qs || other.qe < p.qe)
                continue;
            const auto& oc = expanded[other_index];
            std::size_t a = 0, b = oc.size();
            while (a < b && oc[a].q < p.qs)
                ++a;
            while (a < b && oc[b - 1].q >= p.qe)
                --b;
            trim(oc, a, b);
            if (a == b)
                continue;
            if (oc[a].q != p.qs || oc[b - 1].q + 1 != p.qe)
                continue;
            std::vector<Column> filtered;
            for (auto i = a; i < b; ++i)
                if (wanted.count(oc[i].q))
                    filtered.push_back(oc[i]);
            rival = std::max(rival, column_score(q, t, filtered, other.reverse, match, mismatch));
        }
        if (rival >= v - margin)
            continue;
        std::unordered_set<Column, ColumnHash> keep(retained.begin(), retained.end());
        NovelHit hit{index, v, rival, std::move(runs), {}};
        std::size_t begin = 0;
        auto emit = [&](std::size_t end) {
            auto a = begin, b = end;
            trim(cs, a, b);
            if (a < b)
                hit.parts.push_back(from_columns(cs, a, b, p.reverse));
        };
        for (std::size_t i = 0; i < cs.size(); ++i)
            if (!keep.count(cs[i])) {
                emit(i);
                begin = i + 1;
            }
        emit(cs.size());
        hits.push_back(std::move(hit));
    }
    return hits;
}
}  // namespace lia_native
