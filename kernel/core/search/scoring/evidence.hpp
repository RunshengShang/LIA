#pragma once
#include <scoring/novelty.hpp>
#include <scoring/positive_lgamma.hpp>
#include <unordered_map>
#include <map>
#include <cstdlib>

namespace lia_native {
template <std::size_t N> struct OrderedCounts {
    std::array<std::int64_t, N> values{};
    // There are at most N observed symbols. Keep their first-appearance
    // order (and therefore floating-point summation order) without a heap.
    struct Order {
        std::array<std::size_t, N> data{};
        std::size_t count = 0;
        void push_back(std::size_t x) {
            data[count++] = x;
        }
        const std::size_t* begin() const {
            return data.data();
        }
        const std::size_t* end() const {
            return data.data() + count;
        }
    } order;
    std::int64_t total = 0;
    void add(std::size_t key) {
        if (!values[key])
            order.push_back(key);
        ++values[key];
        ++total;
    }
};
struct GammaCache {
    std::unordered_map<double, double> values;
    double operator()(double x) {
        auto found = values.find(x);
        if (found != values.end())
            return found->second;
        double v = positive_lgamma(x);
        values.emplace(x, v);
        return v;
    }
};
template <std::size_t N>
inline double dirichlet(const OrderedCounts<N>& counts, int alphabet, GammaCache& gamma) {
    double sum = 0.;
    for (auto key : counts.order)
        sum += gamma(counts.values[key] + .5) - gamma(.5);
    return gamma(alphabet * .5) - gamma(counts.total + alphabet * .5) + sum;
}
inline int base_id(char c) {
    switch (c) {
    case 'A':
        return 0;
    case 'C':
        return 1;
    case 'G':
        return 2;
    case 'T':
        return 3;
    default:
        return -1;
    }
}
inline double logsum(const std::vector<double>& values) {
    double top = *std::max_element(values.begin(), values.end()), sum = 0.;
    for (double v : values)
        sum += std::exp(v - top);
    return top + std::log(sum);
}
inline double null_log(std::string_view s, bool iid) {
    OrderedCounts<16> counts;
    std::array<std::int64_t, 4> rows{};
    for (std::size_t i = iid ? 0 : 1; i < s.size(); ++i) {
        auto b = base_id(s[i]);
        if (iid)
            counts.add(b);
        else {
            auto a = base_id(s[i - 1]);
            ++rows[a];
            counts.add(4 * a + b);
        }
    }
    double result = 0.;
    for (auto key : counts.order) {
        double c = counts.values[key];
        result += c * std::log(c / (iid ? double(s.size()) : double(rows[key / 4])));
    }
    return result;
}
struct Evidence {
    bool valid = false;
    std::string reason;
    std::int64_t paired = 0, matching = 0, opportunities = 0;
    double alternative = 0., null_upper = 0., prior = 0., weighted = 0.;
};
inline double background_score(std::string_view query, std::string_view target, std::int64_t start,
                               std::int64_t end, std::string_view normalized, bool target_axis,
                               bool iid);
inline bool prepare_evidence_spans(std::string_view query, std::string_view target, const Path& p,
                                   std::string& owned_q, std::string& owned_t, std::string_view& q,
                                   std::string_view& t);
inline Evidence score_evidence_uncached(std::string_view query, std::string_view target,
                                        const Path& p, GammaCache& gamma, bool iid = false) {
    if (p.qs < 0 || p.qe <= p.qs || p.ts < 0 || p.te <= p.ts ||
        std::uint64_t(p.qe) > query.size() || std::uint64_t(p.te) > target.size())
        throw std::invalid_argument("path does not consume positive in-bounds substrings");
    std::string owned_q, owned_t;
    std::string_view q, t;
    Evidence result;
    if (!prepare_evidence_spans(query, target, p, owned_q, owned_t, q, t)) {
        result.reason = "non_ACGT_in_consumed_substring";
        return result;
    }
    OrderedCounts<4> equal, insert, erase;
    OrderedCounts<16> unequal;
    std::vector<std::pair<int, std::int64_t>> runs;
    std::size_t qi = 0, ti = 0;
    for (std::size_t i = 0; i < p.cigar.size();) {
        std::int64_t n = 0;
        while (i < p.cigar.size() && p.cigar[i] >= '0' && p.cigar[i] <= '9') {
            int digit = p.cigar[i++] - '0';
            if (n > (INT64_MAX - digit) / 10)
                throw std::overflow_error("CIGAR overflow");
            n = 10 * n + digit;
        }
        if (n <= 0 || i == p.cigar.size())
            throw std::invalid_argument("Invalid evidence CIGAR");
        char op = p.cigar[i++];
        int state = paired(op) ? 0 : op == 'I' ? 1 : op == 'D' ? 2 : -1;
        if (state < 0)
            throw std::invalid_argument("Invalid evidence operation");
        if (!runs.empty() && runs.back().first == state)
            runs.back().second += n;
        else
            runs.push_back({state, n});
        if ((state != 2 && qi + n > q.size()) || (state != 1 && ti + n > t.size()))
            throw std::invalid_argument("Evidence CIGAR exceeds sequence");
        for (std::int64_t j = 0; j < n; ++j) {
            int a = state == 2 ? 0 : base_id(q[qi + j]),
                b = state == 1 ? 0 : base_id(t[p.reverse ? t.size() - 1 - ti - j : ti + j]);
            if (p.reverse && state != 1)
                b = 3 - b;
            if (state == 0) {
                if (a == b)
                    equal.add(a);
                else
                    unequal.add(4 * a + b);
            } else if (state == 1)
                insert.add(a);
            else
                erase.add(b);
        }
        if (state != 2)
            qi += n;
        if (state != 1)
            ti += n;
    }
    if (qi != q.size() || ti != t.size())
        throw std::invalid_argument("Evidence CIGAR span mismatch");
    result.paired = equal.total + unequal.total;
    result.matching = equal.total;
    if (!result.paired) {
        result.reason = "no_paired_bases";
        return result;
    }
    double log4 = std::log(4.), log12 = std::log(12.);
    auto gaps = insert.total + erase.total;
    double uniform = -equal.total * log4 - unequal.total * log12 - gaps * log4;
    double adaptive = dirichlet(equal, 4, gamma) - unequal.total * log12 - gaps * log4;
    double all = dirichlet(equal, 4, gamma) + dirichlet(unequal, 12, gamma) +
                 dirichlet(insert, 4, gamma) + dirichlet(erase, 4, gamma);
    std::vector<double> components;
    for (double rho : {.55, .70, .85, .95})
        for (double emission : {uniform, adaptive, all})
            components.push_back(equal.total * std::log(rho) + unequal.total * std::log1p(-rho) +
                                 emission);
    result.alternative = logsum(components) - log12;
    result.null_upper = background_score(query, target, p.qs, p.qe, q, false, iid) +
                        background_score(query, target, p.ts, p.te, t, true, iid);
    const double start[3] = {.98, .01, .01},
                 transition[3][3] = {{.96, .015, .015}, {.285, .70, .005}, {.285, .005, .70}};
    auto prior = [&](bool reverse) {
        double value = 0.;
        int previous = -1;
        for (std::size_t i = 0; i < runs.size(); ++i) {
            auto [state, n] = runs[reverse ? runs.size() - 1 - i : i];
            value += std::log(previous < 0 ? start[state] : transition[previous][state]);
            value += (n - 1) * std::log(transition[state][state]);
            previous = state;
        }
        return value + std::log(.01);
    };
    result.prior = logsum({prior(false), prior(true)}) - std::log(2.);
    if (query.size() > std::uint64_t(INT64_MAX) / 2 / target.size())
        throw std::overflow_error("Evidence opportunities overflow");
    result.opportunities = 2 * query.size() * target.size();
    result.weighted = result.alternative - result.null_upper + result.prior -
                      std::log(double(result.opportunities));
    result.valid = true;
    return result;
}
// Scoped to one immutable FASTA pair, never shared across analyses or threads.
// The uncached public path remains available outside the pipeline scope.
struct EvidenceMemo {
    using Key =
        std::tuple<std::int64_t, std::int64_t, std::int64_t, std::int64_t, bool, bool, std::string>;
    struct BackgroundEntry {
        std::int64_t start = -1, end = 0;
        double value = 0.;
        bool iid = false;
    };
    // Direct mapped: collisions evict only an optimization, never alter a value.
    // Allocate lazily and cap storage independently of FASTA length/path count.
    std::array<std::vector<BackgroundEntry>, 2> background;
    std::size_t background_hits = 0, background_misses = 0;
    bool background_enabled = std::getenv("LIA_NO_BACKGROUND_CACHE") == nullptr;
    double background_value(std::int64_t start, std::int64_t end, std::string_view text,
                            bool target_axis, bool iid) {
        auto& slots = background[target_axis];
        if (slots.empty())
            slots.resize(4096);
        auto h = std::uint64_t(start) * 0x9e3779b97f4a7c15ULL ^
                 std::uint64_t(end) * 0xbf58476d1ce4e5b9ULL ^ std::uint64_t(iid);
        h ^= h >> 32;
        auto& e = slots[h & 4095];
        if (e.start == start && e.end == end && e.iid == iid) {
            ++background_hits;
            return e.value;
        }
        ++background_misses;
        const double v = null_log(text, iid);
        e = {start, end, v, iid};
        return v;
    }
    // This scope owns immutable input identities. Normalize each axis at most
    // once, and index invalid positions once; consumed spans retain the same
    // validity rule even when other parts of the FASTA contain ambiguity.
    struct NormalizedAxis {
        std::string text;
        std::vector<std::size_t> invalid;
        bool ready = false;
        void prepare(std::string_view source) {
            if (ready)
                return;
            text.assign(source.data(), source.size());
            for (std::size_t i = 0; i < text.size(); ++i) {
                auto& c = text[i];
                if (c >= 'a' && c <= 'z')
                    c -= 32;
                if (base_id(c) < 0)
                    invalid.push_back(i);
            }
            ready = true;
        }
        bool span(std::int64_t start, std::int64_t end, std::string_view& view) const {
            auto found = std::lower_bound(invalid.begin(), invalid.end(), std::size_t(start));
            if (found != invalid.end() && *found < std::size_t(end))
                return false;
            view = std::string_view(text).substr(start, end - start);
            return true;
        }
    };
    std::array<NormalizedAxis, 2> normalized;
    bool normalized_enabled = std::getenv("LIA_NO_NORMALIZED_EVIDENCE") == nullptr;
    std::string_view query, target;
    std::map<Key, Evidence> scores;
    std::size_t cigar_bytes = 0, hits = 0, misses = 0;
    bool enabled = std::getenv("LIA_NO_EVIDENCE_CACHE") == nullptr;
    EvidenceMemo* previous;
    inline static thread_local EvidenceMemo* active = nullptr;
    EvidenceMemo(std::string_view q, std::string_view t) : query(q), target(t), previous(active) {
        active = this;
    }
    ~EvidenceMemo() {
        active = previous;
    }
    EvidenceMemo(const EvidenceMemo&) = delete;
    EvidenceMemo& operator=(const EvidenceMemo&) = delete;
    bool owns(std::string_view q, std::string_view t) const {
        return enabled && q.data() == query.data() && q.size() == query.size() &&
               t.data() == target.data() && t.size() == target.size();
    }
};
inline bool prepare_evidence_spans(std::string_view query, std::string_view target, const Path& p,
                                   std::string& owned_q, std::string& owned_t, std::string_view& q,
                                   std::string_view& t) {
    auto* memo = EvidenceMemo::active;
    if (memo && memo->owns(query, target) && memo->normalized_enabled) {
        memo->normalized[0].prepare(query);
        if (!memo->normalized[0].span(p.qs, p.qe, q))
            return false;
        memo->normalized[1].prepare(target);
        return memo->normalized[1].span(p.ts, p.te, t);
    }
    owned_q.assign(query.substr(p.qs, p.qe - p.qs));
    owned_t.assign(target.substr(p.ts, p.te - p.ts));
    for (auto* text : {&owned_q, &owned_t})
        for (char& c : *text) {
            if (c >= 'a' && c <= 'z')
                c -= 32;
            if (base_id(c) < 0)
                return false;
        }
    q = owned_q;
    t = owned_t;
    return true;
}
inline double background_score(std::string_view query, std::string_view target, std::int64_t start,
                               std::int64_t end, std::string_view normalized, bool target_axis,
                               bool iid) {
    auto* memo = EvidenceMemo::active;
    if (!memo || !memo->owns(query, target) || !memo->background_enabled)
        return null_log(normalized, iid);
    return memo->background_value(start, end, normalized, target_axis, iid);
}
inline Evidence score_evidence(std::string_view query, std::string_view target, const Path& p,
                               GammaCache& gamma, bool iid = false) {
    auto* memo = EvidenceMemo::active;
    if (!memo || !memo->owns(query, target))
        return score_evidence_uncached(query, target, p, gamma, iid);
    EvidenceMemo::Key key{p.qs, p.qe, p.ts, p.te, p.reverse, iid, p.cigar};
    auto found = memo->scores.find(key);
    if (found != memo->scores.end()) {
        ++memo->hits;
        return found->second;
    }
    ++memo->misses;
    auto result = score_evidence_uncached(query, target, p, gamma, iid);
    // Bound retained memory. Eviction changes performance only, never scoring.
    if (memo->scores.size() >= 32768 || p.cigar.size() > 4194304 - memo->cigar_bytes) {
        memo->scores.clear();
        memo->cigar_bytes = 0;
    }
    if (p.cigar.size() <= 4194304) {
        memo->scores.emplace(std::move(key), result);
        memo->cigar_bytes += p.cigar.size();
    }
    return result;
}

}  // namespace lia_native
