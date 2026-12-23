// C++17 alignment kernels (compiled without fast-math).
#include <engine/thread_object.hpp>
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <cstdlib>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

using i64 = int64_t;
using u64 = uint64_t;
static LIA_THREAD_OBJECT(error_message, std::string{});
#define CATCH_RETURN(v)                                                                            \
    catch (const std::exception& e) {                                                              \
        error_message = e.what();                                                                  \
        return v;                                                                                  \
    }                                                                                              \
    catch (...) {                                                                                  \
        error_message = "unknown native exception";                                                \
        return v;                                                                                  \
    }
static void require(bool ok, const char* s) {
    if (!ok)
        throw std::invalid_argument(s);
}
static int base(char c) {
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
static char upper(char c) {
    return c >= 'a' && c <= 'z' ? c - 32 : c;
}
static char complement(char c) {
    int b = base(c);
    return b < 0 ? 'N' : "TGCA"[b];
}
static char aa_scalar(char a, char b, char c) {
    auto id = [](char x) {
        switch (x) {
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
    };
    int x = id(a), y = id(b), z = id(c);
    return x < 0 || y < 0 || z < 0
               ? 0
               : "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"[16 * x + 4 * y +
                                                                                    z];
}
static int aa_id_scalar(char c) {
    static constexpr char alphabet[] = "ACDEFGHIKLMNPQRSTVWY";
    auto p = std::strchr(alphabet, c);
    return p ? int(p - alphabet) : -1;
}
#include <kernels/translated_codon_table.inc>
static const bool translated_codon_table_enabled =
    std::getenv("LIA_NO_TRANSLATED_CODON_TABLE") == nullptr;
static inline char aa(char a, char b, char c) {
    return translated_codon_table_enabled ? aa_lookup(a, b, c) : aa_scalar(a, b, c);
}
static inline int aa_id(char c) {
    return translated_codon_table_enabled ? aa_id_lookup(c) : aa_id_scalar(c);
}
struct Occ {
    i64 start, end;
    int32_t strand, frame;
};
struct AARecord {
    u64 key;
    Occ seed;
    u64 counts[5];
};
struct AAState {
    std::string seq[2];
    i64 pos = 0, valid = 0;
    int strand = 0, frame = 0, k;
    u64 key = 0, mask;
    u64 counts[5] = {};
    AAState(const char* s, i64 n, int k_) : k(k_) {
        require(n >= 0 && n < std::numeric_limits<i64>::max() / 4 && k >= 1 && k <= 12,
                "AA native width/length");
        seq[0].assign(s, size_t(n));
        seq[1].resize(size_t(n));
        for (i64 i = 0; i < n; ++i) {
            char c = s[n - 1 - i];
            seq[1][i] = base(c) < 0 ? c : complement(c);
        }
        mask = (u64(1) << (5 * k)) - 1;
    }
    bool next(u64& word, Occ& out) {
        i64 n = i64(seq[0].size());
        while (strand < 2) {
            while (frame < 3) {
                while (pos < n - 2) {
                    i64 p = pos;
                    pos += 3;
                    ++counts[0];
                    char c = aa(seq[strand][p], seq[strand][p + 1], seq[strand][p + 2]);
                    if (!c || c == '*') {
                        counts[c == '*' ? 2 : 3]++;
                        key = valid = 0;
                        continue;
                    }
                    ++counts[1];
                    key = ((key << 5) | u64(aa_id(c))) & mask;
                    ++valid;
                    if (valid < k)
                        continue;
                    ++counts[4];
                    i64 begin = p + 3 - 3 * k, end = p + 3;
                    out = {strand ? n - end : begin, strand ? n - begin : end, strand, frame};
                    word = key;
                    return true;
                }
                ++frame;
                pos = frame;
                key = valid = 0;
            }
            ++strand;
            frame = 0;
            pos = 0;
            key = valid = 0;
        }
        return false;
    }
};
struct Entry {
    u64 count = 0;
    std::vector<Occ> positions;
    void add(const Occ& o, u64 cap) {
        ++count;
        if (count <= cap)
            positions.push_back(o);
        else if (count == cap + 1)
            std::vector<Occ>().swap(positions);
    }
};
struct IndexRow {
    u64 key, own_count, other_count, own_offset, other_offset;
};
struct PairIndex {
    std::vector<IndexRow> rows;
    std::vector<Occ> occurrences;
    u64 counts[10] = {}, stats[5] = {};
    std::vector<uint32_t> positions;
    int seed_span = 0;
    void allocate_positions(size_t count, i64 n, i64 m, int k) {
        if (n <= INT64_C(0x1fffffff) && m <= INT64_C(0x1fffffff)) {
            seed_span = 3 * k;
            positions.resize(count);
        } else
            occurrences.resize(count);
    }
    void set_position(size_t i, Occ p) {
        if (seed_span)
            positions[i] = (uint32_t(p.start) << 3) | (uint32_t(p.strand) << 2) | uint32_t(p.frame);
        else
            occurrences[i] = p;
    }
    Occ position(size_t i) const {
        if (!seed_span)
            return occurrences[i];
        uint32_t word = positions[i];
        i64 start = word >> 3;
        return {start, start + seed_span, int32_t((word >> 2) & 1), int32_t(word & 3)};
    }
    void materialize() {
        if (!seed_span)
            return;
        occurrences.resize(positions.size());
        for (size_t i = 0; i < positions.size(); ++i)
            occurrences[i] = position(i);
        seed_span = 0;
        std::vector<uint32_t>().swap(positions);
    }
};
static PairIndex* make_index(const char* a, i64 n, const char* b, i64 m, int k, u64 cap,
                             bool spaced) {
    require(cap > 0 && cap < std::numeric_limits<u64>::max(), "occurrence cap");
    auto result = new PairIndex();
    try {
        std::unordered_map<u64, Entry> own, other;
        auto scan = [&](const char* s, i64 len, bool second) {
            AAState scanner(s, len, k);
            u64 key;
            Occ o;
            while (scanner.next(key, o)) {
                int shapes = spaced ? 2 : 1;
                for (int shape = 0; shape < shapes; ++shape) {
                    u64 w = key;
                    if (spaced) {
                        static const int offsets[2][4] = {{0, 1, 3, 6}, {0, 2, 4, 6}};
                        w = 0;
                        for (int p : offsets[shape])
                            w = (w << 5) | ((key >> (5 * (6 - p))) & 31);
                        w |= u64(shape) << 20;
                    }
                    if (second) {
                        ++result->stats[1];
                        if (own.find(w) == own.end())
                            continue;
                        ++result->stats[2];
                        other[w].add(o, cap);
                    } else {
                        ++result->stats[0];
                        own[w].add(o, cap);
                    }
                }
            }
            std::copy(scanner.counts, scanner.counts + 5, result->counts + (second ? 5 : 0));
        };
        scan(a, n, false);
        scan(b, m, true);
        result->stats[3] = own.size();
        for (const auto& kv : own)
            result->stats[4] += kv.second.count > cap;
        // Compute each frequency product once; retain exactly (product, key) order.
        struct KeyCost {
            u64 key;
            __uint128_t cost;
        };
        std::vector<KeyCost> keys;
        keys.reserve(other.size());
        for (const auto& kv : other)
            keys.push_back({kv.first, __uint128_t(own.at(kv.first).count) * kv.second.count});
        std::sort(keys.begin(), keys.end(), [](const KeyCost& x, const KeyCost& y) {
            return x.cost != y.cost ? x.cost < y.cost : x.key < y.key;
        });
        for (const auto& item : keys) {
            u64 key = item.key;
            const auto& x = own.at(key);
            const auto& y = other.at(key);
            u64 a = result->occurrences.size();
            result->occurrences.insert(result->occurrences.end(), x.positions.begin(),
                                       x.positions.end());
            u64 b = result->occurrences.size();
            result->occurrences.insert(result->occurrences.end(), y.positions.begin(),
                                       y.positions.end());
            result->rows.push_back({key, x.count, y.count, a, b});
        }
    } catch (...) {
        delete result;
        throw;
    }
    return result;
}
struct DNARecord {
    i64 pos;
    u64 key;
    i64 orientation;
    double entropy;
};
struct DNAState {
    std::string sequence;
    i64 pos = 0, valid = 0;
    int k;
    bool spaced;
    u64 f = 0, r = 0, mask;
    int counts[4] = {};
    std::vector<double> terms;
    DNAState(const char* s, i64 n, int k_, bool spaced_, const double* terms_)
        : sequence(s, size_t(n)), k(k_), spaced(spaced_) {
        require(n >= 0 && k >= 1 && k <= 32, "DNA native width/length");
        mask = k == 32 ? ~u64(0) : (u64(1) << (2 * k)) - 1;
        terms.assign(terms_, terms_ + (spaced ? 11 : k + 1));
    }
    bool next(DNARecord& o) {
        while (pos < i64(sequence.size())) {
            i64 p = pos++;
            int c = base(sequence[p]);
            if (c < 0) {
                f = r = valid = 0;
                std::fill(counts, counts + 4, 0);
                continue;
            }
            f = ((f << 2) | c) & mask;
            r = (r >> 2) | (u64(3 - c) << (2 * (k - 1)));
            ++counts[c];
            if (valid >= k)
                --counts[base(sequence[p - k])];
            ++valid;
            if (valid < k)
                continue;
            u64 x = f, y = r;
            double sum = 0;
            if (spaced) {
                auto shape = [](u64 v) {
                    return ((v >> 16) << 12) | (((v >> 10) & 15) << 8) | (v & 255);
                };
                x = shape(f);
                y = shape(r);
                int tally[4] = {}, order[4] = {}, used = 0;
                for (int at : {0, 1, 2, 3, 5, 6, 8, 9, 10, 11}) {
                    int b = base(sequence[p - 11 + at]);
                    if (!tally[b])
                        order[used++] = b;
                    ++tally[b];
                }
                for (int j = 0; j < used; ++j)
                    sum += terms[tally[order[j]]];
            } else
                for (int n : counts)
                    if (n)
                        sum += terms[n];
            o = {p - k + 1, (x <= y ? x : y) | (spaced ? u64(1) << 20 : 0), x <= y ? 1 : -1, -sum};
            return true;
        }
        return false;
    }
};
// Remaining physical work is passed as limit; admitted radius is passed separately.
struct Work {
    i64 limit, used, delta[4], order[4], order_count;
    bool charge(int kind, i64 units = 1) {
        if (units > limit - used)
            return false;
        if (!delta[kind])
            order[order_count++] = kind;
        used += units;
        delta[kind] += units;
        return true;
    }
};
struct Codon {
    char dna[3];
    char amino;
};
struct CacheRow {
    i64 pos, slot;
    Codon value;
};
struct Codons {
    std::string seq[2];
    std::unordered_map<i64, Codon> cache[4];
    Codons(const char* q, i64 n, const char* t, i64 m) {
        require(n >= 0 && m >= 0, "codon sequence length");
        seq[0].assign(q, size_t(n));
        seq[1].assign(t, size_t(m));
    }
    bool get(int axis, int strand, i64 pos, Work& w, Codon& out) {
        if (!w.charge(0))
            return false;
        auto& map = cache[2 * axis + strand];
        auto it = map.find(pos);
        if (it != map.end()) {
            out = it->second;
            return true;
        }
        const auto& s = seq[axis];
        if (pos < 0 || s.size() < 3 || u64(pos) > s.size() - 3)
            return false;
        if (!w.charge(1, 3))
            return false;
        for (int i = 0; i < 3; ++i)
            out.dna[i] = strand ? complement(upper(s[s.size() - 1 - pos - i])) : upper(s[pos + i]);
        out.amino = aa(out.dna[0], out.dna[1], out.dna[2]);
        map.emplace(pos, out);
        return true;
    }
};
static std::pair<std::string, i64> extend(Codons& codons, int a, int b, i64 qs, i64 ts,
                                          int direction, i64 radius, i64 band, i64 xdrop, Work& w) {
    std::string qa, ta;
    for (int axis = 0; axis < 2; ++axis) {
        int strand = axis ? b : a;
        i64 start = axis ? ts : qs;
        auto& values = axis ? ta : qa;
        for (i64 i = 0; i < radius; ++i) {
            i64 pos = direction == 1 ? start + 3 * i : start - 3 * (i + 1);
            Codon c;
            if (!codons.get(axis, strand, pos, w, c) || !c.amino || c.amino == '*')
                break;
            values.push_back(c.amino);
        }
    }
    if (qa.empty() || ta.empty() || !w.charge(2))
        return {"", 0};
    constexpr i64 floor = -1000000000;
    struct Row {
        i64 lo;
        std::vector<i64> scores;
        i64 get(i64 j) const {
            return j >= lo && u64(j - lo) < scores.size() ? scores[j - lo] : floor;
        }
    };
    Row previous{0, {0}};
    std::vector<std::pair<i64, std::string>> trace;
    std::string first(1, 0);
    i64 best = 0, bi = 0, bj = 0;
    for (i64 j = 1; j <= std::min({i64(ta.size()), band, xdrop / 4}); ++j) {
        if (!w.charge(2))
            break;
        previous.scores.push_back(-4 * j);
        first.push_back('D');
    }
    trace.push_back({0, std::move(first)});
    bool exhausted = false;
    for (i64 i = 1; i <= i64(qa.size()); ++i) {
        i64 lo = std::max(i64(0), i - band), hi = std::min(i64(ta.size()), i + band);
        Row current{lo, std::vector<i64>(size_t(std::max(i64(0), hi - lo + 1)), floor)};
        std::string tr(current.scores.size(), 0);
        bool any = false;
        for (i64 j = lo; j <= hi; ++j) {
            if (!w.charge(2)) {
                exhausted = true;
                break;
            }
            i64 score = previous.get(j) - 4;
            char op = 'I';
            if (j) {
                i64 deletion = current.get(j - 1) - 4;
                if (deletion >= score) {
                    score = deletion;
                    op = 'D';
                }
                char diagonal = qa[i - 1] == ta[j - 1] ? '=' : 'X';
                i64 value = previous.get(j - 1) + (diagonal == '=' ? 3 : -2);
                if (value >= score) {
                    score = value;
                    op = diagonal;
                }
            }
            if (score < best - xdrop)
                continue;
            current.scores[j - lo] = score;
            tr[j - lo] = op;
            any = true;
            if (score > best) {
                best = score;
                bi = i;
                bj = j;
            }
        }
        trace.push_back({lo, std::move(tr)});
        if (exhausted || !any)
            break;
        previous = std::move(current);
    }
    std::string ops;
    while (bi || bj) {
        const auto& r = trace.at(size_t(bi));
        char op = r.second.at(size_t(bj - r.first));
        require(op != 0, "missing traceback");
        ops.push_back(op);
        bi -= op != 'D';
        bj -= op != 'I';
    }
    std::reverse(ops.begin(), ops.end());
    return {ops, best};
}
static void dp(const i64* q, const i64* t, i64 n, int direction, bool reverse, i64* scores,
               i64* parents) {
    require(n >= 0 && (direction == 1 || direction == -1), "DP arguments");
    int transform = direction * (reverse ? -1 : 1);
    std::vector<i64> order(size_t(n), 0), axes(size_t(n), 0);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](i64 a, i64 b) {
        return q[a] != q[b] ? (reverse ? q[a] > q[b] : q[a] < q[b]) : a < b;
    });
    for (i64 i = 0; i < n; ++i) {
        require(t[i] != std::numeric_limits<i64>::min(), "DP coordinate overflow");
        axes[i] = transform * t[i];
    }
    std::sort(axes.begin(), axes.end());
    axes.erase(std::unique(axes.begin(), axes.end()), axes.end());
    using Item = std::pair<i64, i64>;
    std::vector<Item> tree(axes.size() + 1, {-1, -1});
    auto better = [](Item a, Item b) {
        return a.first > b.first || (a.first == b.first && a.second < b.second);
    };
    std::vector<std::pair<size_t, i64>> pending;
    for (i64 start = 0; start < n;) {
        i64 end = start + 1;
        while (end < n && q[order[end]] == q[order[start]])
            ++end;
        pending.clear();
        for (i64 z = start; z < end; ++z) {
            i64 i = order[z];
            size_t p = std::lower_bound(axes.begin(), axes.end(), transform * t[i]) - axes.begin();
            Item best{0, -1};
            for (size_t k = p; k; k -= k & -k)
                if (better(tree[k], best))
                    best = tree[k];
            scores[i] = best.first + 1;
            parents[i] = best.second;
            pending.push_back({p + 1, i});
        }
        for (auto [p, i] : pending)
            for (; p < tree.size(); p += p & -p)
                if (better({scores[i], i}, tree[p]))
                    tree[p] = {scores[i], i};
        start = end;
    }
}

extern "C" {
const char* lia_error() {
    return error_message.c_str();
}
int lia_abi() {
    return 1;
}
void* lia_aa_new(const char* s, i64 n, int k) {
    try {
        return new AAState(s, n, k);
    }
    CATCH_RETURN(nullptr)
}
i64 lia_aa_next(void* p, AARecord* out, i64 cap, u64* counts) {
    try {
        require(p && cap > 0, "AA batch");
        auto& s = *static_cast<AAState*>(p);
        i64 n = 0;
        while (n < cap && s.next(out[n].key, out[n].seed)) {
            std::copy(s.counts, s.counts + 5, out[n].counts);
            ++n;
        }
        std::copy(s.counts, s.counts + 5, counts);
        return n;
    }
    CATCH_RETURN(-1)
}
void lia_aa_free(void* p) {
    delete static_cast<AAState*>(p);
}
void* lia_index_new(const char* q, i64 n, const char* t, i64 m, int k, u64 cap, int spaced) {
    try {
        return make_index(q, n, t, m, k, cap, spaced);
    }
    CATCH_RETURN(nullptr)
}
int lia_index_view(void* p, const IndexRow** rows, u64* nr, const Occ** occ, u64* no, u64* counts,
                   u64* stats) {
    try {
        require(p, "index handle");
        auto& s = *static_cast<PairIndex*>(p);
        *rows = s.rows.data();
        *nr = s.rows.size();
        s.materialize();
        *occ = s.occurrences.data();
        *no = s.occurrences.size();
        std::copy(s.counts, s.counts + 10, counts);
        std::copy(s.stats, s.stats + 5, stats);
        return 0;
    }
    CATCH_RETURN(-1)
}
void lia_index_free(void* p) {
    delete static_cast<PairIndex*>(p);
}
void* lia_dna_new(const char* s, i64 n, int k, int spaced, const double* terms) {
    try {
        return new DNAState(s, n, k, spaced, terms);
    }
    CATCH_RETURN(nullptr)
}
i64 lia_dna_next(void* p, DNARecord* out, i64 cap) {
    try {
        require(p && cap > 0, "DNA batch");
        auto& s = *static_cast<DNAState*>(p);
        i64 n = 0;
        while (n < cap && s.next(out[n]))
            ++n;
        return n;
    }
    CATCH_RETURN(-1)
}
void lia_dna_free(void* p) {
    delete static_cast<DNAState*>(p);
}
void* lia_codons_new(const char* q, i64 n, const char* t, i64 m) {
    try {
        return new Codons(q, n, t, m);
    }
    CATCH_RETURN(nullptr)
}
void lia_codons_free(void* p) {
    delete static_cast<Codons*>(p);
}
i64 lia_codons_size(void* p) {
    auto& s = *static_cast<Codons*>(p);
    i64 n = 0;
    for (auto& m : s.cache)
        n += m.size();
    return n;
}
i64 lia_codons_dump(void* p, CacheRow* out, i64 cap) {
    try {
        auto& s = *static_cast<Codons*>(p);
        i64 n = 0;
        for (int slot = 0; slot < 4; ++slot)
            for (const auto& kv : s.cache[slot]) {
                require(n < cap, "cache dump capacity");
                out[n++] = {kv.first, slot, kv.second};
            }
        return n;
    }
    CATCH_RETURN(-1)
}
int lia_codon_get(void* p, int axis, int strand, i64 pos, Work* w, Codon* out) {
    try {
        require(p && axis >= 0 && axis < 2 && strand >= 0 && strand < 2, "codon arguments");
        return static_cast<Codons*>(p)->get(axis, strand, pos, *w, *out);
    }
    CATCH_RETURN(-1)
}
i64 lia_extend(void* p, int a, int b, i64 qs, i64 ts, int direction, i64 radius, i64 band,
               i64 xdrop, Work* w, char* out, i64 cap, i64* score) {
    try {
        require(p && a >= 0 && a < 2 && b >= 0 && b < 2 && radius >= 0 && band >= 0 && xdrop >= 0,
                "extension arguments");
        auto r = extend(*static_cast<Codons*>(p), a, b, qs, ts, direction, radius, band, xdrop, *w);
        require(r.first.size() <= u64(cap), "extension output capacity");
        std::memcpy(out, r.first.data(), r.first.size());
        *score = r.second;
        return i64(r.first.size());
    }
    CATCH_RETURN(-1)
}
i64 lia_project(void* p, int a, int b, i64 qs, i64 ts, const char* ops, i64 n, Work* w, char* out,
                i64 cap, i64* ends) {
    try {
        require(p && n >= 0 && n <= cap / 3, "projection arguments");
        auto& s = *static_cast<Codons*>(p);
        i64 written = 0;
        for (i64 i = 0; i < n; ++i) {
            char op = ops[i];
            Codon q{}, t{};
            bool qok = op != 'D' && s.get(0, a, qs, *w, q),
                 tok = op != 'I' && s.get(1, b, ts, *w, t);
            if ((op != 'D' && (!qok || !q.amino || q.amino == '*')) ||
                (op != 'I' && (!tok || !t.amino || t.amino == '*')))
                return -2;
            if (op == '=' || op == 'X') {
                if (!w->charge(3, 3))
                    return -2;
                for (int j = 0; j < 3; ++j)
                    out[written++] = q.dna[j] == t.dna[j] ? '=' : 'X';
            } else
                for (int j = 0; j < 3; ++j)
                    out[written++] = op;
            qs += 3 * (op != 'D');
            ts += 3 * (op != 'I');
        }
        ends[0] = qs;
        ends[1] = ts;
        return written;
    }
    CATCH_RETURN(-1)
}
int lia_dp(const i64* q, const i64* t, i64 n, int direction, int reverse, i64* scores,
           i64* parents) {
    try {
        dp(q, t, n, direction, reverse, scores, parents);
        return 0;
    }
    CATCH_RETURN(-1)
}
}

#include <primitives/rank_kernel.inc>
#include <primitives/geometry_kernel.inc>
#include <kernels/pipeline_kernel.inc>
#include <primitives/discovery_kernel.inc>
#include <primitives/evidence_kernel.inc>

#include <primitives/dna_kernel.inc>

#include <primitives/representative_kernel.inc>
#include <primitives/extension_kernel.inc>

#include <primitives/relation_kernel.inc>
