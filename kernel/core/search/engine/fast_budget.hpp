#pragma once
// Memoized work-budget and codon tables; memoization preserves logical work
// charges. Include after kernels.cpp, which supplies Work and Codon.
#include <array>
#include <cstring>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace standalone::fast {
class Counters {
    static constexpr std::array<const char*, 8> names_ = {
        {"codon_lookups", "nucleotide_reads", "protein_dp_cells", "nucleotide_pair_comparisons",
         "seed_record_visits", "seed_amino_acid_pair_checks", "protein_core_witness_checks",
         "protein_core_dp_cells"}};
    std::array<i64, 8> data_{};
    unsigned present_ = 0;
    std::map<std::string, i64> extra_;
    mutable std::map<std::string, i64> snapshot_;
    mutable bool dirty_ = true;
    static int index(const char* name) {
        for (int k = 0; k < 8; ++k)
            if (name == names_[k] || std::strcmp(name, names_[k]) == 0)
                return k;
        return -1;
    }

  public:
    void add(int kind, i64 units) {
        data_[kind] += units;
        present_ |= 1u << kind;
        dirty_ = true;
    }
    void add(const char* name, i64 units) {
        int k = index(name);
        if (k >= 0)
            add(k, units);
        else {
            extra_[name] += units;
            dirty_ = true;
        }
    }
    void merge(const Counters& other) {
        for (int k = 0; k < 8; ++k)
            if (other.present_ & (1u << k))
                add(k, other.data_[k]);
        for (const auto& [k, v] : other.extra_)
            extra_[k] += v;
        dirty_ = true;
    }
    const std::map<std::string, i64>& map() const {
        if (dirty_) {
            snapshot_ = extra_;
            for (int k = 0; k < 8; ++k)
                if (present_ & (1u << k))
                    snapshot_[names_[k]] = data_[k];
            dirty_ = false;
        }
        return snapshot_;
    }
    operator std::map<std::string, i64>() const {
        return map();
    }
    auto begin() const {
        return map().begin();
    }
    auto end() const {
        return map().end();
    }
};

struct Budget {
    i64 limit, used = 0;
    Counters counts;
    explicit Budget(i64 value) : limit(value) {
    }
    bool charge(int kind, i64 units = 1) {
        if (units > limit - used)
            return false;
        used += units;
        counts.add(kind, units);
        return true;
    }
    bool charge(const char* name, i64 units = 1) {
        if (units > limit - used)
            return false;
        used += units;
        counts.add(name, units);
        return true;
    }
    void add(const Budget& other) {
        used += other.used;
        counts.merge(other.counts);
    }
    void add(const Work& work) {
        used += work.used;
        for (i64 i = 0; i < work.order_count; ++i) {
            const auto k = work.order[i];
            counts.add(k, work.delta[k]);
        }
    }
};

// Lazily allocate one page for touched positions. On a 100k/200k input the
// address table costs approximately 4.7 KiB; untouched codons have no page.
class CodonCache {
    static constexpr std::size_t page_bits = 10, page_size = 1u << page_bits;
    struct Page {
        std::array<Codon, page_size> values;
        std::array<u64, page_size / 64> present{};
    };
    std::vector<std::unique_ptr<Page>> pages_;
    std::size_t span_ = 0, size_ = 0;

  public:
    void prepare(std::size_t span) {
        span_ = span;
        pages_.resize(span / page_size + (span % page_size != 0));
    }
    const Codon* find(i64 pos) const {
        if (pos < 0 || u64(pos) >= span_)
            return nullptr;
        const auto& page = pages_[std::size_t(pos) >> page_bits];
        if (!page)
            return nullptr;
        const std::size_t offset = std::size_t(pos) & (page_size - 1);
        return page->present[offset >> 6] & (u64(1) << (offset & 63)) ? &page->values[offset]
                                                                      : nullptr;
    }
    void insert(i64 pos, const Codon& value) {
        auto& page = pages_[std::size_t(pos) >> page_bits];
        if (!page)
            page = std::make_unique<Page>();
        const std::size_t offset = std::size_t(pos) & (page_size - 1);
        const u64 mask = u64(1) << (offset & 63);
        if (!(page->present[offset >> 6] & mask)) {
            page->values[offset] = value;
            page->present[offset >> 6] |= mask;
            ++size_;
        }
    }
    std::size_t size() const {
        return size_;
    }
};

struct Codons {
    std::string seq[2];
    std::array<CodonCache, 4> cache;
    Codons(const char* q, i64 n, const char* t, i64 m) {
        require(n >= 0 && m >= 0, "codon sequence length");
        seq[0].assign(q, std::size_t(n));
        seq[1].assign(t, std::size_t(m));
        for (int axis = 0; axis < 2; ++axis)
            for (int strand = 0; strand < 2; ++strand)
                cache[2 * axis + strand].prepare(seq[axis].size() < 3 ? 0 : seq[axis].size() - 2);
    }
    template <class W> bool get(int axis, int strand, i64 pos, W& work, Codon& out) {
        if (!work.charge(0))
            return false;
        auto& slot = cache[2 * axis + strand];
        if (const auto* value = slot.find(pos)) {
            out = *value;
            return true;
        }
        const auto& s = seq[axis];
        if (pos < 0 || s.size() < 3 || u64(pos) > s.size() - 3)
            return false;
        if (!work.charge(1, 3))
            return false;
        for (int i = 0; i < 3; ++i)
            out.dna[i] = strand ? complement(upper(s[s.size() - 1 - pos - i])) : upper(s[pos + i]);
        out.amino = aa(out.dna[0], out.dna[1], out.dna[2]);
        slot.insert(pos, out);
        return true;
    }
};

inline bool get(Codons& codons, int axis, int strand, i64 pos, Budget& budget, Codon& out) {
    return codons.get(axis, strand, pos, budget, out);
}

// Same extension recurrence, traversal and per-cell charges as ::extend.
template <class W>
inline std::pair<std::string, i64> extend_kernel(Codons& codons, int a, int b, i64 qs, i64 ts,
                                                 int direction, i64 radius, i64 band, i64 xdrop,
                                                 W& w) {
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
        Row current{lo, std::vector<i64>(std::size_t(std::max(i64(0), hi - lo + 1)), floor)};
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
        const auto& row = trace.at(std::size_t(bi));
        char op = row.second.at(std::size_t(bj - row.first));
        require(op != 0, "missing traceback");
        ops.push_back(op);
        bi -= op != 'D';
        bj -= op != 'I';
    }
    std::reverse(ops.begin(), ops.end());
    return {ops, best};
}
inline std::pair<std::string, i64> extend(Codons& codons, int a, int b, i64 qs, i64 ts,
                                          int direction, Budget& budget) {
    return extend_kernel(codons, a, b, qs, ts, direction,
                         std::min<i64>(256, std::max<i64>(0, budget.limit / 25)), 8, 20, budget);
}

template <class W>
inline i64 project_kernel(Codons& codons, int a, int b, i64 qs, i64 ts, const char* ops, i64 n,
                          W& w, char* out, i64 cap, i64* ends) {
    require(n >= 0 && n <= cap / 3, "projection arguments");
    i64 written = 0;
    for (i64 i = 0; i < n; ++i) {
        char op = ops[i];
        Codon q{}, t{};
        bool qok = op != 'D' && codons.get(0, a, qs, w, q),
             tok = op != 'I' && codons.get(1, b, ts, w, t);
        if ((op != 'D' && (!qok || !q.amino || q.amino == '*')) ||
            (op != 'I' && (!tok || !t.amino || t.amino == '*')))
            return -2;
        if (op == '=' || op == 'X') {
            if (!w.charge(3, 3))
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
inline std::optional<std::string> project(Codons& codons, int a, int b, i64 qs, i64 ts,
                                          const std::string& ops, Budget& budget) {
    std::string nt(3 * ops.size() + 1, 0);
    i64 ends[2];
    const auto count = project_kernel(codons, a, b, qs, ts, ops.data(), ops.size(), budget,
                                      nt.data(), nt.size(), ends);
    if (count == -2)
        return {};
    if (count < 0)
        throw std::runtime_error("Fast codon projection failed");
    nt.resize(count);
    return nt;
}
}  // namespace standalone::fast
