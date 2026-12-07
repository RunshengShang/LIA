#pragma once
// Include after the existing AAState/PairIndex native kernel declarations.
// This factory changes allocation/dataflow only. AAState, frame/strand scan
// order, shape keys, cap semantics and (frequency product,key) order are reused.
#include <memory>
#include <cstdlib>

namespace standalone {
namespace index_fast_detail {
struct Entry {
    u64 own = 0, other = 0, row = std::numeric_limits<u64>::max();
};
struct KeyCost {
    u64 key;
    Entry* entry;
    __uint128_t cost;
};
struct Cursor {
    u64 own = 0, other = 0;
};
template <class Visit>
inline void scan(const char* sequence, i64 length, int k, bool spaced, Visit visit,
                 u64* counts = nullptr) {
    AAState scanner(sequence, length, k);
    u64 key;
    Occ occurrence;
    while (scanner.next(key, occurrence)) {
        for (int shape = 0; shape < (spaced ? 2 : 1); ++shape) {
            u64 word = key;
            if (spaced) {
                static const int offsets[2][4] = {{0, 1, 3, 6}, {0, 2, 4, 6}};
                word = 0;
                for (int p : offsets[shape])
                    word = (word << 5) | ((key >> (5 * (6 - p))) & 31);
                word |= u64(shape) << 20;
            }
            visit(word, occurrence);
        }
    }
    if (counts)
        std::copy(scanner.counts, scanner.counts + 5, counts);
}
}  // namespace index_fast_detail
// Each shape selects four residues from the same twenty-letter alphabet.
// Compact the existing 5-bit representation to radix 20: 2 * 20^4 slots.
// Full frequencies and original keys/order remain observable and unchanged.
inline PairIndex* make_spaced_index_dense(const char* a, i64 n, const char* b, i64 m, int k,
                                          u64 cap) {
    using namespace index_fast_detail;
    struct DenseEntry {
        std::uint32_t own = 0, other = 0, row = UINT32_MAX;
    };
    struct DenseCost {
        u64 key;
        DenseEntry* entry;
        __uint128_t cost;
    };
    auto result = std::make_unique<PairIndex>();
    std::vector<DenseEntry> entries(320000);
    std::vector<std::uint32_t> touched;
    auto at = [&](u64 word) -> DenseEntry& {
        const u64 id =
            (word >> 20) * 160000 +
            ((((word >> 15) & 31) * 20 + ((word >> 10) & 31)) * 20 + ((word >> 5) & 31)) * 20 +
            (word & 31);
        return entries[std::size_t(id)];
    };
    scan(
        a, n, k, true,
        [&](u64 word, const Occ&) {
            ++result->stats[0];
            auto& e = at(word);
            if (!e.own)
                touched.push_back(std::uint32_t(word));
            ++e.own;
        },
        result->counts);
    scan(
        b, m, k, true,
        [&](u64 word, const Occ&) {
            ++result->stats[1];
            auto& e = at(word);
            if (!e.own)
                return;
            ++result->stats[2];
            ++e.other;
        },
        result->counts + 5);
    result->stats[3] = touched.size();
    std::vector<DenseCost> keys;
    for (auto key : touched) {
        auto& e = at(key);
        result->stats[4] += e.own > cap;
        if (e.other)
            keys.push_back({key, &e, __uint128_t(e.own) * e.other});
    }
    std::sort(keys.begin(), keys.end(), [](const DenseCost& x, const DenseCost& y) {
        return x.cost != y.cost ? x.cost < y.cost : x.key < y.key;
    });
    result->rows.reserve(keys.size());
    std::vector<Cursor> cursor;
    cursor.reserve(keys.size());
    std::size_t count = 0;
    for (auto item : keys) {
        auto& e = *item.entry;
        u64 own_offset = count, own_retained = e.own <= cap ? e.own : 0,
            other_retained = e.other <= cap ? e.other : 0;
        if (own_retained > result->occurrences.max_size() - count)
            throw std::length_error("Index occurrence extent");
        count += own_retained;
        u64 other_offset = count;
        if (other_retained > result->occurrences.max_size() - count)
            throw std::length_error("Index occurrence extent");
        count += other_retained;
        e.row = std::uint32_t(result->rows.size());
        result->rows.push_back({item.key, e.own, e.other, own_offset, other_offset});
        cursor.push_back({own_offset, other_offset});
    }
    result->allocate_positions(count, n, m, k);
    if (count) {
        scan(a, n, k, true, [&](u64 word, const Occ& occurrence) {
            const auto& e = at(word);
            if (e.row != UINT32_MAX && e.own <= cap)
                result->set_position(cursor[e.row].own++, occurrence);
        });
        scan(b, m, k, true, [&](u64 word, const Occ& occurrence) {
            const auto& e = at(word);
            if (e.row != UINT32_MAX && e.other <= cap)
                result->set_position(cursor[e.row].other++, occurrence);
        });
    }
    return result.release();
}
#include <engine/exact_index_flat.hpp>
#include <engine/spaced_occurrence_tape.hpp>
inline PairIndex* make_index_fast(const char* a, i64 n, const char* b, i64 m, int k, u64 cap,
                                  bool spaced) {
    require(cap > 0 && cap < std::numeric_limits<u64>::max(), "occurrence cap");
    // At most four spaced occurrences per nucleotide. The bound makes every
    // compact frequency exact; unusual/short inputs keep the generic factory.
    if (spaced && n >= 32768 && n <= i64((UINT32_MAX - 1) / 4) && m >= 0 &&
        m <= i64((UINT32_MAX - 1) / 4) && !std::getenv("LIA_NO_DENSE_AA_INDEX")) {
        if (k == 7 && n <= 1000000 && m <= 1000000 - n &&
            !std::getenv("LIA_NO_SPACED_OCCURRENCE_TAPE"))
            return make_spaced_index_tape(a, n, b, m, k, cap);
        return make_spaced_index_dense(a, n, b, m, k, cap);
    }
    if (!spaced && n >= 32768 && n <= i64((UINT32_MAX - 1) / 2) && m >= 0 &&
        m <= i64((UINT32_MAX - 1) / 2) && !std::getenv("LIA_NO_FLAT_AA_INDEX"))
        return make_exact_index_flat(a, n, b, m, k, cap);
    auto result = std::make_unique<PairIndex>();
    using namespace index_fast_detail;
    std::unordered_map<u64, index_fast_detail::Entry> entries;
    scan(
        a, n, k, spaced,
        [&](u64 word, const Occ&) {
            ++result->stats[0];
            ++entries[word].own;
        },
        result->counts);
    scan(
        b, m, k, spaced,
        [&](u64 word, const Occ&) {
            ++result->stats[1];
            auto it = entries.find(word);
            if (it == entries.end())
                return;
            ++result->stats[2];
            ++it->second.other;
        },
        result->counts + 5);
    result->stats[3] = entries.size();
    std::vector<KeyCost> keys;
    for (auto& [key, entry] : entries) {
        result->stats[4] += entry.own > cap;
        if (entry.other)
            keys.push_back({key, &entry, __uint128_t(entry.own) * entry.other});
    }
    std::sort(keys.begin(), keys.end(), [](const KeyCost& x, const KeyCost& y) {
        return x.cost != y.cost ? x.cost < y.cost : x.key < y.key;
    });
    result->rows.reserve(keys.size());
    std::vector<Cursor> cursor;
    cursor.reserve(keys.size());
    std::size_t count = 0;
    for (auto& item : keys) {
        auto& e = *item.entry;
        u64 own_offset = count, own_retained = e.own <= cap ? e.own : 0,
            other_retained = e.other <= cap ? e.other : 0;
        if (own_retained > result->occurrences.max_size() - count)
            throw std::length_error("Index occurrence extent");
        count += own_retained;
        u64 other_offset = count;
        if (other_retained > result->occurrences.max_size() - count)
            throw std::length_error("Index occurrence extent");
        count += other_retained;
        e.row = result->rows.size();
        result->rows.push_back({item.key, e.own, e.other, own_offset, other_offset});
        cursor.push_back({own_offset, other_offset});
    }
    result->allocate_positions(count, n, m, k);
    // Only shared keys with an uncapped axis own retained positions. Their final
    // positions are filled in original scanner order without per-key vectors.
    if (count) {
        scan(a, n, k, spaced, [&](u64 word, const Occ& occurrence) {
            auto it = entries.find(word);
            const auto& e = it->second;
            if (e.row != std::numeric_limits<u64>::max() && e.own <= cap)
                result->set_position(cursor[e.row].own++, occurrence);
        });
        scan(b, m, k, spaced, [&](u64 word, const Occ& occurrence) {
            auto it = entries.find(word);
            if (it == entries.end())
                return;
            const auto& e = it->second;
            if (e.row != std::numeric_limits<u64>::max() && e.other <= cap)
                result->set_position(cursor[e.row].other++, occurrence);
        });
    }
    return result.release();
}
}  // namespace standalone
