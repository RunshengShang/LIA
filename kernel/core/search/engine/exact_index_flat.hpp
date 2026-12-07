#pragma once
// Included inside standalone, after the original AA scanner helpers.
// Retains the R9 flat-lookup approach, adapted to full translated seed keys.
namespace index_fast_detail {
struct FlatExactIndex {
    struct Slot {
        u64 key = UINT64_MAX;
        std::uint32_t own = 0, other = 0;
    };
    std::vector<Slot> slots;
    std::size_t count = 0, mask = 0;
    static u64 hash(u64 x) {
        x ^= x >> 30;
        x *= 0xbf58476d1ce4e5b9ULL;
        x ^= x >> 27;
        x *= 0x94d049bb133111ebULL;
        return x ^ (x >> 31);
    }
    FlatExactIndex() : slots(1024), mask(1023) {
    }
    void grow() {
        if (slots.size() > slots.max_size() / 2)
            throw std::length_error("Flat exact index extent");
        std::vector<Slot> next(slots.size() * 2);
        const auto next_mask = next.size() - 1;
        for (auto value : slots)
            if (value.key != UINT64_MAX) {
                auto p = std::size_t(hash(value.key)) & next_mask;
                while (next[p].key != UINT64_MAX)
                    p = (p + 1) & next_mask;
                next[p] = value;
            }
        slots.swap(next);
        mask = next_mask;
    }
    Slot& insert(u64 key) {
        // AAState emits at most 60 key bits, so UINT64_MAX is never a word.
        auto p = std::size_t(hash(key)) & mask;
        while (slots[p].key != UINT64_MAX) {
            if (slots[p].key == key)
                return slots[p];
            p = (p + 1) & mask;
        }
        if (count >= slots.size() - slots.size() / 4) {
            grow();
            p = std::size_t(hash(key)) & mask;
            while (slots[p].key != UINT64_MAX)
                p = (p + 1) & mask;
        }
        slots[p].key = key;
        ++count;
        return slots[p];
    }
    Slot* find(u64 key) {
        auto p = std::size_t(hash(key)) & mask;
        while (slots[p].key != UINT64_MAX) {
            if (slots[p].key == key)
                return &slots[p];
            p = (p + 1) & mask;
        }
        return nullptr;
    }
};
}  // namespace index_fast_detail
inline PairIndex* make_exact_index_flat(const char* a, i64 n, const char* b, i64 m, int k,
                                        u64 cap) {
    using namespace index_fast_detail;
    auto result = std::make_unique<PairIndex>();
    FlatExactIndex index;
    scan(
        a, n, k, false,
        [&](u64 key, const Occ&) {
            ++result->stats[0];
            ++index.insert(key).own;
        },
        result->counts);
    scan(
        b, m, k, false,
        [&](u64 key, const Occ&) {
            ++result->stats[1];
            auto* e = index.find(key);
            if (e) {
                ++result->stats[2];
                ++e->other;
            }
        },
        result->counts + 5);
    result->stats[3] = index.count;
    struct Cost {
        u64 key;
        FlatExactIndex::Slot* entry;
        __uint128_t cost;
    };
    std::vector<Cost> keys;
    for (auto& e : index.slots)
        if (e.key != UINT64_MAX) {
            result->stats[4] += e.own > cap;
            if (e.other)
                keys.push_back({e.key, &e, __uint128_t(e.own) * e.other});
        }
    std::sort(keys.begin(), keys.end(), [](const Cost& a, const Cost& b) {
        return a.cost != b.cost ? a.cost < b.cost : a.key < b.key;
    });
    result->rows.reserve(keys.size());
    std::vector<Cursor> cursor;
    cursor.reserve(keys.size());
    std::size_t count = 0;
    for (auto item : keys) {
        auto& e = *item.entry;
        const u64 own = e.own, other = e.other, own_offset = count;
        const u64 own_retained = own <= cap ? own : 0, other_retained = other <= cap ? other : 0;
        if (own_retained > result->occurrences.max_size() - count)
            throw std::length_error("Index occurrence extent");
        count += own_retained;
        const u64 other_offset = count;
        if (other_retained > result->occurrences.max_size() - count)
            throw std::length_error("Index occurrence extent");
        count += other_retained;
        // Counts now live in the immutable output row. Reuse the slot field
        // for its row address rather than allocating a third integer per key.
        e.own = std::uint32_t(result->rows.size());
        e.other = 1;
        result->rows.push_back({item.key, own, other, own_offset, other_offset});
        cursor.push_back({own_offset, other_offset});
    }
    result->allocate_positions(count, n, m, k);
    if (count) {
        scan(a, n, k, false, [&](u64 key, const Occ& o) {
            auto* e = index.find(key);
            if (e && e->other && result->rows[e->own].own_count <= cap)
                result->set_position(cursor[e->own].own++, o);
        });
        scan(b, m, k, false, [&](u64 key, const Occ& o) {
            auto* e = index.find(key);
            if (e && e->other && result->rows[e->own].other_count <= cap)
                result->set_position(cursor[e->own].other++, o);
        });
    }
    return result.release();
}
