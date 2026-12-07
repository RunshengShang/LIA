#pragma once

// Included in namespace standalone, with index_fast_detail::scan available.
inline PairIndex* make_spaced_index_tape(const char* a, i64 n, const char* b, i64 m, int k,
                                         u64 cap) {
    constexpr std::uint32_t absent_row = UINT32_MAX;
    constexpr int slot_bits = 19;
    constexpr u64 slot_mask = (u64(1) << slot_bits) - 1;
    constexpr int position_shift = slot_bits + 3;
    struct Entry {
        std::uint32_t own = 0, other = 0, row = absent_row;
    };
    struct KeyCost {
        std::uint32_t word, slot;
        u64 cost;
    };
    std::vector<Entry> entries(320000);
    std::vector<std::pair<std::uint32_t, std::uint32_t>> touched;
    auto slot_of = [](u64 word) {
        const auto residues =
            (((word >> 15) & 31) * 20 + ((word >> 10) & 31)) * 20 + ((word >> 5) & 31);
        return std::uint32_t((word >> 20) * 160000 + residues * 20 + (word & 31));
    };
    auto pack = [](std::uint32_t slot, const Occ& occurrence) {
        return (u64(occurrence.start) << position_shift) |
               (u64(occurrence.frame) << (slot_bits + 1)) | (u64(occurrence.strand) << slot_bits) |
               slot;
    };

    auto result = std::make_unique<PairIndex>();
    std::vector<u64> own, other;
    own.reserve(std::size_t(4 * n));
    other.reserve(std::size_t(4 * m));
    index_fast_detail::scan(
        a, n, k, true,
        [&](u64 word, const Occ& occurrence) {
            ++result->stats[0];
            const auto slot = slot_of(word);
            auto& entry = entries[slot];
            if (entry.own == 0)
                touched.emplace_back(std::uint32_t(word), slot);
            if (++entry.own <= cap)
                own.push_back(pack(slot, occurrence));
        },
        result->counts);
    index_fast_detail::scan(
        b, m, k, true,
        [&](u64 word, const Occ& occurrence) {
            ++result->stats[1];
            const auto slot = slot_of(word);
            auto& entry = entries[slot];
            if (!entry.own)
                return;
            ++result->stats[2];
            if (++entry.other <= cap)
                other.push_back(pack(slot, occurrence));
        },
        result->counts + 5);

    result->stats[3] = touched.size();
    std::vector<KeyCost> shared;
    for (auto [word, slot] : touched) {
        const auto& entry = entries[slot];
        result->stats[4] += entry.own > cap;
        if (entry.other)
            shared.push_back({word, slot, u64(entry.own) * entry.other});
    }
    std::sort(shared.begin(), shared.end(), [](const KeyCost& x, const KeyCost& y) {
        return std::tie(x.cost, x.word) < std::tie(y.cost, y.word);
    });

    // The dispatcher bounds both axes, so combined retained positions fit in
    // uint32_t. Counts above the cap carry frequencies but no position data.
    result->rows.reserve(shared.size());
    std::uint32_t next = 0;
    for (auto [word, slot, cost] : shared) {
        auto& entry = entries[slot];
        const auto own_offset = next;
        if (entry.own <= cap)
            next += entry.own;
        const auto other_offset = next;
        if (entry.other <= cap)
            next += entry.other;
        result->rows.push_back({word, entry.own, entry.other, own_offset, other_offset});
        // The immutable row now owns the two frequencies. Reuse the counting
        // fields as independent output cursors for the input-order tape replay.
        entry.own = entry.own <= cap ? own_offset : absent_row;
        entry.other = entry.other <= cap ? other_offset : absent_row;
        entry.row = std::uint32_t(result->rows.size() - 1);
    }
    result->allocate_positions(next, n, m, k);
    auto scatter = [&](const std::vector<u64>& tape, std::uint32_t Entry::* axis) {
        for (u64 record : tape) {
            auto& entry = entries[record & slot_mask];
            if (entry.row == absent_row)
                continue;
            auto& cursor = entry.*axis;
            if (cursor == absent_row)
                continue;
            const auto start = i64(record >> position_shift);
            const auto strand = int((record >> slot_bits) & 1);
            const auto frame = int((record >> (slot_bits + 1)) & 3);
            result->set_position(cursor++, {start, start + 3 * k, strand, frame});
        }
    };
    if (next) {
        scatter(own, &Entry::own);
        scatter(other, &Entry::other);
    }
    return result.release();
}
