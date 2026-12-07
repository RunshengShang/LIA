#pragma once
// Eight buckets retain at most 8*24 positions. Relative endpoints fit in a
// byte, including the final endpoint. Each aligned 16-byte group has both
// absolute and relative endpoints for a random probe in the same cache line.
#include <engine/presence_bits.hpp>
#include "shared_streams.hpp"
struct CoarseBuckets {
    PresenceBits presence;
    struct Entry {
        uint32_t key;
        int x;
    };
    struct alignas(16) Group {
        uint32_t base;
        unsigned char offsets[9];
    };
    static_assert(sizeof(Group) == 16);
    unsigned mask, pos_bits;
    bool compact;
    std::vector<Group> groups;
    std::vector<uint32_t> packed;
    std::vector<Entry> entries;
    std::vector<uint8_t> suffix_present;
    unsigned bucket(uint32_t key) const {
        return ((key ^ (key >> 13)) * 2654435761u) & mask;
    }
    CoarseBuckets(const std::string& q, unsigned bits, const SeedRuns* runs)
        : mask((1u << bits) - 1), pos_bits(bits + 4),
          compact((q.size() - 1) / 4 < (1ull << pos_bits)), groups((size_t(mask) + 8) / 8) {
        auto each = [&](auto emit) {
            if (runs)
                runs->words(q, 4, emit);
            else
                scan(q, 20, 4, emit);
        };
        std::vector<unsigned char> remaining(mask + 1);
        each([&](int, uint32_t k) {
            auto& n = remaining[bucket(k)];
            if (n < 25)
                ++n;
        });
        unsigned total = 0;
        for (size_t i = 0; i < groups.size(); ++i) {
            auto& g = groups[i];
            g.base = total;
            for (unsigned j = 0; j < 8; ++j) {
                size_t b = 8 * i + j;
                if (b <= mask) {
                    auto& n = remaining[b];
                    if (n > 24)
                        n = 0;
                    total += n;
                }
                g.offsets[j + 1] = static_cast<unsigned char>(total - g.base);
            }
        }
        presence.allocate(total, 28);
        if (compact)
            packed.resize(total);
        else
            entries.resize(total);
        if (runs && total < 32768)
            suffix_present.resize(65536);
        each([&](int x, uint32_t key) {
            unsigned b = bucket(key);
            if (!remaining[b])
                return;
            presence.insert(key);
            const auto& g = groups[b >> 3];
            unsigned at = g.base + g.offsets[b & 7] + --remaining[b];
            if (compact)
                packed[at] = ((key >> bits) << pos_bits) | unsigned(x / 4);
            else
                entries[at] = {key, x};
            if (!suffix_present.empty())
                suffix_present[key & 65535] = 1;
        });
    }
    template <class F>
    bool sparse_visit(const std::string& t, const SeedRuns& runs, F probe) const {
        size_t n = packed.size() + entries.size();
        if (runs.word_offsets.empty() || (!runs.demanded && n > runs.word_positions.size() / 6))
            return false;
        std::vector<std::pair<int, uint32_t>> hits;
        auto insert = [&](int y, uint32_t k) {
            if (hits.size() >= 65536)
                return false;
            hits.emplace_back(y, k);
            return true;
        };
        // Invert the existing bijective bucket hash modulo the bucket count.
        constexpr uint32_t inverse = 244002641u;
        static_assert(inverse * 2654435761u == 1u);
        unsigned bits = pos_bits - 4;
        for (unsigned b = 0; b <= mask; ++b) {
            const auto& g = groups[b >> 3];
            unsigned lo = g.base + g.offsets[b & 7], hi = g.base + g.offsets[(b & 7) + 1];
            uint32_t seen[24];
            unsigned unique = 0;
            for (unsigned j = lo; j < hi; ++j) {
                uint32_t key;
                if (compact) {
                    uint32_t high = (packed[j] >> pos_bits) << bits;
                    uint32_t mixed = ((high ^ (high >> 13)) & ~mask) | ((b * inverse) & mask);
                    key = mixed ^ (mixed >> 13) ^ (mixed >> 26);
                } else
                    key = entries[j].key;
                if (std::find(seen, seen + unique, key) != seen + unique)
                    continue;
                seen[unique++] = key;
                if (runs.demanded && !runs.demanded->complete && !runs.demanded->has(key))
                    return false;
                if (!runs.matching_positions(t, key, insert))
                    return false;
            }
        }
        // The original target stream is ordered by coordinate. The original
        // query bucket probe then preserves the order of all repeated query hits.
        std::sort(hits.begin(), hits.end());
        for (auto [y, key] : hits)
            probe(y, key);
        return true;
    }

    template <class F> void visit(const std::string& t, const SeedRuns* runs, F consume) const {
        if (packed.empty() && entries.empty())
            return;
        struct Probe {
            int y;
            uint32_t key;
            unsigned b, lo, hi;
        };
        std::array<Probe, 64> batch;
        unsigned n = 0;
        auto flush = [&] {
            for (unsigned i = 0; i < n; ++i) {
                auto& p = batch[i];
                const auto& g = groups[p.b >> 3];
                auto lane = p.b & 7;
                p.lo = g.base + g.offsets[lane];
                p.hi = g.base + g.offsets[lane + 1];
                if (p.lo < p.hi) {
                    if (compact)
                        __builtin_prefetch(&packed[p.lo], 0, 0);
                    else
                        __builtin_prefetch(&entries[p.lo], 0, 0);
                }
            }
            for (unsigned i = 0; i < n; ++i) {
                const auto& p = batch[i];
                if (compact) {
                    auto tag = (p.key >> (pos_bits - 4)) << pos_bits;
                    auto cm = (1u << pos_bits) - 1;
                    for (unsigned j = p.lo; j < p.hi; ++j)
                        if ((packed[j] & ~cm) == tag)
                            consume(int((packed[j] & cm) * 4), p.y);
                } else {
                    for (unsigned j = p.lo; j < p.hi; ++j)
                        if (entries[j].key == p.key)
                            consume(entries[j].x, p.y);
                }
            }
            n = 0;
        };
        auto probe = [&](int y, uint32_t key) {
            if (!suffix_present.empty() && !suffix_present[key & 65535])
                return;
            if (!presence.possible(key))
                return;
            unsigned b = bucket(key);
            __builtin_prefetch(&groups[b >> 3], 0, 1);
            batch[n++] = {y, key, b, 0, 0};
            if (n == batch.size())
                flush();
        };
        if (runs && sparse_visit(t, *runs, probe)) {
            if (n)
                flush();
            return;
        }
        if (const auto* stream = runs ? stream_for(t) : nullptr) {
            for (const auto& w : stream->nt)
                probe(w.y, w.key);
        } else if (runs)
            runs->target_words(t, probe);
        else
            scan(t, 20, 1, [&](int y, uint32_t key) {
                if (y % 5 != 1 && y % 5 != 3)
                    probe(y, key);
            });
        if (n)
            flush();
    }
};
