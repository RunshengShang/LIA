#pragma once
#include <engine/peptide_sampling.hpp>
// Scan only clear target intervals for peptide words. Translate other
// positions on demand when a verified seed is extended into a masked flank.
struct TargetCodons {
    struct Letters {
        const std::string& dna;
        std::array<unsigned char, 128> table{};
        template <int shift>
        static constexpr auto encode = [] {
            std::array<unsigned char, 256> codes{};
            for (auto& value : codes)
                value = 64;
            codes['A'] = 0;
            codes['C'] = 1 << shift;
            codes['G'] = 2 << shift;
            codes['T'] = 3 << shift;
            return codes;
        }();
        explicit Letters(const std::string& s) : dna(s) {
            table.fill(26);
            for (unsigned i = 0; i < 64; ++i) {
                char c = ns_tab_aa_i2c[ns_tab_codon[i]];
                table[i] = (c >= 'A' && c <= 'Z' && c != 'X') ? c - 'A' : 26;
            }
        }
        size_t size() const {
            return dna.size();
        }
        static unsigned bits(unsigned c) {
            return ((c >> 1) ^ (c >> 2)) & 3;
        }
        unsigned clear(int i) const {
#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
            uint32_t v;
            // The fourth byte may be the trailing NUL of the std::string.
            std::memcpy(&v, dna.data() + i, sizeof(v));
            v = ((v >> 1) ^ (v >> 2)) & 0x00030303u;
            return table[(v * 0x40100401u) >> 26];
#else
            return table[(bits(dna[i]) << 4) | (bits(dna[i + 1]) << 2) | bits(dna[i + 2])];
#endif
        }
        unsigned operator[](int i) const {
            if (i + 2 >= int(dna.size()))
                return 26;
            const auto* p = reinterpret_cast<const unsigned char*>(dna.data() + i);
            return table[encode<4>[p[0]] | encode<2>[p[1]] | encode<0>[p[2]]];
        }
    } letter;
    const SeedRuns& runs;
    TargetCodons(const std::string& s, const SeedRuns& r) : letter(s), runs(r) {
    }
    template <class F> void sample(F emit) const {
        peptide_sampling::Batch<F> batch(emit);
        constexpr uint64_t mask = (uint64_t(1) << 35) - 1;
        for (int frame = 0; frame < 3; ++frame) {
            for (auto [lo, hi] : runs.spans) {
                int valid = 0;
                uint64_t key = 0;
                for (int i = lo + (frame - lo % 3 + 3) % 3; i + 2 < hi; i += 3) {
                    unsigned aa = letter.clear(i);
                    if (aa == 26) {
                        valid = 0;
                        key = 0;
                        continue;
                    }
                    key = ((key << 5) | aa) & mask;
                    if (++valid >= 7) {

                        batch.push(key, i - 18);
                    }
                }
            }
        }
        batch.flush();
    }
};
