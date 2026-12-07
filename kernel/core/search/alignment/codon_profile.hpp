#pragma once
#include <alignment/protein_splice.hpp>
// Reuse the pinned protein/genome kernel with an expanded codon alphabet.
// Score synonymous alternatives with DNA as well as amino-acid substitutions.
// Index 20 is kept exclusively for stops: the pinned SIMD kernel tests it.
namespace codon_profile {
struct Model {
    std::array<uint8_t, 256> encoding;
    std::array<uint8_t, 64> codons;
    std::array<int8_t, 65 * 65> matrix;
    Model() {
        encoding.fill(64);
        for (int i = 0; i < 65; ++i)
            encoding[i] = i;
        matrix.fill(-120);
        for (int i = 0; i < 64; ++i) {
            char aa = ns_tab_aa_i2c[ns_tab_codon[i]];
            codons[i] = aa == '*' ? 20 : (i == 20 ? 48 : i);
        }
        for (int i = 0; i < 64; ++i)
            for (int j = 0; j < 64; ++j) {
                char a = ns_tab_aa_i2c[ns_tab_codon[i]], b = ns_tab_aa_i2c[ns_tab_codon[j]];
                if (a == '*' || b == '*')
                    continue;
                int dna = 0;
                for (int shift : {4, 2, 0})
                    dna += competitive::substitution("ACGT"[(i >> shift) & 3],
                                                     "ACGT"[(j >> shift) & 3]);
                matrix[codons[i] * 65 + codons[j]] =
                    4 * protein_splice::score_aa(a, b) + int(std::lround(dna / 100.));
            }
    }
    std::string encode(const std::string& s, int start, int end) const {
        std::string out;
        for (int x = start; x + 3 <= end; x += 3) {
            int a = competitive::base(s[x]), b = competitive::base(s[x + 1]),
                c = competitive::base(s[x + 2]);
            out += char(a < 0 || b < 0 || c < 0 ? 64 : codons[a * 16 + b * 4 + c]);
        }
        return out;
    }
    ns_opt_t options() const {
        ns_opt_t o;
        ns_opt_init(&o);
        o.asize = 65;
        o.sc = matrix.data();
        o.aa20 = const_cast<uint8_t*>(encoding.data());
        o.codon = const_cast<uint8_t*>(codons.data());
        o.go *= 4;
        o.ge *= 4;
        o.io *= 4;
        o.fs *= 4;
        o.xdrop *= 4;
        o.end_bonus *= 4;
        for (int& x : o.sp)
            x *= 4;
        o.sp_null_bonus *= 4;
        return o;
    }
};
}  // namespace codon_profile
