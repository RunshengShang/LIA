#pragma once
#include <engine/target_codons.hpp>

namespace firstpass_qrc {
inline bool enabled() {
    if (!lia_search::engineering)
        return false;
    static const bool trial = [] {
        const char* s = std::getenv("LIA_FIRSTPASS_LAZY_QRC");
        if (!s || std::string_view(s) == "0")
            return false;
        if (std::string_view(s) == "1")
            return true;
        throw std::invalid_argument("Expected LIA_FIRSTPASS_LAZY_QRC 0 or 1");
    }();
    return trial;
}

// i is always in reverse-strand coordinates. The physical triplet starts at
// size-i-3. Preserve the native rule mapping every non-ACGT symbol to N.
inline int reverse_code(const std::string& s, int i) {
    const char* p = s.data() + (s.size() - size_t(i) - 3);
    const int a = competitive::base(p[2]), b = competitive::base(p[1]), c = competitive::base(p[0]);
    return (a | b | c) < 0 ? -1 : (((a << 4) | (b << 2) | c) ^ 63);
}

struct Codons {
    const std::string& dna;
    bool reverse;

    size_t size() const {
        return dna.size();
    }
    char aa(int i) const {
        if (!reverse)
            return protein_splice::aa(dna, i);
        if (i < 0 || size_t(i) + 3 > dna.size())
            return 'X';
        const int code = reverse_code(dna, i);
        return code < 0 ? 'X' : ns_tab_aa_i2c[ns_tab_codon[code]];
    }
    bool same(int i, const std::string& other, int j) const {
        if (!reverse)
            return dna.compare(i, 3, other, j, 3) == 0;
        const char* p = dna.data() + dna.size() - size_t(i) - 3;
        return competitive::complement(p[2]) == other[j] &&
               competitive::complement(p[1]) == other[j + 1] &&
               competitive::complement(p[0]) == other[j + 2];
    }
};

struct Letters : TargetCodons::Letters {
    bool reverse;
    Letters(const std::string& s, bool r) : TargetCodons::Letters(s), reverse(r) {
    }

    template <bool Reverse> unsigned clear_at(int i) const {
        if constexpr (!Reverse)
            return TargetCodons::Letters::clear(i);
        const char* p = dna.data() + dna.size() - size_t(i) - 3;
        return table[((bits(p[2]) << 4) | (bits(p[1]) << 2) | bits(p[0])) ^ 63];
    }
    unsigned operator[](int i) const {
        if (!reverse)
            return TargetCodons::Letters::operator[](i);
        if (i < 0 || size_t(i) + 3 > dna.size())
            return 26;
        const auto* p =
            reinterpret_cast<const unsigned char*>(dna.data() + dna.size() - size_t(i) - 3);
        return table[(encode<4>[p[2]] | encode<2>[p[1]] | encode<0>[p[0]]) ^ 63];
    }
};
}  // namespace firstpass_qrc
