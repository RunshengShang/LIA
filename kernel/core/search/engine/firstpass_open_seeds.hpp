#pragma once

struct OpenSeedSupport {
    bool dna = false, peptide = false;
};

// Both searches need a clear seed whose center is still unpaired. A DNA
// 13-mer uses offset 6. The six-codon word's center is at offset 9 on the
// forward ORF and 8 on the reverse ORF. Allow both and all reading frames.
inline OpenSeedSupport open_seed_support(std::string_view seed, const std::vector<bool>& used,
                                         int offset, bool reverse) {
    OpenSeedSupport result;
    auto available = [&](size_t begin, size_t end) {
        auto lo = size_t(offset) + begin, hi = size_t(offset) + end;
        if (reverse) {
            auto old = lo;
            lo = used.size() - hi;
            hi = used.size() - old;
        }
        return std::find(used.begin() + lo, used.begin() + hi, false) != used.begin() + hi;
    };
    size_t begin = seed.find_first_not_of('N');
    while (begin != seed.npos) {
        size_t end = seed.find('N', begin);
        if (end == seed.npos)
            end = seed.size();
        if (end - begin >= 18 && available(begin + 8, end - 8))
            return {true, true};
        if (!result.dna && end - begin >= 13)
            result.dna = available(begin + 6, end - 6);
        if (end == seed.size())
            break;
        begin = seed.find_first_not_of('N', end + 1);
    }
    return result;
}
