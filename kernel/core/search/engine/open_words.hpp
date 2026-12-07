#pragma once
struct OpenRegion {
    const std::vector<bool>& query;
    const std::vector<bool>& target;
    int qs, ts, nq, nt;
    bool reverse;
    int word(const Orf& orf, int i) const {
        int pos = orf.start + 3 * (i + 3);
        if (orf.reverse)
            pos = (orf.source_q ? nq : nt) - 1 - pos;
        if (orf.source_q) {
            if (query[qs + pos])
                return -1;
        } else {
            pos += ts;
            if (target[reverse ? int(target.size()) - 1 - pos : pos])
                return -1;
        }
        static constexpr char groups[] = "ABCDDFGHLJKLLNOPQKSSULWXFZ";
        static_assert(sizeof(groups) == 27);
        const auto& s = orf.peptide;
        int a = groups[s[i] - 'A'] - 'A', b = groups[s[i + 1] - 'A'] - 'A';
        int c = groups[s[i + 3] - 'A'] - 'A', d = groups[s[i + 5] - 'A'] - 'A';
        if ((a == b && b == c) || (b == c && c == d))
            return -1;
        return ((a * 26 + b) * 26 + c) * 26 + d;
    }
};
