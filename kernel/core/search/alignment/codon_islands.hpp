#pragma once
namespace collinear {
// Five translated residues nominate a diagonal. Score the two free flanks
// in the same reading frame, stopping at ambiguous codons and occupied bases.
inline std::string free_peptide(const std::string& dna, const std::vector<bool>& used,
                                bool reverse_axis, bool antisense) {
    std::string aa(dna.size(), 0);
    const auto& table = lia_synonymous::table();
    for (int i = 0; i + 2 < int(dna.size()); ++i) {
        int x = reverse_axis ? int(dna.size()) - 3 - i : i;
        if (used[x] || used[x + 1] || used[x + 2])
            continue;
        int c = lia_synonymous::codon(dna[x], dna[x + 1], dna[x + 2]);
        if (c < 0)
            continue;
        char a = table.aa[(antisense != reverse_axis) ? lia_synonymous::reverse_codon(c) : c];
        if (a != '*')
            aa[i] = a;
    }
    return aa;
}
template <class F> inline void peptide_words(const std::string& aa, F visit) {
    for (int frame = 0; frame < 3; ++frame) {
        unsigned key = 0;
        int run = 0;
        for (int i = frame; i < int(aa.size()); i += 3) {
            if (!aa[i]) {
                run = 0;
                key = 0;
                continue;
            }
            key = ((key << 5) | unsigned(aa[i] - 'A')) & 0x1ffffffu;
            if (++run >= 5)
                visit(key, i - 12);
        }
    }
}
struct PeptideIsland {
    int x, y, n, score;
    bool reverse;
};
inline std::vector<PeptideIsland> peptide_islands(const std::string& q, const std::string& t,
                                                  const std::vector<bool>& uq,
                                                  const std::vector<bool>& ut) {
    std::vector<PeptideIsland> hits;
    for (bool antisense : {false, true}) {
        auto qa = free_peptide(q, uq, false, antisense);
        // Repetitive peptide words cannot nominate a unique query position.
        std::unordered_map<unsigned, int> index;
        peptide_words(qa, [&](unsigned k, int x) {
            auto item = index.emplace(k, x);
            if (!item.second)
                item.first->second = -1;
        });
        if (index.empty())
            continue;
        for (bool reverse : {false, true}) {
            auto ta = free_peptide(t, ut, reverse, antisense);
            std::unordered_map<int, int> ends;
            // Positions arrive in frame order. Track the last extension per
            // diagonal and target reading frame independently.
            peptide_words(ta, [&](unsigned k, int y) {
                auto it = index.find(k);
                if (it == index.end() || it->second < 0)
                    return;
                int x = it->second;
                int& end = ends[(int(q.size()) + y - x) * 3 + y % 3];
                if (y < end)
                    return;
                int size[2]{}, score = 15;
                for (int side = 0; side < 2; ++side) {
                    int step = side ? 3 : -3;
                    int a = x + (side ? 15 : -3), b = y + (side ? 15 : -3), gain = 0, best = 0;
                    for (int n = 1; n <= 256 && a >= 0 && b >= 0 && a < int(qa.size()) &&
                                    b < int(ta.size()) && qa[a] && ta[b];
                         ++n, a += step, b += step) {
                        gain += qa[a] == ta[b] ? 3 : -3;
                        if (gain > best) {
                            best = gain;
                            size[side] = n;
                        }
                        if (best - gain >= 12)
                            break;
                    }
                    score += best;
                }
                end = y + 15 + 3 * size[1];
                if (score < 33 || hits.size() >= 20000)
                    return;
                int start = x - 3 * size[0], n = 15 + 3 * (size[0] + size[1]);
                unsigned letters = 0;
                for (int i = start; i < start + n; i += 3)
                    letters |= 1u << (qa[i] - 'A');
                if (__builtin_popcount(letters) >= 6)
                    hits.push_back({start, y - 3 * size[0], n, score, reverse});
            });
        }
    }
    std::sort(hits.begin(), hits.end(), [](auto a, auto b) {
        return std::make_tuple(-a.score, a.x, a.y, a.reverse) <
               std::make_tuple(-b.score, b.x, b.y, b.reverse);
    });
    return hits;
}
}  // namespace collinear
