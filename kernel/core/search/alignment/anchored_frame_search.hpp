#pragma once
namespace domain_refine {
// Competing nucleotide offsets represent all three frames near the anchored
// exon. Score the translated neighborhood; require a unique placement before
// committing the central codon. Occupied bases cannot be displaced.
inline int anchored_frame_search(const protein_splice::Job& j, Ledger& map,
                                 const protein_splice::OrfMemo& memo, int& remaining) {
    const auto& src = j.source_q ? (j.rev ? memo.qr : map.q) : (j.rev ? memo.tr : map.t);
    const auto& dst = j.source_q ? (j.trev ? memo.tr : map.t) : (j.trev ? memo.qr : map.q);
    const auto& source_map = j.source_q ? map.to : map.from;
    const int n = int(j.peptide.size());
    int gain = 0;
    auto base_point = [&](int u, int v, int k) {
        int x = physical(j.start + 3 * u + k, src.size(), j.rev),
            y = physical(v + k, dst.size(), j.trev);
        return j.source_q ? Point{x, y, j.rev != j.trev} : Point{y, x, j.rev != j.trev};
    };
    for (int i = std::max(4, j.anchor - 80); i < std::min(n - 4, j.anchor_end + 80); ++i) {
        if (j.anchor <= i && i < j.anchor_end)
            continue;
        int x = physical(j.start + 3 * i, src.size(), j.rev);
        if (source_map[x] >= 0 &&
            source_map[physical(j.start + 3 * i + 1, src.size(), j.rev)] >= 0 &&
            source_map[physical(j.start + 3 * i + 2, src.size(), j.rev)] >= 0)
            continue;
        int middle = j.ganchor + 3 * (i - j.anchor);
        int best = -10000, second = -10000, chosen = -1;
        for (int y = std::max(12, middle - 30); y <= std::min(int(dst.size()) - 15, middle + 30);
             ++y) {
            if (--remaining < 0)
                return gain;
            char center = protein_splice::aa(dst, y);
            if (center == '*' || center == 'X' ||
                protein_splice::score_aa(j.peptide[i], center) <= 0)
                continue;
            int score = 0, ident = 0, positive = 0, syn = 0;
            unsigned alphabet = 0;
            for (int k = -4; k <= 4; ++k) {
                char a = j.peptide[i + k], b = protein_splice::aa(dst, y + 3 * k);
                if (b == '*' || b == 'X') {
                    score = -10000;
                    break;
                }
                int s = protein_splice::score_aa(a, b);
                score += s;
                positive += s > 0;
                if (a == b) {
                    ++ident;
                    alphabet |= 1u << (a - 'A');
                    syn += src.compare(j.start + 3 * (i + k), 3, dst, y + 3 * k, 3) != 0;
                }
            }
            if (score > best) {
                second = best;
                best = score;
                chosen =
                    ident >= 3 && positive >= 6 && syn >= 1 && __builtin_popcount(alphabet) >= 3
                        ? y
                        : -1;
            } else
                second = std::max(second, score);
        }
        if (chosen < 0 || best < 24 || best - second < 7)
            continue;
        std::vector<Point> novel;
        bool conflict = false;
        for (int k = 0; k < 3; ++k) {
            auto p = base_point(i, chosen, k);
            if (map.agrees(p))
                continue;
            if (map.to[p.q] >= 0 || map.from[p.t] >= 0) {
                conflict = true;
                break;
            }
            novel.push_back(p);
        }
        if (!conflict)
            gain += map.add(novel);
    }
    return gain;
}
}  // namespace domain_refine
