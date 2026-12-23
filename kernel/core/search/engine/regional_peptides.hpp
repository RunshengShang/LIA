#pragma once
// Included inside exon_graph. Only chromosomes call this candidate generator.
// Reuse one direct-address table, clearing just the keys seen in this window.
#include <engine/open_words.hpp>
inline std::vector<Vote> window_votes(const std::vector<Orf>& orfs, SeedWindow seed,
                                      const OpenRegion* open = nullptr) {
    struct Slot {
        int head = -1;
        unsigned char q = 0, t = 0;
    };
    struct Occ {
        int orf, i, next;
    };
    static LIA_THREAD_OBJECT(table, std::vector<Slot>(26 * 26 * 26 * 26));
    std::vector<int> touched;
    std::vector<Occ> occurrences;
    std::vector<std::pair<int, int>> targets;
    for (int o = 0; o < int(orfs.size()); ++o) {
        const auto& a = orfs[o];
        for (int i = 0; i + 5 < int(a.peptide.size()); ++i) {
            if (!seed.permits(a.source_q, a.reverse, a.start + 3 * i, 18))
                continue;
            int k = open ? open->word(a, i) : key(a.peptide, i);
            if (k < 0)
                continue;
            auto& slot = table[k];
            if (a.source_q) {
                if (!slot.q)
                    touched.push_back(k);
                if (slot.q < 9 && ++slot.q < 9) {
                    occurrences.push_back({o, i, slot.head});
                    slot.head = int(occurrences.size()) - 1;
                }
            } else if (slot.q && slot.q <= 8) {
                if (slot.t < 9)
                    ++slot.t;
                if (slot.t <= 8)
                    targets.emplace_back(o, i);
            }
        }
    }
    // Within a target ORF all hits accumulate in query-ORF order.
    // Repeated seeds in one conserved island need a single expensive trace.
    std::vector<Vote> votes(orfs.size()), ranked;
    std::vector<int> used;
    int previous = -1;
    auto flush = [&] {
        for (int o : used) {
            auto& v = votes[o];
            if (v.best >= 44 || (v.agree && v.best >= 36))
                ranked.push_back(v);
            v = Vote{};
        }
        used.clear();
    };
    for (auto [o, j] : targets) {
        if (previous != o) {
            flush();
            previous = o;
        }
        const auto& b = orfs[o];
        const auto& slot = table[open ? open->word(b, j) : key(b.peptide, j)];
        if (slot.t > 8)
            continue;
        for (int h = slot.head; h >= 0; h = occurrences[h].next) {
            const auto& hit = occurrences[h];
            const auto& a = orfs[hit.orf];
            if (a.reverse != b.reverse)
                continue;
            int s = neighborhood(a.peptide, b.peptide, hit.i, j);
            if (s < 30)
                continue;
            auto& v = votes[hit.orf];
            if (!v.best)
                used.push_back(hit.orf);
            else if (std::abs((v.i - v.j) - (hit.i - j)) <= 5 && std::abs(v.i - hit.i) >= 6)
                ++v.agree;
            if (s > v.best) {
                v.q = hit.orf;
                v.t = o;
                v.i = hit.i;
                v.j = j;
                v.best = s;
            }
        }
    }
    flush();
    for (int k : touched)
        table[k] = Slot{};
    auto merit = [](const Vote& v) { return v.best + std::min(v.agree, 12) * 3; };
    std::vector<int> best(orfs.size());
    for (auto v : ranked) {
        best[v.q] = std::max(best[v.q], merit(v));
        best[v.t] = std::max(best[v.t], merit(v));
    }
    ranked.erase(std::remove_if(ranked.begin(), ranked.end(),
                                [&](auto v) {
                                    return merit(v) + (open ? 20 : 10) <
                                           std::max(best[v.q], best[v.t]);
                                }),
                 ranked.end());
    std::sort(ranked.begin(), ranked.end(), [&](auto a, auto b) {
        return std::make_tuple(-merit(a), a.q, a.t) < std::make_tuple(-merit(b), b.q, b.t);
    });
    return ranked;
}
