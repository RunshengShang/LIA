#pragma once
#include <alignment/flanking_islands.hpp>
#include <alignment/boundary_competition.hpp>
namespace domain_refine {
struct DomainNeighborhood {
    uint64_t left = 0, right = 0;
    int available = 0;
};
struct WordPosition {
    int orf, offset;
};
struct DomainPeak {
    int q, t, i, j, peak = 0;
};

inline int exon_word(const std::string& s, int i) {
    char a = s[i], b = s[i + 1], c = s[i + 3];
    if (a == b || a == c || b == c)
        return -1;
    return ((a - 'A') * 26 + b - 'A') * 26 + c - 'A';
}
inline int exon_seed_support(const std::string& q, const std::string& t, int i, int j) {
    int total = 0;
    for (int k = 0; k < 4; ++k)
        total += protein_splice::score_aa(q[i + k], t[j + k]);
    for (int dir : {-1, 1}) {
        int gain = 0, peak = 0;
        for (int k = 0; k < 22; ++k) {
            int step = dir < 0 ? -k - 1 : k + 4, x = i + step, y = j + step;
            if (x < 0 || y < 0 || x >= int(q.size()) || y >= int(t.size()))
                break;
            gain += protein_splice::score_aa(q[x], t[y]);
            peak = std::max(gain, peak);
            if (gain + 13 < peak)
                break;
        }
        total += peak;
    }
    return total;
}
inline int linked_domains(const std::vector<Pair>& jobs, const std::vector<Orf>& entries,
                          Ledger& map) {
    if (jobs.empty())
        return 0;
    std::vector<DomainNeighborhood> context(entries.size());
    std::vector<Pair> landmarks;
    for (const auto& job : jobs) {
        if (job.support.syn < 2 || job.support.count < 9)
            continue;
        landmarks.push_back(job);
        if (landmarks.size() == 64)
            break;
    }
    auto orphan_word = [&](const Orf& orf, int offset) {
        const auto& axis = orf.source_q ? map.to : map.from;
        int missing = 0;
        for (int k = 0; k < 4; ++k) {
            int mid = physical(orf.start + 3 * (offset + k) + 1, axis.size(), orf.reverse);
            missing += axis[mid] < 0;
        }
        return missing >= 3;
    };
    std::unordered_map<int, std::vector<WordPosition>> words;
    for (int id = 0; id < int(entries.size()); ++id) {
        const auto& o = entries[id];
        auto& f = context[id];
        if (o.peptide.size() < 45)
            continue;
        const auto& axis = o.source_q ? map.to : map.from;
        for (int i = 0; i < int(o.peptide.size()); i += 2)
            f.available += axis[physical(o.start + 3 * i, axis.size(), o.reverse)] < 0;
        if (f.available < 5)
            continue;
        for (int k = 0; k < int(landmarks.size()); ++k) {
            const auto& l = landmarks[k];
            const auto& middle = entries[o.source_q ? l.q : l.t];
            if (o.reverse != middle.reverse || &o == &middle)
                continue;
            int start = middle.start + 3 * (o.source_q ? l.support.first_q : l.support.first_t);
            int end = middle.start + 3 * (o.source_q ? l.support.last_q : l.support.last_t);
            if (o.start < start && start - o.start <= 64000)
                f.right |= uint64_t(1) << k;
            if (o.start + 3 * int(o.peptide.size()) > end && o.start - end < 64000 &&
                o.start >= start)
                f.left |= uint64_t(1) << k;
        }
        if (!o.source_q || !(f.left | f.right))
            continue;
        for (int i = 0; i + 3 < int(o.peptide.size()); ++i) {
            if (!orphan_word(o, i))
                continue;
            int key = exon_word(o.peptide, i);
            if (key < 0)
                continue;
            auto& bucket = words[key];
            if (bucket.size() < 17)
                bucket.push_back({id, i});
        }
    }
    std::map<std::pair<int, int>, DomainPeak> peaks;
    for (int id = 0; id < int(entries.size()); ++id) {
        const auto& t = entries[id];
        const auto& f = context[id];
        if (t.source_q || !(f.left | f.right))
            continue;
        for (int j = 0; j + 3 < int(t.peptide.size()); ++j) {
            if (!orphan_word(t, j))
                continue;
            auto it = words.find(exon_word(t.peptide, j));
            if (it == words.end() || it->second.size() > 16)
                continue;
            for (auto hit : it->second) {
                const auto& g = context[hit.orf];
                if (!(g.left & f.left) && !(g.right & f.right))
                    continue;
                const auto& q = entries[hit.orf];
                int score = exon_seed_support(q.peptide, t.peptide, hit.offset, j);
                if (score < 28)
                    continue;
                auto& peak = peaks[{hit.orf, id}];
                if (score > peak.peak)
                    peak = {hit.orf, id, hit.offset, j, score};
            }
        }
    }
    std::vector<DomainPeak> ranked;
    for (const auto& kv : peaks)
        ranked.push_back(kv.second);
    std::stable_sort(ranked.begin(), ranked.end(), [](auto a, auto b) { return a.peak > b.peak; });
    struct Candidate {
        DomainPeak seed;
        int x, y;
        Trace trace;
    };
    std::vector<Candidate> candidates;
    int cells = 2600000;
    for (const auto& p : ranked) {
        const auto& a = entries[p.q];
        const auto& b = entries[p.t];
        int x = std::max(0, p.i - 180), y = std::max(0, p.j - 180);
        int m = std::min(int(a.peptide.size()), p.i + 184) - x,
            n = std::min(int(b.peptide.size()), p.j + 184) - y;
        if (m * n > cells)
            continue;
        cells -= m * n;
        auto tr = local(std::string_view(a.peptide).substr(x, m),
                        std::string_view(b.peptide).substr(y, n));
        if (tr.score < 61 || tr.codons.size() < 24)
            continue;
        int exact = 0, syn = 0;
        unsigned letters = 0;
        for (auto [i, j] : tr.codons) {
            if (a.peptide[i + x] != b.peptide[j + y])
                continue;
            ++exact;
            letters |= 1u << (a.peptide[i + x] - 'A');
            bool changed = false;
            for (int k = 0; k < 3; ++k)
                changed |= !map.same({physical(a.start + 3 * (x + i) + k, map.q.size(), a.reverse),
                                      physical(b.start + 3 * (y + j) + k, map.t.size(), b.reverse),
                                      a.reverse != b.reverse});
            syn += changed;
        }
        if (exact >= 10 && syn >= 3 && __builtin_popcount(letters) >= 6)
            candidates.push_back({p, x, y, std::move(tr)});
    }
    int gain = 0, island_budget = 1200000, boundary_budget = 680000;
    for (const auto& c : candidates) {
        bool rival = false;
        for (const auto& b : candidates)
            if (&b != &c && (b.seed.q == c.seed.q || b.seed.t == c.seed.t) &&
                b.trace.score >= c.trace.score - 14) {
                rival = true;
                break;
            }
        if (rival)
            continue;
        const auto& a = entries[c.seed.q];
        const auto& b = entries[c.seed.t];
        std::vector<Point> free;
        for (auto [i, j] : c.trace.codons) {
            for (int k = 0; k < 3; ++k) {
                Point pos{physical(a.start + 3 * (c.x + i) + k, map.q.size(), a.reverse),
                          physical(b.start + 3 * (c.y + j) + k, map.t.size(), b.reverse),
                          a.reverse != b.reverse};
                if (map.to[pos.q] < 0 && map.from[pos.t] < 0)
                    free.push_back(pos);
            }
        }
        gain += map.add(free);
        auto begin = c.trace.codons.front(), end = c.trace.codons.back();
        gain +=
            flanking_island(a, b, c.x + begin.first, c.y + begin.second, -1, map, island_budget);
        gain += flanking_island(a, b, c.x + end.first, c.y + end.second, 1, map, island_budget);
        gain += boundary_competition(a, b, c.x + begin.first, c.y + begin.second, -1, map,
                                     boundary_budget);
        gain +=
            boundary_competition(a, b, c.x + end.first, c.y + end.second, 1, map, boundary_budget);
    }
    for (const auto& job : jobs) {
        const auto& s = job.support;
        if (s.syn < 3 || s.count < 12)
            continue;
        gain += flanking_island(entries[job.q], entries[job.t], s.first_q, s.first_t, -1, map,
                                island_budget);
        gain += flanking_island(entries[job.q], entries[job.t], s.last_q, s.last_t, 1, map,
                                island_budget);
        gain += boundary_competition(entries[job.q], entries[job.t], s.first_q, s.first_t, -1, map,
                                     boundary_budget);
        gain += boundary_competition(entries[job.q], entries[job.t], s.last_q, s.last_t, 1, map,
                                     boundary_budget);
    }
    return gain;
}
}  // namespace domain_refine
