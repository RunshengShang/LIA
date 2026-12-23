#pragma once
// Transition-tolerant DNA words in sequence-selected corridors. The lookup
// table compacts the informative bits into a 16-bit key without collisions.
inline unsigned corridor_key(uint32_t word) {
    static constexpr unsigned shape = (3u << 24) | (1u << 22) | (3u << 20) | (3u << 16) |
                                      (1u << 14) | (3u << 10) | (1u << 8) | (3u << 4) | (1u << 2) |
                                      3u;
    struct Packed {
        std::array<unsigned short, 8192> lo{}, hi{};
        Packed() {
            for (unsigned i = 0; i < 8192; ++i) {
                unsigned bit = 0;
                for (unsigned j = 0; j < 26; ++j)
                    if (shape & (1u << j)) {
                        if (j < 13)
                            lo[i] |= ((i >> j) & 1) << bit;
                        else
                            hi[i] |= ((i >> (j - 13)) & 1) << bit;
                        ++bit;
                    }
            }
        }
    };
    static const Packed table;
    return table.lo[word & 8191] | table.hi[word >> 13];
}
inline void corridor_rescue(const Rectangle& rect, const std::string& q, const std::string& target,
                            const std::vector<bool>& qu, const std::vector<bool>& tu,
                            std::vector<Match>& hits, SeedWindow seed) {
    auto a = std::string_view(q).substr(rect.qs, rect.qe - rect.qs);
    auto b = std::string_view(target).substr(rect.ts, rect.te - rect.ts);
    struct Slot {
        int head = -1;
        unsigned char count = 0;
    };
    static LIA_THREAD_OBJECT(slots, std::vector<Slot>(65536));
    std::vector<unsigned> touched;
    std::vector<int> next(a.size() / 2 + 1, -1);
    scan(seed.q, 13, 2, [&](int x, uint32_t k) {
        if (qu[rect.qs + x + 6])
            return;
        unsigned key = corridor_key(k);
        auto& s = slots[key];
        if (!s.count)
            touched.push_back(key);
        if (s.count < 13 && ++s.count <= 12) {
            next[x / 2] = s.head;
            s.head = x / 2;
        }
    });
    std::vector<int> last(a.size() + b.size() + 1, -1);
    scan(seed.t, 13, 1, [&](int y, uint32_t k) {
        int physical = rect.ts + y + 6;
        if (tu[rect.rev ? int(tu.size()) - 1 - physical : physical])
            return;
        const auto& s = slots[corridor_key(k)];
        if (s.count > 12)
            return;
        for (int slot = s.head; slot >= 0; slot = next[slot]) {
            int x = slot * 2;
            int& seen = last[a.size() + y - x];
            if (seen >= y + 13)
                continue;
            int center = 0;
            for (int k = 0; k < 13; ++k)
                center += competitive::substitution(a[x + k], b[y + k]);
            if (center < 320)
                continue;
            auto flank = [&](int i, int j, int step) {
                int best = 0, score = 0, length = 0;
                for (int n = 1; i >= 0 && j >= 0 && i < int(a.size()) && j < int(b.size());
                     i += step, j += step, ++n) {
                    score += competitive::substitution(a[i], b[j]);
                    if (score > best) {
                        best = score;
                        length = n;
                    }
                    if (score + 650 < best)
                        break;
                }
                return std::make_pair(best, length);
            };
            auto l = flank(x - 1, y - 1, -1), r = flank(x + 13, y + 13, 1);
            int merit = center + l.first + r.first;
            if (merit < 2000)
                continue;
            int n = 13 + l.second + r.second, qs = x - l.second, ts = y - l.second;
            seen = ts + n;
            auto left = collinear::flank(a.substr(0, qs), b.substr(0, ts), true);
            auto right = collinear::flank(a.substr(qs + n), b.substr(ts + n), false);
            auto ops = left.ops + std::string(n, 'M') + right.ops;
            hits.push_back({rect.qs + qs - left.nq, rect.ts + ts - left.nt, rect.rev,
                            80 + (merit + left.score + right.score) / 42, std::move(ops)});
        }
    });
    for (unsigned k : touched)
        slots[k] = Slot{};
}

// Extend only from a contiguous paired run whose translated flank has
// independent synonymous changes. Try both coding orientations.
#include <engine/firstpass_query_reverse.hpp>
inline void coding_boundary(int x, int y, int n, bool reverse, const std::string& q,
                            const std::string& qr, const std::string& t, const std::string& rc,
                            const std::vector<bool>& qu, const std::vector<bool>& tu,
                            std::vector<Match>& hits, bool lazy_qrc = false) {
    if (n < 30)
        return;
    for (bool flip : {false, true}) {
        const firstpass_qrc::Codons a{flip && !lazy_qrc ? qr : q, flip && lazy_qrc};
        const auto& b = (flip != reverse) ? rc : t;
        int u = flip ? int(q.size()) - x - n : x, v = flip ? int(t.size()) - y - n : y;
        for (int dir : {1, -1}) {
            int edge = dir > 0 ? u + n : u - 1, other = dir > 0 ? v + n : v - 1;
            if (edge < 0 || other < 0 || edge >= int(a.size()) || other >= int(b.size()))
                continue;
            if (qu[flip ? int(q.size()) - 1 - edge : edge] ||
                tu[(flip != reverse) ? int(t.size()) - 1 - other : other])
                continue;
            for (int phase = 0; phase < 3; ++phase) {
                int i = (dir > 0 ? u + n : u - 3) + dir * phase,
                    j = (dir > 0 ? v + n : v - 3) + dir * phase;
                int same = 0, syn = 0, score = 0;
                unsigned letters = 0;
                for (int k = 1; k <= 14; ++k) {
                    int p = i - dir * 3 * k, r = j - dir * 3 * k;
                    if (p < u || p + 3 > u + n || r < v || r + 3 > v + n)
                        break;
                    char aa = a.aa(p), bb = protein_splice::aa(b, r);
                    if (aa == 'X' || bb == 'X' || aa == '*' || bb == '*')
                        break;
                    score += protein_splice::score_aa(aa, bb);
                    if (aa == bb) {
                        ++same;
                        letters |= 1u << (aa - 'A');
                        syn += !a.same(p, b, r);
                    }
                }
                if (same < 7 || syn < 2 || score < 35 || __builtin_popcount(letters) < 4)
                    continue;
                int best = 0, sum = 0, extent = 0;
                for (int k = 0;; ++k) {
                    int p = i + dir * 3 * k, r = j + dir * 3 * k;
                    if (p < 0 || r < 0 || p + 3 > int(a.size()) || r + 3 > int(b.size()))
                        break;
                    char aa = a.aa(p), bb = protein_splice::aa(b, r);
                    if (aa == 'X' || bb == 'X')
                        break;
                    if (aa == '*' || bb == '*') {
                        if (aa == bb && sum >= best - 4)
                            extent = k + 1;
                        break;
                    }
                    sum += protein_splice::score_aa(aa, bb);
                    if (sum > best) {
                        best = sum;
                        extent = k + 1;
                    }
                    if (sum + 12 < best)
                        break;
                }
                if (!extent)
                    continue;
                int length = phase + 3 * extent;
                int qs = dir > 0 ? u + n : u - length, ts = dir > 0 ? v + n : v - length;
                hits.push_back({flip ? int(q.size()) - qs - length : qs,
                                flip ? int(t.size()) - ts - length : ts, reverse,
                                100 + score + best, std::string(length, 'M'), true});
            }
        }
    }
}
