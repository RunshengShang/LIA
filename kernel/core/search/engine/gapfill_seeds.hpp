#pragma once
#include <algorithm>
#include <cstdint>
#include <string_view>
#include <tuple>
#include <vector>

namespace lia_fill_seeds {
constexpr int tile = 2048, slack = 384;
using Word = std::pair<uint32_t, int>;
inline std::vector<Word> sample(std::string_view bases) {
    std::vector<Word> words;
    uint32_t k = 0;
    int valid = 0;
    for (int i = 0; i < int(bases.size()); ++i) {
        char c = bases[i];
        int b = c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : c == 'T' ? 3 : -1;
        if (b < 0) {
            k = 0;
            valid = 0;
            continue;
        }
        k = ((k << 2) | uint32_t(b)) & 0x3fffffffu;
        ++valid;
        uint32_t h = k;
        h ^= h >> 16;
        h *= 0x7feb352du;
        h ^= h >> 15;
        if (valid >= 15 && !(h & 31))
            words.emplace_back(k, i - 14);
    }
    std::sort(words.begin(), words.end());
    return words;
}
struct Hit {
    int cell, band, q, t;
};
template <class Visit>
unsigned windows(const std::vector<Word>& query, std::string_view target, int qlen, Visit visit) {
    const auto t = sample(target);
    std::vector<Hit> hits;
    for (size_t i = 0, j = 0; i < query.size() && j < t.size();) {
        uint32_t a = query[i].first, b = t[j].first;
        if (a < b) {
            ++i;
            continue;
        }
        if (b < a) {
            ++j;
            continue;
        }
        size_t ni = i + 1, nj = j + 1;
        while (ni < query.size() && query[ni].first == a)
            ++ni;
        while (nj < t.size() && t[nj].first == b)
            ++nj;
        if (ni - i == 1 && nj - j == 1) {
            int x = query[i].second, y = t[j].second, d = y - x;
            hits.push_back({x / tile, d >= 0 ? d / 256 : -((-d + 255) / 256), x, y});
        }
        i = ni;
        j = nj;
    }
    std::sort(hits.begin(), hits.end(), [](const Hit& a, const Hit& b) {
        return std::tie(a.cell, a.band, a.q) < std::tie(b.cell, b.band, b.q);
    });
    unsigned count = 0;
    for (size_t i = 0; i < hits.size();) {
        const int cell = hits[i].cell;
        size_t best = 0;
        int diag = 0;
        do {
            size_t start = i;
            int lastq = hits[i].q, lastt = hits[i].t;
            size_t independent = 1;
            ++i;
            while (i < hits.size() && hits[i].cell == cell && hits[i].band == hits[start].band) {
                if (hits[i].q - lastq >= 15 && hits[i].t - lastt >= 15) {
                    ++independent;
                    lastq = hits[i].q;
                    lastt = hits[i].t;
                }
                ++i;
            }
            if (independent > best) {
                best = independent;
                auto& h = hits[start + (i - start) / 2];
                diag = h.t - h.q;
            }
        } while (i < hits.size() && hits[i].cell == cell);
        if (best < 2)
            continue;
        const int qa = cell * tile, qb = std::min(qlen, qa + tile);
        const int ta = int(std::max<int64_t>(0, int64_t(qa) + diag - slack));
        const int tb = int(std::min<int64_t>(target.size(), int64_t(qb) + diag + slack));
        if (ta < tb) {
            visit(qa, qb, ta, tb);
            ++count;
        }
    }
    return count;
}
}  // namespace lia_fill_seeds
