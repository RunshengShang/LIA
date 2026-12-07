#pragma once
#include "lite_refine.hpp"
#include <numeric>
#include <tuple>
namespace lite {
struct Anchor {
    uint32_t axis;
    int q, t;
};
struct Chain {
    uint32_t axis;
    int score;
    vector<Anchor> anchors;
};
inline void chains(const vector<Anchor>& hits, size_t first, size_t last, vector<Chain>& out) {
    int n = int(last - first);
    if (n < 2)
        return;
    auto h = hits.data() + first;
    vector<int> scores(n, word_length), pred(n, -1), ordering(n);
    for (int i = 0; i < n; ++i) {
        for (int j = i - 1; j >= 0 && j >= i - 72; --j) {
            int dq = h[i].q - h[j].q, dt = h[i].t - h[j].t;
            if (dq > 12000)
                break;
            if (dq <= 0 || dt <= 0 || dt > 16000)
                continue;
            int drift = std::abs(dt - dq);
            if (drift > std::min(4096, 64 + std::min(dq, dt) * 2))
                continue;
            int gain = std::min({dq, dt, word_length});
            int value = scores[j] + gain - (drift ? 2 + drift / 96 : 0) - std::max(dt, dq) / 3000;
            if (value > scores[i]) {
                scores[i] = value;
                pred[i] = j;
            }
            if (drift == 0 && gain == word_length && j == i - 1)
                break;
        }
    }
    std::iota(ordering.begin(), ordering.end(), 0);
    std::sort(ordering.begin(), ordering.end(),
              [&](int i, int j) { return scores[i] != scores[j] ? scores[i] > scores[j] : i > j; });
    vector<bool> used(n);
    for (int i : ordering) {
        if (scores[i] < 2 * word_length - 3)
            break;
        if (used[i])
            continue;
        vector<Anchor> take;
        vector<int> indices;
        for (int j = i; j >= 0 && !used[j]; j = pred[j]) {
            take.push_back(h[j]);
            indices.push_back(j);
        }
        if (take.size() < 2)
            continue;
        int span = take.front().q - take.back().q;
        if (span < 32)
            continue;
        if (take.size() == 2 &&
            (span > 1000 || std::abs(take.front().t - take.back().t - span) > 8 + span / 32))
            continue;
        for (int j : indices)
            used[j] = true;
        std::reverse(take.begin(), take.end());
        int score = scores[i] - (pred[indices.back()] < 0 ? 0 : scores[pred[indices.back()]]);
        if (score >= 2 * word_length - 3)
            out.push_back({h[i].axis, score, std::move(take)});
    }
}
inline void refine(const Chain& chain, const string& q, const Index& idx, int lo, int hi, int left,
                   int right, vector<Row>& rows) {
    uint32_t rid = chain.axis >> 1;
    Target t{idx.targets[rid].bases, bool(chain.axis & 1)};
    auto first = chain.anchors.front();
    int startq = first.q, startt = first.t, x = startq, y = startt;
    Trace path;
    auto begin = [&](Anchor a) {
        auto l = flank(q, a.q - 1, a.q - left, t, a.t - 1, a.t, -1);
        startq = a.q - l.q;
        startt = a.t - l.t;
        path = std::move(l.ops);
        add(path, 'm', word_length);
        x = a.q + word_length;
        y = a.t + word_length;
    };
    auto finish = [&] {
        auto r = flank(q, x, right - x, t, y, t.size() - y, 1);
        append(path, r.ops);
        emit(rows, path, startq, startt, q, t, rid, lo, hi);
    };
    begin(first);
    for (size_t i = 1; i < chain.anchors.size(); ++i) {
        auto a = chain.anchors[i];
        if (a.q < x || a.t < y) {
            if (a.q - x == a.t - y && a.q + word_length > x) {
                add(path, 'm', a.q + word_length - x);
                x = a.q + word_length;
                y = a.t + word_length;
            }
            continue;
        }
        if (!gap(q, x, a.q - x, t, y, a.t - y, path)) {
            finish();
            begin(a);
            continue;
        }
        add(path, 'm', word_length);
        x = a.q + word_length;
        y = a.t + word_length;
    }
    finish();
}
struct SeedRange {
    size_t first;
    int pos;
    uint16_t count;
    bool reverse, rare_sample;
};
inline void rescue(const Index& idx, const vector<SeedRange>& seeds_in_tile, const string& q,
                   int lo, int hi, int left, int right, vector<Row>& rows, size_t limit) {
    struct BandHit {
        int diagonal;
        Anchor h;
    };
    vector<BandHit> words;
    int from = std::max(left, lo - 384), until = std::min(right, hi + 384);
    auto it = std::lower_bound(seeds_in_tile.begin(), seeds_in_tile.end(), from,
                               [](const SeedRange& s, int pos) { return s.pos < pos; });
    for (; it != seeds_in_tile.end() && it->pos <= until - word_length; ++it) {
        if (it->count > limit || (limit > 256 && !it->rare_sample))
            continue;
        int p = it->pos;
        bool rev = it->reverse;
        for (size_t j = it->first; j < it->first + it->count; ++j) {
            Occ v = idx.words[j];
            uint32_t axis = v.id_strand ^ unsigned(rev);
            int pos = int(v.pos);
            if (axis & 1)
                pos = int(idx.targets[axis >> 1].bases.size()) - word_length - pos;
            int64_t diff = int64_t(pos) - p;
            int band = int((diff >= 0 ? diff : diff - 1023) / 1024);
            words.push_back({band, {axis, p, pos}});
        }
    }
    std::sort(words.begin(), words.end(), [](const BandHit& a, const BandHit& b) {
        return std::tie(a.h.axis, a.diagonal, a.h.q, a.h.t) <
               std::tie(b.h.axis, b.diagonal, b.h.q, b.h.t);
    });
    vector<Chain> candidates;
    vector<Anchor> lane;
    for (size_t i = 0; i < words.size();) {
        size_t j = i + 1;
        while (j < words.size() && words[j].h.axis == words[i].h.axis &&
               words[j].diagonal == words[i].diagonal)
            ++j;
        if (j - i >= 2 && words[j - 1].h.q - words[i].h.q >= 32) {
            lane.clear();
            for (size_t k = i; k < j; ++k)
                lane.push_back(words[k].h);
            chains(lane, 0, lane.size(), candidates);
        }
        i = j;
    }
    std::stable_sort(candidates.begin(), candidates.end(),
                     [](const Chain& a, const Chain& b) { return a.score > b.score; });
    for (size_t i = 0; i < std::min<size_t>(16, candidates.size()); ++i)
        refine(candidates[i], q, idx, lo, hi, from, until, rows);
}
inline vector<Row> tile(const Index& idx, const string& q, int lo, int hi) {
    constexpr int halo = 1024;
    int left = std::max(0, lo - halo), right = int(std::min(q.size(), size_t(hi) + halo));
    vector<Anchor> hits;
    vector<SeedRange> seeds_in_tile;
    seeds(q, left, right, idx.mask, [&](uint64_t key, int p, bool rev) {
        auto [first, count] = idx.range(key, 2048);
        if (!count)
            return;
        seeds_in_tile.push_back(
            {first, p, uint16_t(count), rev, !(hash_word(key) & (uint64_t(1) << 12))});
        if (count > 12)
            return;
        for (size_t j = first; j < first + count; ++j) {
            auto occ = idx.words[j];
            uint32_t axis = occ.id_strand ^ unsigned(rev);
            int pos = int(occ.pos);
            if (axis & 1)
                pos = int(idx.targets[axis >> 1].bases.size()) - word_length - pos;
            hits.push_back({axis, p, pos});
        }
    });
    std::sort(hits.begin(), hits.end(), [](Anchor a, Anchor b) {
        return std::tie(a.axis, a.q, a.t) < std::tie(b.axis, b.q, b.t);
    });
    vector<Chain> groups;
    for (size_t i = 0; i < hits.size();) {
        size_t j = i + 1;
        while (j < hits.size() && hits[j].axis == hits[i].axis)
            ++j;
        chains(hits, i, j, groups);
        i = j;
    }
    std::stable_sort(groups.begin(), groups.end(),
                     [](const Chain& a, const Chain& b) { return a.score > b.score; });
    vector<Row> rows;
    for (const auto& c : groups)
        refine(c, q, idx, lo, hi, left, right, rows);
    auto fill = [&](size_t limit, int minimum, int chunk) {
        vector<std::pair<int, int>> covered;
        for (const auto& r : rows)
            covered.emplace_back(r.a, r.b);
        covered.emplace_back(hi, hi);
        std::sort(covered.begin(), covered.end());
        int cursor = lo;
        for (auto [a, b] : covered) {
            if (a - cursor >= minimum)
                for (int x = cursor; x < a;) {
                    int end = int(std::min(int64_t(x) + chunk, int64_t(a)));
                    rescue(idx, seeds_in_tile, q, x, end, left, right, rows, limit);
                    x = end;
                }
            cursor = std::max(cursor, b);
        }
    };
    fill(256, 160, 32768);
    fill(2048, 640, 3072);
    std::sort(rows.begin(), rows.end(), [](const Row& a, const Row& b) {
        return std::tie(a.rid, a.a, a.b, a.rev, a.c, a.d, a.cigar) <
               std::tie(b.rid, b.a, b.b, b.rev, b.c, b.d, b.cigar);
    });
    rows.erase(std::unique(rows.begin(), rows.end(),
                           [](const Row& a, const Row& b) {
                               return std::tie(a.rid, a.a, a.b, a.rev, a.c, a.d, a.cigar) ==
                                      std::tie(b.rid, b.a, b.b, b.rev, b.c, b.d, b.cigar);
                           }),
               rows.end());
    return rows;
}
}  // namespace lite
