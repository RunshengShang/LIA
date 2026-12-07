#pragma once
// Search both strands of the remaining sequence. Each strand is partitioned
// at occupied coordinates so a previous alignment cannot subsidize a new one.
namespace collinear {
struct FreeHit {
    int q, t, length, score;
    bool reverse;
};
struct Extra {
    Block block;
    bool reverse;
    int score;
};

inline std::vector<Extra> search_free(const std::string& q, const std::string& t,
                                      const Result& backbone,
                                      const std::vector<bool>* used_q = nullptr,
                                      const std::vector<bool>* used_t = nullptr,
                                      bool transition_seed = false) {
    const bool spaced = used_q != nullptr;
    const int k = spaced ? 12 : 9;
    std::string fq = q, ft = t;
    if (spaced) {
        for (std::size_t i = 0; i < q.size(); ++i)
            if ((*used_q)[i])
                fq[i] = 'N';
        for (std::size_t i = 0; i < t.size(); ++i)
            if ((*used_t)[i])
                ft[i] = 'N';
    } else
        for (const auto& b : backbone.blocks) {
            int x = b.q, y = b.t;
            for (char op : b.ops) {
                if (op != 'I' && op != 'D') {
                    fq[x] = 'N';
                    ft[backbone.reverse ? int(t.size()) - 1 - y : y] = 'N';
                }
                x += op != 'D';
                y += op != 'I';
            }
        }
    auto make_keys = [&](const std::string& sequence) {
        auto result = competitive::forward_keys(sequence, k);
        if (spaced) {
            // Drop positions 2,5,8, leaving nine specified nucleotides.
            // Alternate six exact and six purine/pyrimidine positions.
            // A/G and C/T have the same low bit in competitive::base.
            constexpr auto spaced_mask = 0xffffffu ^ ((3u << 18) | (3u << 12) | (3u << 6));
            constexpr auto transition_mask = 0xddddddU;
            auto mask = transition_seed ? transition_mask : spaced_mask;
            for (auto& key : result)
                if (key != UINT32_MAX)
                    key &= mask;
        }
        return result;
    };
    auto keys = make_keys(fq);
    if (std::none_of(keys.begin(), keys.end(), [](auto key) { return key != UINT32_MAX; }))
        return {};
    competitive::SeedLookup lookup(keys);
    std::string rc = competitive::revcomp(ft);
    std::vector<FreeHit> hits;
    for (bool rev : {false, true}) {
        const std::string& target = rev ? rc : ft;
        auto words = make_keys(target);
        std::vector<int> ends(q.size() + t.size() + 1, -1);
        int examined = 0;
        for (int y = 0; y + k <= int(t.size()) && examined < 600000; ++y) {
            if (words[y] == UINT32_MAX)
                continue;
            auto slot = lookup.find(words[y]);
            if (!slot || slot->count > 12 ||
                !competitive::diverse(std::string_view(target).substr(y, k)))
                continue;
            for (int x = slot->head; x >= 0; x = lookup.next[x]) {
                ++examined;
                auto& end = ends[int(q.size()) + y - x];
                if (x < end)
                    continue;
                int score = 0, left = 0, right = 0;
                for (int i = 0; i < k; ++i)
                    score += competitive::substitution(fq[x + i], target[y + i]);
                for (int dir : {-1, 1}) {
                    int peak = 0, gain = 0, extent = 0;
                    for (int i = 1; i <= 512; ++i) {
                        int step = dir < 0 ? -i : k - 1 + i;
                        int a = x + step, b = y + step;
                        if (a < 0 || b < 0 || a >= int(q.size()) || b >= int(t.size()) ||
                            competitive::base(fq[a]) < 0 || competitive::base(target[b]) < 0)
                            break;
                        gain += competitive::substitution(fq[a], target[b]);
                        if (gain > peak) {
                            peak = gain;
                            extent = i;
                        }
                        if (peak - gain > 700)
                            break;
                    }
                    score += peak;
                    (dir < 0 ? left : right) = extent;
                }
                end = x + k + right;
                if (score >= 1600 && hits.size() < 50000)
                    hits.push_back({x - left, y - left, k + left + right, score, rev});
            }
        }
    }
    std::sort(hits.begin(), hits.end(), [](const auto& a, const auto& b) {
        return std::make_tuple(-a.score, a.q, a.reverse, a.t) <
               std::make_tuple(-b.score, b.q, b.reverse, b.t);
    });
    std::vector<Extra> extras;
    std::int64_t cells = 0;
    for (auto h : hits) {
        if (cells >= 96000000)
            break;
        auto& target = h.reverse ? rc : ft;
        if (std::string_view(fq).substr(h.q, h.length).find('N') != std::string_view::npos ||
            std::string_view(target).substr(h.t, h.length).find('N') != std::string_view::npos)
            continue;
        auto available = [](const std::string& s, int pos, int dir) {
            int n = 0;
            while (n < 384 && pos >= 0 && pos < int(s.size()) && competitive::base(s[pos]) >= 0) {
                ++n;
                pos += dir;
            }
            return n;
        };
        int qe = h.q + h.length, te = h.t + h.length;
        int ql = available(fq, h.q - 1, -1), tl = available(target, h.t - 1, -1);
        auto l = flank(std::string_view(fq).substr(h.q - ql, ql),
                       std::string_view(target).substr(h.t - tl, tl), true);
        auto r = flank(std::string_view(fq).substr(qe, available(fq, qe, 1)),
                       std::string_view(target).substr(te, available(target, te, 1)), false);
        cells += l.cells + r.cells;
        int score = h.score + l.score + r.score;
        if (score < 2700)
            continue;
        std::string ops = std::move(l.ops);
        for (int i = 0; i < h.length; ++i)
            ops += fq[h.q + i] == target[h.t + i] ? '=' : 'X';
        ops += r.ops;
        int identical = int(std::count(ops.begin(), ops.end(), '='));
        if (identical < 24 || 100LL * identical < 60LL * static_cast<int>(ops.size()))
            continue;
        Block b{h.q - l.nq, h.t - l.nt, qe + r.nq, te + r.nt, std::move(ops)};
        // Reserve whole spans on both axes during competition. This also
        // bounds repeated extensions around the same high-scoring segment.
        std::fill(fq.begin() + b.q, fq.begin() + b.qe, 'N');
        std::fill(target.begin() + b.t, target.begin() + b.te, 'N');
        auto& other = h.reverse ? ft : rc;
        std::fill(other.begin() + t.size() - b.te, other.begin() + t.size() - b.t, 'N');
        extras.push_back({std::move(b), h.reverse, score});
    }
    return extras;
}
}  // namespace collinear
