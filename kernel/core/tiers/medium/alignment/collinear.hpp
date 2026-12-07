#pragma once
#include <alignment/search.hpp>
#include <numeric>

namespace collinear {
constexpr int word = 11;
struct Anchor {
    int q, t, size;
};
struct Block {
    int q, t, qe, te;
    std::string ops;
};
struct Result {
    bool reverse = false;
    int exact = 0, anchors = 0;
    bool sparse_probe = false;
    std::vector<Block> blocks;
};

// One lookup per word per axis. Merge successive reciprocal unique hits on
// a diagonal before scoring, so a long exact segment only enters the DP once.
inline std::vector<Anchor> anchors(const std::string& q, const std::string& t,
                                   const competitive::SeedLookup& query) {
    auto keys = competitive::forward_keys(t, word);
    std::vector<int> target_position(q.size(), -1);
    std::vector<std::pair<int, int>> candidates;
    for (int y = 0; y + word <= int(t.size()); ++y) {
        if (keys[y] == UINT32_MAX)
            continue;
        auto slot = query.find(keys[y]);
        if (!slot || slot->count != 1)
            continue;
        auto& pos = target_position[slot->head];
        if (pos == -1) {
            pos = y;
            candidates.emplace_back(slot->head, y);
        } else
            pos = -2;
    }
    std::vector<int> last(q.size() + t.size() + 1, -1);
    std::vector<Anchor> hits;
    for (auto [x, y] : candidates) {
        if (target_position[x] != y)
            continue;
        int& id = last[int(q.size()) + y - x];
        if (id >= 0 && hits[id].q + hits[id].size >= x) {
            hits[id].size = x + word - hits[id].q;
        } else {
            id = int(hits.size());
            hits.push_back({x, y, word});
        }
    }
    auto unsupported = [&](Anchor a) {
        if (a.size >= 24)
            return false;
        int score = a.size * 91;
        for (int dir : {-1, 1}) {
            int start = dir < 0 ? -1 : a.size;
            int gain = 0, best = 0;
            for (int i = 0; i < 36; ++i) {
                int x = a.q + start + dir * i, y = a.t + start + dir * i;
                if (x < 0 || y < 0 || x >= int(q.size()) || y >= int(t.size()))
                    break;
                gain += competitive::substitution(q[x], t[y]);
                best = std::max(best, gain);
                if (best - gain > 600)
                    break;
            }
            score += best;
        }
        return score < 1850;
    };
    hits.erase(std::remove_if(hits.begin(), hits.end(), unsupported), hits.end());
    return hits;
}

// Maximum exact-base support with disjoint, monotone intervals on both axes.
// Activate predecessors at their query end and query prefix maxima by target end.
inline std::vector<Anchor> chain(std::vector<Anchor>& hits, int target_length) {
    std::sort(hits.begin(), hits.end(), [](Anchor a, Anchor b) {
        return std::tie(a.q, a.t, a.size) < std::tie(b.q, b.t, b.size);
    });
    std::vector<int> ends(hits.size());
    std::iota(ends.begin(), ends.end(), 0);
    std::sort(ends.begin(), ends.end(),
              [&](int a, int b) { return hits[a].q + hits[a].size < hits[b].q + hits[b].size; });
    using Entry = std::pair<int, int>;
    std::vector<Entry> tree(target_length + 2, {0, -1});
    std::vector<int> score(hits.size()), previous(hits.size());
    Entry best{0, -1};
    int active = 0;
    for (int i = 0; i < int(hits.size()); ++i) {
        auto a = hits[i];
        while (active < int(ends.size())) {
            int j = ends[active];
            auto h = hits[j];
            if (h.q + h.size > a.q)
                break;
            for (int k = h.t + h.size + 1; k < int(tree.size()); k += k & -k)
                tree[k] = std::max(tree[k], Entry{score[j], j});
            ++active;
        }
        Entry parent{0, -1};
        for (int k = a.t + 1; k > 0; k -= k & -k)
            parent = std::max(parent, tree[k]);
        score[i] = parent.first + a.size;
        previous[i] = parent.second;
        best = std::max(best, Entry{score[i], i});
    }
    std::vector<Anchor> path;
    for (int i = best.second; i >= 0; i = previous[i])
        path.push_back(hits[i]);
    std::reverse(path.begin(), path.end());
    return path;
}

inline competitive::Alignment flank(std::string_view q, std::string_view t, bool left,
                                    bool probe_only_if_cold = true) {
    constexpr int limit = 768;
    std::array<char, limit> qbuf, tbuf;
    auto slice = [&](std::string_view s, int cap, auto& buf) {
        size_t n = std::min(s.size(), size_t(cap));
        if (!left)
            return s.substr(0, n);
        std::reverse_copy(s.end() - n, s.end(), buf.begin());
        return std::string_view(buf.data(), n);
    };
    competitive::Config cfg;
    cfg.extension_fixed_band = true;
    cfg.extension_xdrop = 3200;
    cfg.band = 64;
    cfg.gap_extend = 18;
    if (!probe_only_if_cold) {
        auto a = slice(q, limit, qbuf), b = slice(t, limit, tbuf);
        auto extension = lia_hoxd_extension::align(a, b, cfg, true);
        if (left)
            std::reverse(extension.ops.begin(), extension.ops.end());
        return extension;
    }
    cfg.extension_xdrop = -1;
    // A short fixed-origin probe discards cold tails before allocating the
    // longer traceback. Promising ends get the full search window.
    constexpr int probe = 128;
    cfg.band = 12;
    auto qa = slice(q, probe, qbuf), tb = slice(t, probe, tbuf);
    auto extension = lia_hoxd_extension::align(qa, tb, cfg, true);
    int offset = 0, edge = 0;
    for (char op : extension.ops) {
        offset += (op == 'I') - (op == 'D');
        edge = std::max(edge, std::abs(offset));
    }
    // A widening pass lets long indels compete if the narrow trace hits the edge.
    if (edge >= cfg.band - 3) {
        cfg.band = 32;
        auto spent = extension.cells;
        extension = lia_hoxd_extension::align(qa, tb, cfg, true);
        extension.cells += spent;
    }
    if ((q.size() > probe || t.size() > probe) &&
        std::max(extension.nq, extension.nt) >= probe / 2) {
        auto spent = extension.cells;
        cfg.band = 64;
        auto a = slice(q, limit, qbuf), b = slice(t, limit, tbuf);
        extension = lia_hoxd_extension::align(a, b, cfg, true);
        extension.cells += spent;
    }
    if (left)
        std::reverse(extension.ops.begin(), extension.ops.end());
    return extension;
}

inline Result find(const std::string& q, const std::string& t) {
    Result result;
    if (std::min(q.size(), t.size()) < 2048 || std::max(q.size(), t.size()) > 4000000)
        return result;
    auto rc = competitive::revcomp(t);
    competitive::SeedLookup index(competitive::forward_keys(q, word));
    std::array<std::vector<Anchor>, 2> paths;
    std::array<int, 2> support{}, available{};
    for (int strand = 0; strand < 2; ++strand) {
        auto hits = anchors(q, strand ? rc : t, index);
        for (auto h : hits)
            available[strand] += h.size;
        paths[strand] = chain(hits, int(t.size()));
        for (auto h : paths[strand])
            support[strand] += h.size;
    }
    result.reverse = support[1] > support[0];
    int strand = result.reverse, exact = support[strand];
    result.sparse_probe =
        2LL * std::max(q.size(), t.size()) <= 3LL * std::min(q.size(), t.size()) &&
        80LL * (support[0] + support[1]) < static_cast<long long>(std::min(q.size(), t.size()));
    if (exact < 256 || 150LL * exact < static_cast<long long>(std::min(q.size(), t.size())) ||
        12LL * support[1 - strand] > exact || 2LL * exact < available[strand])
        return result;
    const auto& path = paths[strand];
    std::string_view query = q, target = strand ? rc : t;
    result.exact = exact;
    result.anchors = int(path.size());
    auto make_block = [](Anchor h) {
        return Block{h.q, h.t, h.q + h.size, h.t + h.size, std::string(h.size, '=')};
    };
    auto balanced = [](const std::string& s) {
        long long gc = 0, valid = 0;
        for (char b : s) {
            gc += b == 'G' || b == 'C';
            valid += competitive::base(b) >= 0;
        }
        return valid && 4 * gc >= valid && 4 * gc <= 3 * valid;
    };
    const bool typical = balanced(q) && balanced(t);
    Block block = make_block(path.front());
    for (std::size_t i = 1; i < path.size(); ++i) {
        auto h = path[i];
        int dq = h.q - block.qe, dt = h.t - block.te;
        bool joined = false;
        // Two unique anchors constrain a single long insertion or deletion.
        // Test every breakpoint in linear time, scoring both aligned ends.
        int small = std::min(dq, dt), delta = std::abs(dq - dt);
        if (typical && small <= 128 && delta >= 24 && delta <= 100000 &&
            3LL * exact >= static_cast<long long>(std::min(q.size(), t.size()))) {
            auto left = query.substr(block.qe, dq), right = target.substr(block.te, dt);
            int offset_q = dq > dt ? delta : 0, offset_t = dt > dq ? delta : 0;
            auto value = [&](int j, bool suffix) {
                return competitive::substitution(left[j + (suffix ? offset_q : 0)],
                                                 right[j + (suffix ? offset_t : 0)]);
            };
            int score = 0;
            for (int j = 0; j < small; ++j)
                score += value(j, true);
            int best = score, cut = 0;
            for (int j = 0; j < small; ++j) {
                score += value(j, false) - value(j, true);
                if (score > best) {
                    best = score;
                    cut = j + 1;
                }
            }
            if (small && best >= std::max(0, small * 20)) {
                for (int j = 0; j <= small; ++j) {
                    if (j == cut)
                        block.ops.append(delta, dq > dt ? 'I' : 'D');
                    if (j < small)
                        block.ops += value(j, j >= cut) > 0 ? '=' : 'X';
                }
                block.ops.append(h.size, '=');
                block.qe = h.q + h.size;
                block.te = h.t + h.size;
                joined = true;
            }
        }
        if (!joined && std::max(dq, dt) <= 1536 && std::abs(dq - dt) <= 256) {
            competitive::Config cfg;
            cfg.band = 24;
            // Dense reciprocal anchors imply a lower local indel rate.
            // Penalize extra gap openings between these flanks.
            cfg.gap_open =
                typical && 3LL * exact >= static_cast<long long>(std::min(q.size(), t.size()))
                    ? 650
                    : 400;
            bool dense =
                typical && 3LL * exact >= static_cast<long long>(std::min(q.size(), t.size()));
            cfg.gap_extend = dense ? 30 : 18;
            cfg.paired_prior = dense ? 65 : 0;
            auto gap =
                competitive::align(query.substr(block.qe, dq), target.substr(block.te, dt), cfg);
            // Two exact flanks support small indels. Longer bridges must pay
            // their own substitution and affine gap costs.
            int original = gap.score;
            if (cfg.paired_prior) {
                int x = block.qe, y = block.te;
                for (char op : gap.ops) {
                    if (op != 'I' && op != 'D' && competitive::base(query[x]) >= 0 &&
                        competitive::base(target[y]) >= 0)
                        original -= cfg.paired_prior;
                    x += op != 'D';
                    y += op != 'I';
                }
            }
            if (gap.completed && original >= (std::max(dq, dt) <= 48 ? -900 : 0)) {
                block.ops += gap.ops;
                block.ops.append(h.size, '=');
                block.qe = h.q + h.size;
                block.te = h.t + h.size;
                joined = true;
            }
        }
        if (!joined) {
            result.blocks.push_back(std::move(block));
            block = make_block(h);
        }
    }
    result.blocks.push_back(std::move(block));
    // Search each free interval from both ends, capping the second search at
    // the first endpoint on both axes. Structural gaps stay open in the output.
    for (std::size_t i = 0; i <= result.blocks.size(); ++i) {
        Block* before = i ? &result.blocks[i - 1] : nullptr;
        Block* after = i < result.blocks.size() ? &result.blocks[i] : nullptr;
        int x = before ? before->qe : 0, y = before ? before->te : 0;
        int xe = after ? after->q : int(q.size()), ye = after ? after->t : int(t.size());
        if (before && x < xe && y < ye) {
            auto r = flank(query.substr(x, xe - x), target.substr(y, ye - y), false, false);
            before->ops += r.ops;
            x = before->qe += r.nq;
            y = before->te += r.nt;
        }
        if (after && x < xe && y < ye) {
            auto l = flank(query.substr(x, xe - x), target.substr(y, ye - y), true, false);
            after->ops.insert(0, l.ops);
            after->q -= l.nq;
            after->t -= l.nt;
        }
    }
    return result;
}
}  // namespace collinear
