#pragma once
#include <alignment/affine.hpp>
#include <alignment/hoxd_extension_simd.hpp>
#include <cstdlib>
#include <cmath>
namespace competitive {
struct SearchStats {
    std::int64_t seeds = 0, hsps = 0, cells = 0, proposals = 0, accepted = 0, truncated = 0;
};
struct Proposal {
    std::vector<Point> points;
    int score = 0;
};
inline std::vector<std::uint32_t> forward_keys(const std::string& s, int k) {
    if (k < 1 || k > 15)
        throw std::invalid_argument("Seed size outside 1..15");
    std::vector<std::uint32_t> out(s.size(), UINT32_MAX);
    std::uint32_t a = 0, mask = (1u << (2 * k)) - 1;
    int n = 0;
    for (int i = 0; i < int(s.size()); ++i) {
        int x = base(s[i]);
        if (x < 0) {
            a = 0;
            n = 0;
            continue;
        }
        a = ((a << 2) | x) & mask;
        if (++n >= k)
            out[i - k + 1] = a;
    }
    return out;
}
inline bool diverse(std::string_view s) {
    int counts[4]{};
    for (char c : s) {
        int b = base(c);
        if (b < 0)
            return false;
        ++counts[b];
    }
    // Discovery uses eleven-base words. Preserve summation order and values.
    if (s.size() == 11) {
        static const auto terms = []() {
            std::array<double, 12> a{};
            for (int i = 1; i <= 11; ++i) {
                double p = double(i) / 11;
                a[i] = p * std::log2(p);
            }
            return a;
        }();
        double h = 0;
        for (int n : counts)
            if (n)
                h -= terms[n];
        return h >= 1.3;
    }
    if (s.size() == 9 || s.size() == 12) {
        static const auto tab = []() {
            std::array<std::array<double, 13>, 13> v{};
            for (int k : {9, 12})
                for (int n = 1; n <= k; ++n) {
                    double p = double(n) / k;
                    v[k][n] = p * std::log2(p);
                }
            return v;
        }();
        double h = 0;
        for (int n : counts)
            h -= tab[s.size()][n];
        return h >= 1.3;
    }
    double h = 0;
    for (int n : counts)
        if (n) {
            double p = double(n) / s.size();
            h -= p * std::log2(p);
        }
    return h >= 1.3;
}
// Flat lookup preserves ascending query occurrences and every hit counter.
struct SeedLookup {
    struct Slot {
        std::uint32_t key = UINT32_MAX;
        int head = -1, count = 0;
    };
    std::vector<Slot> slots;
    std::vector<int> next;
    std::size_t mask;
    static std::uint32_t hash(std::uint32_t x) {
        x ^= x >> 16;
        x *= 0x7feb352dU;
        x ^= x >> 15;
        x *= 0x846ca68bU;
        return x ^ (x >> 16);
    }
    explicit SeedLookup(const std::vector<std::uint32_t>& keys) : next(keys.size(), -1) {
        std::size_t valid = keys.size() - std::count(keys.begin(), keys.end(), UINT32_MAX);
        std::size_t capacity = 8;
        while (capacity < valid * 2)
            capacity *= 2;
        slots.resize(capacity);
        mask = capacity - 1;
        for (std::size_t j = keys.size(); j > 0;) {
            --j;
            auto key = keys[j];
            if (key == UINT32_MAX)
                continue;
            auto i = std::size_t(hash(key)) & mask;
            while (slots[i].key != UINT32_MAX && slots[i].key != key)
                i = (i + 1) & mask;
            auto& slot = slots[i];
            slot.key = key;
            next[j] = slot.head;
            slot.head = int(j);
            ++slot.count;
        }
    }
    const Slot* find(std::uint32_t key) const {
        auto i = std::size_t(hash(key)) & mask;
        while (slots[i].key != UINT32_MAX) {
            if (slots[i].key == key)
                return &slots[i];
            i = (i + 1) & mask;
        }
        return nullptr;
    }
};
inline bool adaptive_discovery = true;
inline bool hoxd_extension_simd_enabled = std::getenv("LIA_NO_HOXD_EXTENSION_SIMD") == nullptr;
// A bounded heuristic: widen when the chosen path approaches the band edge.
// It does not certify the optimum outside the band. All attempted cells count.
inline Alignment discovery_align(std::string_view q, std::string_view t, const Config& cfg,
                                 bool extension = false) {
    auto compute = [&](const Config& local) {
        return hoxd_extension_simd_enabled ? lia_hoxd_extension::align(q, t, local, extension)
                                           : align(q, t, local, extension);
    };
    if (!adaptive_discovery)
        return compute(cfg);
    std::int64_t spent = 0;
    Alignment result;
    for (int width : {16, 32, 64}) {
        Config local = cfg;
        local.band = width;
        local.cell_budget = cfg.cell_budget - spent;
        result = compute(local);
        spent += result.cells;
        if (!result.completed) {
            result.cells = spent;
            return result;
        }
        int x = 0, y = 0, edge = 0;
        for (char op : result.ops) {
            x += op != 'D';
            y += op != 'I';
            edge = std::max(edge, std::abs(x - y));
        }
        if (edge < width + std::abs(int(q.size()) - int(t.size())) - 4 || width == 64) {
            result.cells = spent;
            return result;
        }
    }
    return result;
}
inline std::vector<Proposal> discover(const std::string& q, const std::string& t,
                                      SearchStats& stats, const std::vector<Point>& current = {}) {
    constexpr int k = 11, occ_limit = 64, hsp_min = 1400, xdrop = 910, span = 2048, tail = 384;
    const std::int64_t budget = adaptive_discovery ? 32000000 : 64000000;
    constexpr std::int64_t hit_budget = 1000000;
    auto ks = forward_keys(q, k);
    SeedLookup index(ks);
    struct Hsp {
        int qs, qe, us, ue, score;
        bool rev;
    };
    std::vector<Hsp> hsps;
    auto rc = revcomp(t);
    for (bool rev : {false, true}) {
        const auto& target = rev ? rc : t;
        auto kt = forward_keys(target, k);
        std::vector<int> end(q.size() + t.size() + 1, -1);
        for (int j = 0; j + k <= int(target.size()); ++j) {
            if (kt[j] == UINT32_MAX)
                continue;
            auto it = index.find(kt[j]);
            if (!it || it->count > occ_limit)
                continue;
            if (!diverse(std::string_view(target).substr(j, k)))
                continue;
            for (int i = it->head; i >= 0; i = index.next[i]) {
                if (++stats.seeds > hit_budget) {
                    ++stats.truncated;
                    break;
                }
                const std::size_t diag = std::size_t(j - i + int(q.size()));
                if (i < end[diag])
                    continue;
                int left = 0, right = 0, ls = 0, rs = 0, s = 0;
                for (int z = 1; z <= span && i - z >= 0 && j - z >= 0; ++z) {
                    s += substitution(q[i - z], target[j - z]);
                    if (s > ls) {
                        ls = s;
                        left = z;
                    }
                    if (ls - s > xdrop)
                        break;
                }
                s = 0;
                for (int z = 0;
                     z < span && i + k + z < int(q.size()) && j + k + z < int(target.size()); ++z) {
                    s += substitution(q[i + k + z], target[j + k + z]);
                    if (s > rs) {
                        rs = s;
                        right = z + 1;
                    }
                    if (rs - s > xdrop)
                        break;
                }
                int seedscore = 0;
                for (int z = 0; z < k; ++z)
                    seedscore += substitution(q[i + z], target[j + z]);
                end[diag] = i + k + right;
                if (seedscore + ls + rs >= hsp_min)
                    hsps.push_back({i - left, i + k + right, j - left, j + k + right,
                                    ls + rs + seedscore, rev});
            }
            if (stats.seeds > hit_budget)
                break;
        }
        if (stats.seeds > hit_budget)
            break;
    }
    stats.hsps = hsps.size();
    std::sort(hsps.begin(), hsps.end(), [](auto a, auto b) {
        return std::make_tuple(-a.score, a.qs, a.us, a.rev, a.qe) <
               std::make_tuple(-b.score, b.qs, b.us, b.rev, b.qe);
    });
    std::vector<int> current_map(current.empty() ? 0 : q.size(), -1);
    std::vector<bool> current_rev(current.empty() ? 0 : q.size());
    for (auto p : current) {
        current_map[p.q] = p.t;
        current_rev[p.q] = p.reverse;
    }
    std::vector<Proposal> out;
    std::vector<Hsp> emitted;
    for (const auto& h : hsps) {
        if (!current.empty()) {
            int novelty = 0;
            for (int x = h.qs, u = h.us; x < h.qe; ++x, ++u)
                novelty += current_map[x] != (h.rev ? int(t.size()) - 1 - u : u) ||
                           current_rev[x] != h.rev;
            if (novelty < 16)
                continue;
        }
        bool done = false;
        for (auto p : emitted)
            if (p.rev == h.rev && h.qs >= p.qs && h.qe <= p.qe && h.us >= p.us && h.ue <= p.ue) {
                done = true;
                break;
            }
        if (done)
            continue;
        if (out.size() >= 2048 || stats.cells >= budget) {
            ++stats.truncated;
            break;
        }
        const auto& target = h.rev ? rc : t;
        Config cfg;
        cfg.cell_budget = budget - stats.cells;
        auto center = discovery_align(std::string_view(q).substr(h.qs, h.qe - h.qs),
                                      std::string_view(target).substr(h.us, h.ue - h.us), cfg);
        stats.cells += center.cells;
        if (!center.completed) {
            ++stats.truncated;
            continue;
        }
        auto lq = q.substr(std::max(0, h.qs - tail), std::min(tail, h.qs)),
             lt = target.substr(std::max(0, h.us - tail), std::min(tail, h.us));
        std::reverse(lq.begin(), lq.end());
        std::reverse(lt.begin(), lt.end());
        cfg.cell_budget = budget - stats.cells;
        auto l = discovery_align(lq, lt, cfg, true);
        stats.cells += l.cells;
        cfg.cell_budget = budget - stats.cells;
        auto r = discovery_align(
            std::string_view(q).substr(h.qe, std::min(tail, int(q.size()) - h.qe)),
            std::string_view(target).substr(h.ue, std::min(tail, int(t.size()) - h.ue)), cfg, true);
        stats.cells += r.cells;
        if (!l.completed || !r.completed) {
            ++stats.truncated;
            continue;
        }
        int score = center.score + l.score + r.score;
        if (score < 2500)
            continue;
        std::reverse(l.ops.begin(), l.ops.end());
        std::string ops = l.ops + center.ops + r.ops;
        Proposal p;
        p.score = score;
        int x = h.qs - l.nq, u = h.us - l.nt;
        for (char op : ops) {
            if (op == '=' || op == 'X')
                p.points.push_back({x, h.rev ? int(t.size()) - 1 - u : u, h.rev});
            if (op != 'D')
                ++x;
            if (op != 'I')
                ++u;
        }
        if (p.points.empty())
            continue;
        emitted.push_back({h.qs - l.nq, h.qe + r.nq, h.us - l.nt, h.ue + r.nt, score, h.rev});
        out.push_back(std::move(p));
    }
    std::sort(out.begin(), out.end(), [](const auto& a, const auto& b) {
        return a.score != b.score ? a.score > b.score : a.points < b.points;
    });
    stats.proposals = out.size();
    return out;
}
inline int points_score(const std::string& q, const std::string& t,
                        const std::vector<Point>& points, const Config& cfg = {}) {
    int score = 0;
    Point previous{-1, -1, false};
    for (auto p : points) {
        if (previous.q >= 0 && previous.reverse == p.reverse) {
            int dq = p.q - previous.q - 1,
                dt = (p.reverse ? previous.t - p.t : p.t - previous.t) - 1;
            if (dq >= 0 && dt >= 0 && std::max(dq, dt) <= 4096) {
                if (dq)
                    score -= cfg.gap_open + dq * cfg.gap_extend;
                if (dt)
                    score -= cfg.gap_open + dt * cfg.gap_extend;
            }
        }
        score += substitution(q[p.q], p.reverse ? complement(t[p.t]) : t[p.t]);
        previous = p;
    }
    return score;
}
inline std::vector<Point> compete(const std::string& q, const std::string& t,
                                  const std::vector<Point>& input,
                                  const std::vector<Proposal>& proposals, SearchStats& stats,
                                  const std::vector<Point>& protected_input = {}) {
    std::vector<int> mapping(q.size(), -1), owner(t.size(), -1);
    std::vector<bool> rev(q.size());
    std::vector<int> protectedq(q.size(), -1);
    for (auto p : protected_input)
        protectedq[p.q] = p.t;
    for (auto p : input) {
        mapping[p.q] = p.t;
        owner[p.t] = p.q;
        rev[p.q] = p.reverse;
    }
    for (const auto& p : proposals) {
        std::vector<int> changed;
        for (auto v : p.points) {
            if (mapping[v.q] >= 0 && (mapping[v.q] != v.t || rev[v.q] != v.reverse))
                changed.push_back(v.q);
            if (owner[v.t] >= 0 && (owner[v.t] != v.q || rev[owner[v.t]] != v.reverse))
                changed.push_back(owner[v.t]);
        }
        std::sort(changed.begin(), changed.end());
        changed.erase(std::unique(changed.begin(), changed.end()), changed.end());
        bool preserves = true;
        for (int x : changed)
            if (protectedq[x] >= 0)
                preserves = false;
        if (!preserves)
            continue;
        std::vector<Point> old, novel;
        for (int x : changed)
            old.push_back({x, mapping[x], rev[x]});
        for (auto v : p.points)
            if (mapping[v.q] != v.t || rev[v.q] != v.reverse)
                novel.push_back(v);
        if (novel.empty())
            continue;
        // Evaluate the complete competing local path, including common anchors,
        // against the corresponding current points. Shared pairs cancel.
        std::vector<int> footprint = changed;
        for (auto v : p.points)
            if (mapping[v.q] >= 0)
                footprint.push_back(v.q);
        std::sort(footprint.begin(), footprint.end());
        footprint.erase(std::unique(footprint.begin(), footprint.end()), footprint.end());
        std::vector<Point> prior;
        for (int x : footprint)
            prior.push_back({x, mapping[x], rev[x]});
        const int oldscore = points_score(q, t, prior);
        if (p.score <= oldscore + 100)
            continue;
        for (int x : changed) {
            owner[mapping[x]] = -1;
            mapping[x] = -1;
        }
        for (auto v : p.points) {
            if (owner[v.t] >= 0 && owner[v.t] != v.q)
                throw std::logic_error("Proposal conflict");
            mapping[v.q] = v.t;
            owner[v.t] = v.q;
            rev[v.q] = v.reverse;
        }
        ++stats.accepted;
    }
    std::vector<Point> out;
    for (int x = 0; x < int(q.size()); ++x)
        if (mapping[x] >= 0)
            out.push_back({x, mapping[x], rev[x]});
    return out;
}
}  // namespace competitive
