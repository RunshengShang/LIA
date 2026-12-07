#pragma once
#include <alignment/discovery.hpp>
#include <alignment/coding_key_sort.hpp>
#include <alignment/query_shared_index.hpp>
#include <cstring>
#include <atomic>
#include <thread>
#include <optional>

// Sequence-only proposals for occupied, divergent coding loci. The immutable
// The incoming endpoint pairs form the comparison set.
namespace coding_rescue {
using competitive::Point;
inline bool enabled = true, reduced_enabled = false;
struct Config {
    int k = 5, max_occ = 8, radius = 256, max_candidates = 512;
    long long cells = 64000000;
    bool reduced = reduced_enabled;
    unsigned threads = 1;
};
struct Candidate {
    std::vector<Point> pairs;
    protein_splice::Job job;
    int score, identical;
    double entropy;
};
struct Result {
    std::vector<Point> pairs;
    std::map<std::string, long long> counts;
};
inline std::uint32_t reduced_key(const std::string& s, int x) {
    std::uint32_t key = 0;
    unsigned mask = 0;
    for (int i = 0; i < 6; ++i) {
        char a = s[x + i];
        int g = -1;
        const char* groups[] = {"AG", "DE", "FYW", "HKR", "ILMV", "NQ", "ST", "C", "P"};
        for (int k = 0; k < 9; ++k)
            if (std::strchr(groups[k], a))
                g = k;
        if (g < 0)
            return UINT32_MAX;
        mask |= 1u << g;
        key = (key << 4) | g;
    }
    return __builtin_popcount(mask) >= 4 ? (key | 0x80000000u) : UINT32_MAX;
}
#include <alignment/coding_seed_slots.inc>

inline std::vector<Candidate> propose(const std::string& q, const std::string& t, const Config& cfg,
                                      std::map<std::string, long long>& c,
                                      const std::vector<Point>& input = {}) {
    const bool key_radix = std::getenv("LIA_NO_CODING_KEY_RADIX") == nullptr;
    const bool query_shared = std::getenv("LIA_NO_QUERY_SHARED_INDEX") == nullptr;
    ns_make_tables(1);
    auto qf = cds_discovery::frames(q), tf = cds_discovery::frames(t);
    std::vector<int> existing(q.size(), -1);
    std::vector<bool> er(q.size());
    for (auto p : input) {
        existing[p.q] = p.t;
        er[p.q] = p.reverse;
    }
    auto pos = [](const cds_discovery::Frame& f, int x, int k, int len) {
        int p = f.offset + 3 * x + k;
        return f.rev ? len - 1 - p : p;
    };
    std::array<std::string, 2> qnt = {q, competitive::revcomp(q)},
                               tnt = {t, competitive::revcomp(t)};
    std::map<std::tuple<int, int, int, int>, bool> frame_cache;
    auto coding_priority = [&](int a, int b, int x, int y) {
        auto key = std::make_tuple(a, b, x / 32, y / 32);
        auto it = frame_cache.find(key);
        if (it != frame_cache.end())
            return it->second;
        int lo = x, hi = x + cfg.k;
        while (lo > 0 && x - lo < 96 && qf[a].peptide[lo - 1] != '*' &&
               qf[a].peptide[lo - 1] != 'X')
            --lo;
        while (hi < int(qf[a].peptide.size()) && hi - x < 128 && qf[a].peptide[hi] != '*' &&
               qf[a].peptide[hi] != 'X')
            ++hi;
        int informative = 0, missing = 0, syn[6] = {};
        const auto& s = qnt[qf[a].rev];
        const auto& g = tnt[tf[b].rev];
        for (int j = lo; j < hi; ++j) {
            int xx = qf[a].offset + 3 * j, yy[5];
            bool core = true, full = true;
            for (int k = 0; k < 5; ++k) {
                int qx = qf[a].rev ? int(q.size()) - 1 - xx - k : xx + k;
                if (qx < 0 || qx >= int(q.size()) || existing[qx] < 0 ||
                    er[qx] != (qf[a].rev != tf[b].rev)) {
                    if (k < 3)
                        core = false;
                    full = false;
                    continue;
                }
                yy[k] = tf[b].rev ? int(t.size()) - 1 - existing[qx] : existing[qx];
            }
            if (core)
                core = yy[1] == yy[0] + 1 && yy[2] == yy[0] + 2 &&
                       std::abs(yy[0] - (tf[b].offset + 3 * y)) <= 4864 &&
                       (yy[0] - tf[b].offset) % 3 == 0 &&
                       protein_splice::score_aa(protein_splice::aa(s, xx),
                                                protein_splice::aa(g, yy[0])) > 0;
            missing += !core;
            if (!core || !full || yy[3] != yy[0] + 3 || yy[4] != yy[0] + 4 ||
                s.compare(xx, 5, g, yy[0], 5) == 0)
                continue;
            ++informative;
            auto rs = competitive::revcomp(s.substr(xx, 5)),
                 rg = competitive::revcomp(g.substr(yy[0], 5));
            for (int f = 0; f < 3; ++f) {
                char ac = protein_splice::aa(s, xx + f), bc = protein_splice::aa(g, yy[0] + f);
                if (ac != '*' && ac != 'X' && bc != '*' && bc != 'X')
                    syn[f] += ac == bc;
                ac = protein_splice::aa(rs, f);
                bc = protein_splice::aa(rg, f);
                if (ac != '*' && ac != 'X' && bc != '*' && bc != 'X')
                    syn[f + 3] += ac == bc;
            }
        }
        bool good =
            missing >= 12 && informative >= 8 && syn[0] - *std::max_element(syn + 1, syn + 6) >= 3;
        frame_cache[key] = good;
        return good;
    };
    struct Seed {
        int a, b, x, y, priority, len;
    };
    std::vector<Seed> seeds;
    struct RawHit {
        int a, b, x, y, len, mode, priority = 0, novel = 0;
    };
    std::vector<RawHit> pending;
    pending.reserve(8192);
    auto score_hit = [&](RawHit& h) {
        const auto& qa = qf[h.a].peptide;
        const auto& ta = tf[h.b].peptide;
        int priority = 0;
        for (int z = 0; z < h.len; ++z)
            priority += protein_splice::score_aa(qa[h.x + z], ta[h.y + z]);
        if (priority < 2 * h.len) {
            h.priority = priority;
            return;
        }
        for (int dir : {-1, 1}) {
            int best = 0, value = 0;
            for (int z = 0; z < 64; ++z) {
                int xx = dir < 0 ? h.x - 1 - z : h.x + h.len + z,
                    yy = dir < 0 ? h.y - 1 - z : h.y + h.len + z;
                if (xx < 0 || yy < 0 || xx >= int(qa.size()) || yy >= int(ta.size()))
                    break;
                char ac = qa[xx], bc = ta[yy];
                if (ac == '*' || bc == '*' || ac == 'X' || bc == 'X')
                    break;
                value += protein_splice::score_aa(ac, bc);
                best = std::max(best, value);
                if (value < best - 24)
                    break;
            }
            priority += best;
        }
        h.priority = priority;
        if (priority < 60)
            return;
        int novel = 0;
        for (int z = -32; z < h.len + 32; ++z) {
            int xx = h.x + z, yy = h.y + z;
            if (xx < 0 || yy < 0 || xx >= int(qa.size()) || yy >= int(ta.size()))
                continue;
            char ac = qa[xx], bc = ta[yy];
            if (ac == '*' || bc == '*' || ac == 'X' || bc == 'X' ||
                protein_splice::score_aa(ac, bc) <= 0)
                continue;
            bool same = true;
            for (int k0 = 0; k0 < 3; ++k0) {
                int qx = pos(qf[h.a], xx, k0, q.size()), ty = pos(tf[h.b], yy, k0, t.size());
                if (existing[qx] != ty || er[qx] != (qf[h.a].rev != tf[h.b].rev))
                    same = false;
            }
            novel += !same;
        }
        h.novel = novel;
    };
    auto flush = [&]() {
        if (cfg.threads > 1 && pending.size() >= 128) {
            std::atomic<std::size_t> next{0};
            auto worker = [&]() {
                for (;;) {
                    auto begin = next.fetch_add(64);
                    if (begin >= pending.size())
                        return;
                    for (auto i = begin; i < std::min(begin + 64, pending.size()); ++i)
                        score_hit(pending[i]);
                }
            };
            std::vector<std::thread> workers;
            try {
                for (std::size_t i = 1; i < std::min<std::size_t>(cfg.threads, pending.size()); ++i)
                    workers.emplace_back(worker);
            } catch (...) {
                for (auto& thread : workers)
                    thread.join();
                throw;
            }
            worker();
            for (auto& thread : workers)
                thread.join();
        } else
            for (auto& h : pending)
                score_hit(h);
        // Evidence cache and counters retain the exact original candidate order.
        for (const auto& h : pending) {
            ++c[h.mode ? "reduced_seed_hits" : "raw_seed_hits"];
            if (h.priority < 2 * h.len || h.priority < 60)
                continue;
            bool coding = coding_priority(h.a, h.b, h.x, h.y);
            if (coding)
                ++c["coding_prioritized_seeds"];
            if (h.novel >= 12 || coding)
                seeds.push_back({h.a, h.b, h.x, h.y, h.priority + (coding ? 80 : 0), h.len});
            else
                ++c["represented_seed_skipped"];
        }
        pending.clear();
    };
    bool found_slots = false;
    if (cfg.k == 5 && !cfg.reduced && key_radix && query_shared &&
        std::getenv("LIA_NO_CODING_SEED_SLOTS") == nullptr) {
        ExactSeedSlots index;
        try {
            found_slots = index.prepare(qf, tf, cfg.max_occ);
        } catch (const std::bad_alloc&) {
            found_slots = false;
        }
        if (found_slots)
            index.emit(cfg.max_occ, [&](int a, int b, int x, int y) {
                pending.push_back({a, b, x, y, 5, 0});
                if (pending.size() == 8192)
                    flush();
            });
    }
    if (!found_slots) {
        struct KeyHit {
            std::uint32_t key;
            int f, x;
        };
        std::vector<KeyHit> index;
        std::vector<std::uint32_t> query_keys;
        if (query_shared) {
            // Membership spans every mode before target enumeration. Discard only keys
            // that shared_ranges would never expose, retaining all target multiplicities.
            for (int mode = 0; mode <= (cfg.reduced ? 1 : 0); ++mode) {
                int len = mode ? 6 : cfg.k;
                for (auto& f : qf)
                    for (int x = 0; x + len <= int(f.peptide.size()); ++x) {
                        auto k = mode ? reduced_key(f.peptide, x)
                                      : cds_discovery::key(f.peptide, x, len);
                        if (k != UINT32_MAX)
                            query_keys.push_back(k);
                    }
            }
            if (key_radix)
                lia_coding_keys::stable_sort(query_keys, [](std::uint32_t key) { return key; });
            else
                std::sort(query_keys.begin(), query_keys.end());
            {
                lia_query_shared::Membership present(query_keys);
                if (present.unique_keys())
                    for (int mode = 0; mode <= (cfg.reduced ? 1 : 0); ++mode) {
                        int len = mode ? 6 : cfg.k;
                        for (int f = 0; f < 6; ++f)
                            for (int x = 0; x + len <= int(tf[f].peptide.size()); ++x) {
                                auto k = mode ? reduced_key(tf[f].peptide, x)
                                              : cds_discovery::key(tf[f].peptide, x, len);
                                if (k != UINT32_MAX && present.contains(k))
                                    index.push_back({k, f, x});
                            }
                    }
            }  // Membership storage is released before target sorting allocates scratch.
            if (key_radix)
                lia_coding_keys::stable_sort(index, [](const KeyHit& h) { return h.key; });
            else
                std::stable_sort(index.begin(), index.end(),
                                 [](const KeyHit& a, const KeyHit& b) { return a.key < b.key; });
        } else {
            for (int mode = 0; mode <= (cfg.reduced ? 1 : 0); ++mode) {
                int len = mode ? 6 : cfg.k, cap = mode ? 32 : cfg.max_occ;
                (void)cap;
                for (int f = 0; f < 6; ++f)
                    for (int x = 0; x + len <= int(tf[f].peptide.size()); ++x) {
                        auto k = mode ? reduced_key(tf[f].peptide, x)
                                      : cds_discovery::key(tf[f].peptide, x, len);
                        if (k != UINT32_MAX)
                            index.push_back({k, f, x});
                    }
                for (auto& f : qf)
                    for (int x = 0; x + len <= int(f.peptide.size()); ++x) {
                        auto k = mode ? reduced_key(f.peptide, x)
                                      : cds_discovery::key(f.peptide, x, len);
                        if (k != UINT32_MAX)
                            query_keys.push_back(k);
                    }
            }
            if (key_radix)
                lia_coding_keys::stable_sort(index, [](const KeyHit& h) { return h.key; });
            else
                std::stable_sort(index.begin(), index.end(),
                                 [](const KeyHit& a, const KeyHit& b) { return a.key < b.key; });
            if (key_radix)
                lia_coding_keys::stable_sort(query_keys, [](std::uint32_t key) { return key; });
            else
                std::sort(query_keys.begin(), query_keys.end());
        }
        struct SeedRange {
            std::size_t count, lo, hi;
        };
        std::unordered_map<std::uint32_t, SeedRange> shared_ranges;
        shared_ranges.reserve(std::min(query_keys.size(), index.size()));
        std::size_t ti = 0;
        for (std::size_t a = 0; a < query_keys.size();) {
            auto b = a + 1;
            while (b < query_keys.size() && query_keys[b] == query_keys[a])
                ++b;
            while (ti < index.size() && index[ti].key < query_keys[a])
                ++ti;
            auto end = ti;
            while (end < index.size() && index[end].key == query_keys[a])
                ++end;
            if (ti < end)
                shared_ranges.emplace(query_keys[a], SeedRange{b - a, ti, end});
            a = b;
            ti = end;
        }

        for (int mode = 0; mode <= (cfg.reduced ? 1 : 0); ++mode) {
            int len = mode ? 6 : cfg.k, cap = mode ? 32 : cfg.max_occ;
            for (int a = 0; a < 6; ++a)
                for (int x = 0; x + len <= int(qf[a].peptide.size()); ++x) {
                    auto k = mode ? reduced_key(qf[a].peptide, x)
                                  : cds_discovery::key(qf[a].peptide, x, len);
                    if (k == UINT32_MAX)
                        continue;
                    auto range = shared_ranges.find(k);
                    if (range == shared_ranges.end())
                        continue;
                    if (range->second.count > std::size_t(cap) ||
                        range->second.hi - range->second.lo > std::size_t(cap))
                        continue;
                    const auto lo = index.begin() + range->second.lo,
                               hi = index.begin() + range->second.hi;
                    for (auto hit = lo; hit != hi; ++hit) {
                        pending.push_back({a, hit->f, x, hit->x, len, mode});
                        if (pending.size() == 8192)
                            flush();
                    }
                }
        }
    }
    flush();
    c["prioritized_seeds"] = seeds.size();
    std::stable_sort(seeds.begin(), seeds.end(), [](auto a, auto b) {
        return std::make_tuple(-a.priority, a.a, a.b, a.x, a.y) <
               std::make_tuple(-b.priority, b.a, b.b, b.x, b.y);
    });
    std::vector<Candidate> out;
    std::set<std::tuple<int, int, int, int>> visited;
    for (auto s : seeds) {
        if (c["extended_seeds"] >= cfg.max_candidates || c["cells"] >= cfg.cells) {
            ++c["budget_exhausted"];
            break;
        }
        if (!visited.insert({s.a, s.b, s.x - s.y, s.x / 128}).second)
            continue;
        ++c["extended_seeds"];
        auto left = cds_discovery::extend(qf[s.a].peptide, tf[s.b].peptide, s.x - 1, s.y - 1, -1,
                                          cfg.radius, c["cells"], cfg.cells),
             right = cds_discovery::extend(qf[s.a].peptide, tf[s.b].peptide, s.x + s.len,
                                           s.y + s.len, 1, cfg.radius, c["cells"], cfg.cells);
        auto pairs = left.pairs;
        pairs.insert(pairs.end(), right.pairs.begin(), right.pairs.end());
        int score = left.score + right.score;
        for (int z = 0; z < s.len; ++z) {
            pairs.emplace_back(s.x + z, s.y + z);
            score += protein_splice::score_aa(qf[s.a].peptide[s.x + z], tf[s.b].peptide[s.y + z]);
        }
        if (pairs.size() < 40 || score < 160)
            continue;
        std::sort(pairs.begin(), pairs.end());
        auto supported = [&](bool left) {
            int same = 0, positive = 0;
            for (int k = 0; k < 4; ++k) {
                auto [x, y] = pairs[left ? k : pairs.size() - 1 - k];
                char a = qf[s.a].peptide[x], b = tf[s.b].peptide[y];
                if (k == 0 && a != b)
                    return false;
                same += a == b;
                positive += protein_splice::score_aa(a, b) > 0;
            }
            return same >= 2 && positive >= 3;
        };
        while (pairs.size() >= 40 && !supported(true))
            pairs.erase(pairs.begin());
        while (pairs.size() >= 40 && !supported(false))
            pairs.pop_back();
        if (pairs.size() < 40)
            continue;
        // Recompute evidence after terminal clipping, including all affine gaps.
        score = 0;
        for (std::size_t i = 0; i < pairs.size(); ++i) {
            auto [x, y] = pairs[i];
            score += protein_splice::score_aa(qf[s.a].peptide[x], tf[s.b].peptide[y]);
            if (i) {
                int dx = x - pairs[i - 1].first - 1, dy = y - pairs[i - 1].second - 1;
                if (dx)
                    score -= 11 + dx;
                if (dy)
                    score -= 11 + dy;
            }
        }
        std::string qa, ta;
        int identical = 0;
        Candidate p;
        for (auto [x, y] : pairs) {
            char ac = qf[s.a].peptide[x], bc = tf[s.b].peptide[y];
            qa += ac;
            ta += bc;
            identical += ac == bc;
            for (int z = 0; z < 3; ++z)
                p.pairs.push_back({pos(qf[s.a], x, z, q.size()), pos(tf[s.b], y, z, t.size()),
                                   qf[s.a].rev != tf[s.b].rev});
        }
        p.entropy = std::min(protein_splice::entropy(qa), protein_splice::entropy(ta));
        p.identical = identical;
        p.score = score;
        if (p.entropy < 2.8 || 5 * identical < 2 * int(pairs.size()))
            continue;
        p.job = {true,
                 qf[s.a].rev,
                 tf[s.b].rev,
                 qf[s.a].offset + 3 * pairs.front().first,
                 qf[s.a].offset + 3 * (pairs.back().first + 1),
                 0,
                 0,
                 0,
                 {},
                 0,
                 0};
        std::sort(p.pairs.begin(), p.pairs.end());
        out.push_back(std::move(p));
    }
    std::stable_sort(out.begin(), out.end(), [](const auto& a, const auto& b) {
        if (a.score != b.score)
            return a.score > b.score;
        return a.pairs < b.pairs;
    });
    c["proposals"] = out.size();
    return out;
}
inline int phase_margin(const std::string& q, const std::string& t, const Candidate& p,
                        const protein_splice::OrientedSequences* cache = nullptr) {
    const auto& source = p.job.source_q ? q : t;
    const auto& target = p.job.source_q ? t : q;
    std::string owned_s, owned_g;
    const std::string& s = cache ? cache->source(p.job)
                                 : (p.job.rev ? (owned_s = competitive::revcomp(source)) : source);
    const std::string& g = cache ? cache->target(p.job)
                                 : (p.job.trev ? (owned_g = competitive::revcomp(target)) : target);
    std::map<int, int> m;
    for (auto x : p.pairs) {
        int a = p.job.source_q ? x.q : x.t, b = p.job.source_q ? x.t : x.q;
        m[p.job.rev ? int(source.size()) - 1 - a : a] = p.job.trev ? int(target.size()) - 1 - b : b;
    }
    int syn[6] = {};
    for (int x = p.job.start; x + 5 <= p.job.end; x += 3) {
        auto it = m.find(x);
        if (it == m.end())
            continue;
        int y = it->second;
        bool good = true;
        for (int k = 1; k < 5; ++k) {
            auto j = m.find(x + k);
            if (j == m.end() || j->second != y + k)
                good = false;
        }
        if (!good || s.compare(x, 5, g, y, 5) == 0)
            continue;
        auto rs = competitive::revcomp(s.substr(x, 5)), rg = competitive::revcomp(g.substr(y, 5));
        for (int f = 0; f < 3; ++f) {
            char a = protein_splice::aa(s, x + f), b = protein_splice::aa(g, y + f);
            if (a != '*' && b != '*' && a != 'X' && b != 'X')
                syn[f] += a == b;
            a = protein_splice::aa(rs, f);
            b = protein_splice::aa(rg, f);
            if (a != '*' && b != '*' && a != 'X' && b != 'X')
                syn[f + 3] += a == b;
        }
    }
    return syn[0] - *std::max_element(syn + 1, syn + 6);
}
inline bool reuse_candidate_evidence() {
    return std::getenv("LIA_NO_CODING_CANDIDATE_EVIDENCE") == nullptr;
}
struct ProposalChecks {
    struct Entry {
        std::optional<int> margin;
        std::optional<protein_splice::CodingSignal> signal;
    };
    std::vector<Entry> values;
    void prepare(std::size_t n) {
        values.assign(n, {});
    }
};
inline int static_margin(const std::string& q, const std::string& t, const Candidate& p,
                         const protein_splice::OrientedSequences& oriented, ProposalChecks* checks,
                         std::size_t i) {
    if (!checks)
        return phase_margin(q, t, p, &oriented);
    auto& margin = checks->values.at(i).margin;
    if (!margin)
        margin = phase_margin(q, t, p, &oriented);
    return *margin;
}
inline protein_splice::CodingSignal static_signal(const std::string& q, const std::string& t,
                                                  const Candidate& p,
                                                  const protein_splice::OrientedSequences& oriented,
                                                  ProposalChecks* checks, std::size_t i) {
    if (!checks)
        return protein_splice::coding_signal(p.pairs, p.job, q, t, &oriented);
    auto& signal = checks->values.at(i).signal;
    if (!signal)
        signal = protein_splice::coding_signal(p.pairs, p.job, q, t, &oriented);
    return *signal;
}
inline Result refine(const std::string& q, const std::string& t, const std::vector<Point>& input,
                     const Config& cfg = {}, std::vector<Candidate>* proposals_out = nullptr,
                     ProposalChecks* checks = nullptr) {
    if (q.size() > INT32_MAX || t.size() > INT32_MAX)
        throw std::invalid_argument("Coding rescue coordinate range");
    Result result;
    auto& c = result.counts;
    auto old = input;
    std::sort(old.begin(), old.end());
    std::set<Point> work(old.begin(), old.end());
    std::vector<int> qm(q.size(), -1), tm(t.size(), -1);
    std::vector<bool> reverse(q.size());
    for (auto x : old) {
        if (x.q < 0 || x.t < 0 || x.q >= int(q.size()) || x.t >= int(t.size()) || qm[x.q] >= 0 ||
            tm[x.t] >= 0)
            throw std::invalid_argument("Invalid coding rescue input");
        qm[x.q] = x.t;
        tm[x.t] = x.q;
        reverse[x.q] = x.reverse;
    }
    auto protected_pairs = protein_splice::exact_cores(q, t, old);
    auto proposals = propose(q, t, cfg, c, old);
    protein_splice::OrientedSequences oriented(q, t);
    if (checks)
        checks->prepare(proposals.size());
    for (std::size_t i = 0; i < proposals.size(); ++i) {
        const auto& p = proposals[i];
        if (.267 * p.score - std::log(36. * q.size() * t.size()) - 18. < 0) {
            ++c["weak_evidence"];
            continue;
        }
        auto ns = static_signal(q, t, p, oriented, checks, i);
        if (ns.informative < 12 || static_margin(q, t, p, oriented, checks, i) < 6) {
            ++c["phase_rejected"];
            continue;
        }
        int qs = p.pairs.front().q, qe = p.pairs.back().q + 1, ts = INT32_MAX, te = -1;
        for (auto x : p.pairs) {
            ts = std::min(ts, x.t);
            te = std::max(te, x.t + 1);
        }
        std::set<Point> before, next(p.pairs.begin(), p.pairs.end());
        for (int x = qs; x < qe; ++x)
            if (qm[x] >= 0)
                before.insert({x, qm[x], reverse[x]});
        for (int y = ts; y < te; ++y)
            if (tm[y] >= 0) {
                int x = tm[y];
                before.insert({x, y, reverse[x]});
            }
        int conflicts = 0;
        for (auto x : before)
            if (protected_pairs.count(x) && !next.count(x))
                ++conflicts;
        bool blocked = conflicts > 0;
        if (std::getenv("LIA_RESCUE_DETAIL")) {
            std::vector<Point> tmp(before.begin(), before.end());
            auto bs = protein_splice::coding_signal(tmp, p.job, q, t, &oriented);
            std::cerr << "CAND " << qs << ' ' << qe << ' ' << ts << ' ' << te << " score "
                      << p.score << " blocked " << conflicts << " old " << bs.coherent << ' '
                      << bs.identical << " new " << ns.coherent << ' ' << ns.identical << " gain "
                      << protein_splice::relation_score(p.pairs, p.job, q, t, &oriented) -
                             protein_splice::relation_score(tmp, p.job, q, t, &oriented)
                      << '\n';
        }
        if (blocked) {
            ++c["protected_rejected"];
            continue;
        }
        std::vector<Point> bv(before.begin(), before.end());
        auto bs = protein_splice::coding_signal(bv, p.job, q, t, &oriented);
        if (ns.identical < bs.identical + 6 || ns.coherent < bs.coherent + 12) {
            ++c["no_coding_gain"];
            continue;
        }
        // A competing paralog must not displace a stronger coding relationship on
        // the target axis. Compare the same candidate in both directions.
        auto rj = p.job;
        rj.source_q = false;
        rj.rev = p.job.trev;
        rj.trev = p.job.rev;
        rj.start = rj.rev ? int(t.size()) - te : ts;
        rj.end = rj.rev ? int(t.size()) - ts : te;
        auto rn = protein_splice::coding_signal(p.pairs, rj, q, t, &oriented),
             rb = protein_splice::coding_signal(bv, rj, q, t, &oriented);
        if (std::getenv("LIA_RESCUE_DETAIL"))
            std::cerr << "RECIP " << qs << ' ' << qe << " old " << rb.coherent << ' '
                      << rb.identical << " new " << rn.coherent << ' ' << rn.identical << " gain "
                      << protein_splice::relation_score(p.pairs, rj, q, t, &oriented) -
                             protein_splice::relation_score(bv, rj, q, t, &oriented)
                      << '\n';
        if (rn.identical < rb.identical + 6 || rn.coherent < rb.coherent + 12) {
            ++c["reciprocal_rejected"];
            continue;
        }
        // Coding alternatives compete in both directions. A DNA-only gate would
        // suppress the synonymous divergence this coding model is intended to recognize.
        double gain = protein_splice::relation_score(p.pairs, p.job, q, t, &oriented) -
                      protein_splice::relation_score(bv, p.job, q, t, &oriented);
        double rgain = protein_splice::relation_score(p.pairs, rj, q, t, &oriented) -
                       protein_splice::relation_score(bv, rj, q, t, &oriented);
        if (gain < 100 || rgain < 100) {
            ++c["score_rejected"];
            continue;
        }
        int flank = 0;
        for (auto x : work) {
            if (x.reverse != p.pairs.front().reverse || x.q < qs - 2048 || x.q >= qe + 2048 ||
                x.t < ts - 8192 || x.t >= te + 8192)
                continue;
            if ((x.q < qs || x.q >= qe) && (x.t < ts || x.t >= te)) {
                bool ordered = x.q < qs ? (x.reverse ? x.t >= te : x.t < ts)
                                        : (x.reverse ? x.t < ts : x.t >= te);
                if (ordered)
                    ++flank;
            }
        }
        if (flank < 24) {
            ++c["locus_support_rejected"];
            continue;
        }
        // Retain compatible old columns in codon insertions, without recycling
        // contradictory off-locus mappings inside the newly supported exon.
        std::set<int> uq, ut;
        for (auto x : next) {
            uq.insert(x.q);
            ut.insert(x.t);
        }
        for (auto x : before) {
            if (uq.count(x.q) || ut.count(x.t))
                continue;
            auto it = next.lower_bound(x);
            if (it == next.begin() || it == next.end())
                continue;
            auto a = *std::prev(it), b = *it;
            if (x.reverse == a.reverse && x.reverse == b.reverse &&
                (x.reverse ? (a.t > x.t && x.t > b.t) : (a.t < x.t && x.t < b.t))) {
                next.insert(x);
                uq.insert(x.q);
                ut.insert(x.t);
            }
        }
        for (auto x : before) {
            work.erase(x);
            qm[x.q] = -1;
            tm[x.t] = -1;
            if (!next.count(x))
                ++c["removed_pairs"];
        }
        for (auto x : next) {
            if (qm[x.q] >= 0 || tm[x.t] >= 0)
                throw std::logic_error("Coding rescue capacity conflict");
            qm[x.q] = x.t;
            tm[x.t] = x.q;
            reverse[x.q] = x.reverse;
            work.insert(x);
            protected_pairs.insert(x);
            if (!before.count(x))
                ++c["added_pairs"];
        }
        ++c["accepted"];
        if (std::getenv("LIA_RESCUE_TRACE"))
            std::cerr << "RESCUE " << qs << ' ' << qe << ' ' << ts << ' ' << te << ' ' << p.score
                      << ' ' << gain << ' ' << rgain << ' ' << before.size() << ' ' << next.size()
                      << '\n';
    }
    if (proposals_out)
        *proposals_out = std::move(proposals);
    result.pairs.assign(work.begin(), work.end());
    return result;
}
}  // namespace coding_rescue
