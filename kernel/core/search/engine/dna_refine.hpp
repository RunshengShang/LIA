#pragma once
#include <engine/dna_blocks.hpp>

namespace standalone::dna {
struct Path {
    i64 qs = 0, qe = 0, ts = 0, te = 0;
    bool reverse = false;
    std::string cigar, id;
};
using Paths = std::vector<Path>;
inline auto geometry(const Path& p) {
    return std::make_tuple(p.qs, p.qe, p.ts, p.te);
}
inline bool path_less(const Path& a, const Path& b) {
    return std::tie(a.qs, a.qe, a.ts, a.te, a.reverse, a.cigar) <
           std::tie(b.qs, b.qe, b.ts, b.te, b.reverse, b.cigar);
}
inline std::string reverse_complement(const std::string& s) {
    std::string out(s.rbegin(), s.rend());
    for (auto& c : out)
        if (base(c) >= 0)
            c = complement(c);
    return out;
}
inline std::string operations(std::string_view s) {
    std::string out;
    i64 n = 0;
    for (char c : s) {
        if (c >= '0' && c <= '9') {
            n = 10 * n + c - '0';
            continue;
        }
        if (!n || std::string_view("=XMID").find(c) == std::string_view::npos)
            throw std::runtime_error("Invalid CIGAR");
        out.append(n, c);
        n = 0;
    }
    if (n)
        throw std::runtime_error("Incomplete CIGAR");
    return out;
}
inline i64 score(std::string_view s) {
    i64 v = 0;
    for (char c : s)
        v += c == '=' ? 2 : c == 'X' ? -2 : -3;
    return v;
}
struct ThreadWork {
    i64 limit = 500000, states = 0, comparisons = 0, rejected = 0, gaps = 0, accepted_gaps = 0,
        gap_bases = 0, verified_anchors = 0, anchor_visits = 0, reused_comparisons = 0;
    i64 used() const {
        return states + comparisons;
    }
    bool charge(i64& value) {
        if (used() >= limit)
            return false;
        ++value;
        return true;
    }
};
using Verified = std::tuple<i64, i64, i64, u64>;
inline std::vector<std::vector<Verified>> verify_fair(const std::string& q, const std::string& t,
                                                      const BlockResult& blocks, ThreadWork& w) {
    struct Cache {
        i64 start, end;
        std::vector<i64> bad;
    };
    struct Cursor {
        std::size_t index = 0;
        std::optional<Verified> pending;
        std::map<i64, Cache> cache;
        std::vector<Verified> accepted;
    };
    std::vector<Cursor> cursors(blocks.blocks.size());
    std::deque<std::size_t> active;
    for (std::size_t i = 0; i < cursors.size(); ++i)
        if (!blocks.blocks[i].anchors.empty())
            active.push_back(i);
    while (!active.empty() && w.used() < w.limit) {
        auto i = active.front();
        active.pop_front();
        auto& c = cursors[i];
        auto& b = blocks.blocks[i];
        if (!c.pending) {
            w.charge(w.states);
            auto a = b.anchors[c.index++];
            ++w.anchor_visits;
            i64 span = a.span ? a.span : blocks.config.k,
                ts = b.reverse ? i64(t.size()) - a.t - span : a.t;
            if ((a.strand != 1) == b.reverse && span > 0 && a.q >= 0 && ts >= 0 &&
                a.q + span <= i64(q.size()) && ts + span <= i64(t.size())) {
                i64 diagonal = a.q - ts;
                auto it = c.cache.find(diagonal);
                if (it == c.cache.end() || a.q < it->second.start || a.q > it->second.end)
                    it = c.cache.insert_or_assign(diagonal, Cache{a.q, a.q, {}}).first;
                w.reused_comparisons +=
                    std::max<i64>(0, std::min(it->second.end, a.q + span) - a.q);
                c.pending = Verified{a.q, ts, span, a.key};
            }
        } else {
            auto [qs, ts, span, key] = *c.pending;
            auto& cache = c.cache.at(qs - ts);
            if (cache.end < qs + span) {
                w.charge(w.comparisons);
                i64 pos = cache.end, axis = pos - qs + ts;
                char tb = b.reverse ? complement(t[t.size() - 1 - axis]) : t[axis];
                if (base(q[pos]) < 0 || q[pos] != tb)
                    cache.bad.push_back(pos);
                ++cache.end;
            } else {
                w.charge(w.states);
                auto bad = std::lower_bound(cache.bad.begin(), cache.bad.end(), qs);
                if (bad == cache.bad.end() || *bad >= qs + span) {
                    c.accepted.push_back(*c.pending);
                    ++w.verified_anchors;
                }
                c.pending.reset();
            }
        }
        if (c.pending || c.index < b.anchors.size())
            active.push_back(i);
    }
    std::vector<std::vector<Verified>> out;
    for (auto& c : cursors) {
        std::sort(c.accepted.begin(), c.accepted.end());
        out.push_back(std::move(c.accepted));
    }
    return out;
}
inline Paths thread_blocks(const std::string& q, const std::string& t, const BlockResult& blocks,
                           ThreadWork& work) {
    auto verified = verify_fair(q, t, blocks, work);
    auto reverse = reverse_complement(t);
    struct Corridor {
        std::size_t block;
        std::vector<std::array<i64, 4>> runs;
        std::vector<std::optional<std::string>> gaps;
    };
    std::vector<Corridor> corridors;
    for (std::size_t i = 0; i < blocks.blocks.size(); ++i) {
        std::set<u64> keys;
        for (auto [qs, ts, span, key] : verified[i])
            keys.insert(key);
        if (keys.size() < 2)
            continue;
        Corridor c{i, {}, {}};
        for (auto [qs, ts, span, key] : verified[i]) {
            if (!c.runs.empty() && qs - ts == c.runs.back()[0] - c.runs.back()[2] &&
                qs <= c.runs.back()[1]) {
                auto& r = c.runs.back();
                i64 extra = std::max<i64>(0, qs + span - r[1]);
                r[1] += extra;
                r[3] += extra;
            } else
                c.runs.push_back({qs, qs + span, ts, ts + span});
        }
        if (c.runs.empty())
            continue;
        c.gaps.resize(c.runs.size() - 1);
        corridors.push_back(std::move(c));
    }
    struct Task {
        std::size_t corridor, depth;
        i64 qe, qs, te, ts;
    };
    std::vector<Task> tasks;
    std::size_t depth = 0;
    bool more = true;
    while (more) {
        more = false;
        for (std::size_t i = 0; i < corridors.size(); ++i) {
            auto& c = corridors[i];
            if (depth >= c.gaps.size())
                continue;
            more = true;
            auto l = c.runs[depth], r = c.runs[depth + 1];
            i64 dq = r[0] - l[1], dt = r[2] - l[3];
            if (dq < 0 || dq > 512 || dt < 0 || dt > 512 || std::abs(dq - dt) > 64)
                continue;
            bool rev = blocks.blocks[c.block].reverse;
            i64 low = rev ? i64(t.size()) - r[2] : l[3], high = rev ? i64(t.size()) - l[3] : r[2];
            bool repeat = false;
            // Preserve the oracle's half-open intersection predicate even for empty gaps.
            for (auto p : blocks.evidence.repeats[0])
                repeat = repeat || (p.start < r[0] && l[1] < p.end);
            for (auto p : blocks.evidence.repeats[1])
                repeat = repeat || (p.start < high && low < p.end);
            if (!repeat)
                tasks.push_back({i, depth, l[1], r[0], l[3], r[2]});
        }
        ++depth;
    }
    for (std::size_t i = 0; i < tasks.size(); ++i) {
        auto task = tasks[i];
        i64 limit = (work.limit - work.used()) / i64(tasks.size() - i);
        if (limit <= 0)
            break;
        ++work.gaps;
        work.gap_bases += task.qs - task.qe + task.ts - task.te;
        auto& c = corridors[task.corridor];
        auto& b = blocks.blocks[c.block];
        const auto& oriented = b.reverse ? reverse : t;
        auto qp = std::string_view(q).substr(task.qe, task.qs - task.qe),
             tp = std::string_view(oriented).substr(task.te, task.ts - task.te);
        auto result = lia_native::bounded_gap(qp, tp, 64, limit);
        if (result.completed && qp.size() == tp.size() &&
            result.operations.find_first_of("ID") != std::string::npos) {
            i64 distance = std::count_if(result.operations.begin(), result.operations.end(),
                                         [](char c) { return c != '='; }),
                mismatch = 0;
            std::string direct;
            bool done = true;
            for (std::size_t j = 0; j < qp.size(); ++j) {
                if (result.states + result.comparisons >= limit) {
                    done = false;
                    break;
                }
                ++result.comparisons;
                char op = qp[j] == tp[j] ? '=' : 'X';
                direct += op;
                mismatch += op == 'X';
                if (mismatch > distance) {
                    done = false;
                    break;
                }
            }
            if (done) {
                if (mismatch != distance)
                    throw std::logic_error("Canonical diagonal distance disagrees");
                result.operations = std::move(direct);
            }
        }
        work.states += result.states;
        work.comparisons += result.comparisons;
        i64 s = 0, peak = 0;
        bool supported = true;
        for (char op : result.operations) {
            s += op == '=' ? 2 : op == 'X' ? -2 : -3;
            peak = std::max(peak, s);
            if (peak - s > 24) {
                supported = false;
                break;
            }
        }
        supported = supported && s >= 0;
        if (result.completed && supported) {
            ++work.accepted_gaps;
            c.gaps[task.depth] = std::move(result.operations);
        } else
            ++work.rejected;
    }
    Paths out;
    for (auto& c : corridors) {
        auto current = c.runs[0];
        std::string ops(current[1] - current[0], '=');
        const auto& b = blocks.blocks[c.block];
        auto emit = [&]() {
            if (current[1] - current[0] > blocks.config.k)
                out.push_back({current[0], current[1],
                               b.reverse ? i64(t.size()) - current[3] : current[2],
                               b.reverse ? i64(t.size()) - current[2] : current[3], b.reverse,
                               standalone::cigar(ops), b.id});
        };
        for (std::size_t i = 0; i < c.gaps.size(); ++i) {
            auto r = c.runs[i + 1];
            if (!c.gaps[i]) {
                emit();
                current = r;
                ops.assign(r[1] - r[0], '=');
            } else {
                ops += *c.gaps[i];
                ops.append(r[1] - r[0], '=');
                current[1] = r[1];
                current[3] = r[3];
            }
        }
        emit();
    }
    return out;
}
inline std::vector<std::size_t> schedule(const std::vector<Block>& blocks, i64 nt) {
    std::vector<std::size_t> ordered(blocks.size());
    std::iota(ordered.begin(), ordered.end(), 0);
    auto start = [&](const Block& b) { return b.reverse ? nt - b.te : b.ts; };
    auto end = [&](const Block& b) { return b.reverse ? nt - b.ts : b.te; };
    std::stable_sort(ordered.begin(), ordered.end(), [&](auto i, auto j) {
        auto& a = blocks[i];
        auto& b = blocks[j];
        return std::make_tuple(a.qs, start(a), a.reverse) <
               std::make_tuple(b.qs, start(b), b.reverse);
    });
    std::vector<std::vector<std::size_t>> components;
    for (auto i : ordered) {
        auto& b = blocks[i];
        std::optional<std::pair<i64, std::size_t>> best;
        for (auto j = components.size() > 64 ? components.size() - 64 : 0; j < components.size();
             ++j) {
            auto& p = blocks[components[j].back()];
            if (p.reverse != b.reverse)
                continue;
            i64 dq = b.qs - p.qe, dt = start(b) - end(p);
            if (dq >= -256 && dq <= 2048 && dt >= -256 && dt <= 8192) {
                auto v = std::make_pair(std::abs(dq - dt), j);
                if (!best || v < *best)
                    best = v;
            }
        }
        if (best)
            components[best->second].push_back(i);
        else
            components.push_back({i});
    }
    std::vector<std::size_t> out;
    bool more = true;
    for (std::size_t d = 0; more; ++d) {
        more = false;
        for (auto& c : components)
            if (d < c.size()) {
                more = true;
                out.push_back(c[d]);
            }
    }
    return out;
}
inline Chains subclusters(Anchors a, i64 nt, Config c) {
    if (a.empty())
        return {{}};
    std::stable_sort(a.begin(), a.end(), [&](auto x, auto y) {
        return std::make_tuple(x.q, axis(x, nt, c.k), x.key) <
               std::make_tuple(y.q, axis(y, nt, c.k), y.key);
    });
    Chains groups{{a[0]}};
    i64 gap = std::max<i64>(4 * c.k, 128);
    for (std::size_t i = 1; i < a.size(); ++i) {
        auto x = groups.back().back(), y = a[i];
        i64 dq = y.q - x.q, dt = axis(y, nt, c.k) - axis(x, nt, c.k);
        if (dq >= 0 && dq <= gap && dt >= 0 && dt <= gap && std::abs(dq - dt) <= 128)
            groups.back().push_back(y);
        else
            groups.push_back({y});
    }
    Chains supported;
    for (auto& g : groups)
        if (g.size() >= 2)
            supported.push_back(std::move(g));
    if (supported.empty())
        return {std::move(a)};
    if (supported.size() > 8) {
        std::vector<std::size_t> order(supported.size());
        std::iota(order.begin(), order.end(), 0);
        auto rank = [&](auto i) {
            std::set<u64> keys;
            double w = 0;
            for (auto a : supported[i]) {
                keys.insert(a.key);
                w += a.weight;
            }
            return std::make_tuple(keys.size(), w, supported[i].size());
        };
        std::stable_sort(order.begin(), order.end(),
                         [&](auto i, auto j) { return rank(i) > rank(j); });
        std::set<std::size_t> required{0, supported.size() - 1};
        for (int i = 0; i < 6; ++i)
            required.insert(order[i]);
        Chains out;
        for (auto i : required)
            out.push_back(std::move(supported[i]));
        supported = std::move(out);
    }
    return supported;
}
inline i64 cell_count(i64 m, i64 n, i64 band) {
    if (!m || !n)
        return 0;
    i64 total = std::min(n, band) + 1;
    for (i64 i = 1; i <= m; ++i) {
        i64 lo = std::max<i64>(0, i - band), hi = std::min(n, i + band);
        if (lo <= hi)
            total += hi - lo + 1;
    }
    return total;
}
inline i64 largest_tile(i64 limit) {
    limit = std::min<i64>(250000, limit);
    i64 lo = 0, hi = std::min<i64>(4096, limit);
    while (lo < hi) {
        i64 mid = (lo + hi + 1) / 2;
        if (cell_count(mid, mid, 16) <= limit)
            lo = mid;
        else
            hi = mid - 1;
    }
    return lo;
}
struct Refined {
    std::string ops;
    i64 cells;
};
inline std::optional<Refined> banded(std::string_view q, std::string_view t, i64 limit) {
    for (auto s : {q, t})
        for (char c : s)
            if (base(c) < 0)
                return {};
    i64 m = q.size(), n = t.size(), band = std::max<i64>(16, std::abs(m - n));
    if (m && q == t) {
        if (m > limit)
            return {};
        return Refined{std::string(m, '='), m};
    }
    if (std::max(m, n) > 4096)
        return {};
    i64 cells = cell_count(m, n, band);
    if (cells > std::min<i64>(250000, limit))
        return {};
    if (!m || !n) {
        if (!m && !n)
            return {};
        return Refined{std::string(m ? m : n, m ? 'I' : 'D'), cells};
    }
    const i64 inf = m + n + 1;
    struct Row {
        i64 lo;
        std::vector<i64> costs;
        std::string trace;
        i64 get(i64 j, i64 inf) const {
            return j >= lo && j < lo + i64(costs.size()) ? costs[j - lo] : inf;
        }
    };
    std::vector<Row> rows;
    rows.push_back(
        {0, std::vector<i64>(std::min(n, band) + 1), std::string(std::min(n, band) + 1, 'D')});
    std::iota(rows[0].costs.begin(), rows[0].costs.end(), 0);
    for (i64 i = 1; i <= m; ++i) {
        i64 lo = std::max<i64>(0, i - band), hi = std::min(n, i + band);
        Row r{lo, std::vector<i64>(hi - lo + 1, inf), std::string(hi - lo + 1, 0)};
        for (i64 j = lo; j <= hi; ++j) {
            std::tuple<i64, int, char> best{inf, 9, 0};
            i64 d = rows.back().get(j - 1, inf), in = rows.back().get(j, inf),
                del = r.get(j - 1, inf);
            if (j > 0 && d < inf) {
                char op = q[i - 1] == t[j - 1] ? '=' : 'X';
                best = {d + (op == 'X'), 0, op};
            }
            if (in < inf)
                best = std::min(best, std::make_tuple(in + 1, 1, 'I'));
            if (j > 0 && del < inf)
                best = std::min(best, std::make_tuple(del + 1, 2, 'D'));
            r.costs[j - lo] = std::get<0>(best);
            r.trace[j - lo] = std::get<2>(best);
        }
        rows.push_back(std::move(r));
    }
    if (rows.back().get(n, inf) >= inf)
        return {};
    std::string ops;
    i64 i = m, j = n;
    while (i || j) {
        auto& r = rows[i];
        char op = r.trace.at(j - r.lo);
        if (!op)
            return {};
        ops += op;
        i -= op != 'D';
        j -= op != 'I';
    }
    std::reverse(ops.begin(), ops.end());
    return Refined{std::move(ops), cells};
}
inline std::optional<Path> trim(const Block& b, const Anchors& child, i64 qo, i64 to,
                                std::string_view q, std::string_view t, const Refined& r,
                                Config c) {
    i64 qs = 0, ts = 0, qn = q.size(), tn = t.size();
    std::string retained;
    if (q == t && r.ops == std::string(q.size(), '='))
        retained = r.ops;
    else {
        i64 qp = 0, tp = 0, current = 0, start = 0, startq = 0, startt = 0;
        std::optional<std::tuple<i64, i64, i64, i64, i64, i64>> best;
        for (i64 i = 0; i < i64(r.ops.size()); ++i) {
            char op = r.ops[i];
            if (current <= 0) {
                current = 0;
                start = i;
                startq = qp;
                startt = tp;
            }
            current += op == '=' ? 2 : op == 'X' ? -2 : -3;
            qp += op != 'D';
            tp += op != 'I';
            auto v = std::make_tuple(current, std::min(qp - startq, tp - startt), -start, i + 1,
                                     startq, startt);
            if (!best || std::tie(std::get<0>(v), std::get<1>(v), std::get<2>(v)) >
                             std::tie(std::get<0>(*best), std::get<1>(*best), std::get<2>(*best)))
                best = v;
        }
        if (!best)
            return {};
        auto [bestscore, span, negative, end, startq0, startt0] = *best;
        retained = r.ops.substr(-negative, end + negative);
        qs = startq0;
        ts = startt0;
        qn = std::count_if(retained.begin(), retained.end(), [](char c) { return c != 'D'; });
        tn = std::count_if(retained.begin(), retained.end(), [](char c) { return c != 'I'; });
        i64 matches = std::count(retained.begin(), retained.end(), '='),
            required = std::min({4 * c.k, i64(q.size()), i64(t.size())});
        if (std::min(qn, tn) < required || matches < std::min(2 * c.k, required) ||
            double(matches) / std::max<std::size_t>(1, retained.size()) < .52 ||
            bestscore < 2 * c.k)
            return {};
    }
    Path p{b.qs + qo + qs,
           b.qs + qo + qs + qn,
           b.reverse ? b.te - to - ts - tn : b.ts + to + ts,
           b.reverse ? b.te - to - ts : b.ts + to + ts + tn,
           b.reverse,
           standalone::cigar(retained),
           b.id};
    if (!(q == t && r.ops == std::string(q.size(), '=')) && !child.empty() &&
        std::none_of(child.begin(), child.end(), [&](auto a) {
            return p.qs <= a.q && a.q < p.qe && p.ts <= a.t && a.t < p.te;
        }))
        return {};
    return p;
}
struct Extension {
    std::string ops;
    i64 qb = 0, tb = 0, cells = 0, qseen = 0, tseen = 0;
};
inline Extension extend(std::string_view q, std::string_view t, i64 limit) {
    Extension e;
    e.ops.resize(q.size() + t.size() + 1);
    i64 stats[5];
    auto n = lia_dna_extend(q.data(), q.size(), t.data(), t.size(), 32, 24, limit, e.ops.data(),
                            e.ops.size(), stats);
    if (n < 0)
        throw std::runtime_error(lia_error());
    e.ops.resize(n);
    e.qb = stats[0];
    e.tb = stats[1];
    e.cells = stats[2];
    e.qseen = stats[3];
    e.tseen = stats[4];
    return e;
}
inline Paths refine(const std::string& q, const std::string& t, BlockResult& r, i64 remaining) {
    const auto& blocks = r.blocks;
    auto c = r.config;
    auto order = schedule(blocks, t.size());
    std::vector<Chains> children;
    for (auto i : order)
        children.push_back(subclusters(blocks[i].anchors, t.size(), c));
    std::vector<std::pair<std::size_t, std::size_t>> tasks;
    bool more = true;
    for (std::size_t d = 0; more; ++d) {
        more = false;
        for (std::size_t i = 0; i < order.size(); ++i)
            if (d < children[i].size()) {
                more = true;
                tasks.push_back({i, d});
            }
    }
    std::vector<Spans> qcovered(blocks.size()), tcovered(blocks.size());
    Paths paths;
    std::map<std::string, std::size_t> by_id;
    for (auto i : order)
        by_id[blocks[i].id] = i;
    i64 first_pass = remaining / 2;
    auto reverse = reverse_complement(t);
    for (std::size_t i = 0; i < tasks.size(); ++i) {
        auto [oi, d] = tasks[i];
        auto bi = order[oi];
        auto& b = blocks[bi];
        auto& child = children[oi][d];
        i64 budget = first_pass / i64(tasks.size() - i);
        if (budget <= 0)
            continue;
        auto rawq = std::string_view(q).substr(b.qs, b.qe - b.qs),
             rawt = std::string_view(b.reverse ? reverse : t)
                        .substr(b.reverse ? i64(t.size()) - b.te : b.ts, b.te - b.ts);
        i64 qs = 0, ts = 0, width = rawq.size();
        if (!(children[oi].size() == 1 && rawq == rawt && i64(rawq.size()) <= budget)) {
            width = std::min({i64(192), largest_tile(budget), i64(rawq.size()), i64(rawt.size())});
            if (width < c.k)
                continue;
            auto sorted = child;
            std::stable_sort(sorted.begin(), sorted.end(), [](auto a, auto b) {
                return std::tie(a.q, a.t, a.key) < std::tie(b.q, b.t, b.key);
            });
            i64 qc = rawq.size() / 2, tc = rawt.size() / 2;
            if (!sorted.empty()) {
                auto a = sorted[sorted.size() / 2];
                qc = a.q - b.qs + c.k / 2;
                tc = b.reverse ? b.te - a.t - c.k + c.k / 2 : a.t - b.ts + c.k / 2;
            }
            qs = std::max<i64>(0, std::min<i64>(rawq.size() - width, qc - width / 2));
            ts = std::max<i64>(0, std::min<i64>(rawt.size() - width, tc - width / 2));
        }
        auto qp = rawq.substr(qs, width), tp = rawt.substr(ts, width);
        auto result = banded(qp, tp, budget);
        if (!result)
            continue;
        remaining -= result->cells;
        first_pass -= result->cells;
        ++r.counts.calls;
        r.counts.refined += 2 * width;
        qcovered[bi].push_back({qs, qs + width});
        tcovered[bi].push_back({ts, ts + width});
        auto path = trim(b, child, qs, ts, qp, tp, *result, c);
        if (path)
            paths.push_back(std::move(*path));
    }
    auto limits = [&](const Block& owner, int a, i64 n) {
        i64 start = a ? owner.ts : owner.qs, end = a ? owner.te : owner.qe, lo = 0, hi = n;
        for (auto i : order) {
            auto& b = blocks[i];
            if (b.id == owner.id)
                continue;
            i64 s = a ? b.ts : b.qs, e = a ? b.te : b.qe;
            if (e <= start)
                lo = std::max(lo, (e + start) / 2);
            else if (s >= end)
                hi = std::min(hi, (end + s + 1) / 2);
            else {
                lo = std::max(lo, start);
                hi = std::min(hi, end);
            }
        }
        for (auto p : r.evidence.repeats[a]) {
            if (p.end <= start)
                lo = std::max(lo, p.end);
            else if (p.start >= end)
                hi = std::min(hi, p.start);
            else {
                if (p.start < start)
                    lo = std::max(lo, start);
                if (p.end > end)
                    hi = std::min(hi, end);
            }
        }
        return std::make_pair(lo, hi);
    };
    for (std::size_t i = 0; i < paths.size(); ++i) {
        auto& p = paths[i];
        auto bi = by_id.at(p.id);
        auto& b = blocks[bi];
        auto [ql, qh] = limits(b, 0, q.size());
        auto [tl, th] = limits(b, 1, t.size());
        i64 qs = p.qs, qe = p.qe, ts = p.ts, te = p.te;
        if (p.reverse) {
            ts = t.size() - p.te;
            te = t.size() - p.ts;
            auto old = tl;
            tl = t.size() - th;
            th = t.size() - old;
        }
        auto& oriented = p.reverse ? reverse : t;
        i64 limit = std::min<i64>(250000, remaining / i64(paths.size() - i));
        auto slice = [](const std::string& s, i64 a, i64 b) {
            a = std::clamp<i64>(a, 0, s.size());
            b = std::clamp<i64>(b, 0, s.size());
            return s.substr(a, std::max<i64>(0, b - a));
        };
        auto lq = slice(q, std::max(ql, qs - 4096), qs),
             lt = slice(oriented, std::max(tl, ts - 4096), ts);
        std::reverse(lq.begin(), lq.end());
        std::reverse(lt.begin(), lt.end());
        auto left = extend(lq, lt, limit / 2),
             right = extend(slice(q, qe, std::min(qh, qe + 4096)),
                            slice(oriented, te, std::min(th, te + 4096)), limit - left.cells);
        remaining -= left.cells + right.cells;
        r.counts.calls += (left.cells > 0) + (right.cells > 0);
        r.counts.refined += left.qseen + left.tseen + right.qseen + right.tseen;
        for (auto* e : {&left, &right})
            if (score(e->ops) < 2 * c.k) {
                e->ops.clear();
                e->qb = e->tb = 0;
            }
        qcovered[bi].push_back(
            {std::max<i64>(0, qs - left.qseen - b.qs), std::min(b.qe, qe + right.qseen) - b.qs});
        i64 as = b.reverse ? i64(t.size()) - b.te : b.ts,
            ae = b.reverse ? i64(t.size()) - b.ts : b.te;
        tcovered[bi].push_back(
            {std::max<i64>(0, ts - left.tseen - as), std::min(ae, te + right.tseen) - as});
        qs -= left.qb;
        qe += right.qb;
        ts -= left.tb;
        te += right.tb;
        std::reverse(left.ops.begin(), left.ops.end());
        p = {qs,
             qe,
             p.reverse ? i64(t.size()) - te : ts,
             p.reverse ? i64(t.size()) - ts : te,
             p.reverse,
             standalone::cigar(left.ops + operations(p.cigar) + right.ops),
             p.id};
    }
    std::map<decltype(geometry(Path{})), std::optional<Path>> unique;
    for (auto& p : paths) {
        auto [it, inserted] = unique.emplace(geometry(p), p);
        if (!inserted && it->second &&
            std::tie(it->second->reverse, it->second->cigar) != std::tie(p.reverse, p.cigar))
            it->second.reset();
    }
    Paths out;
    for (auto& [g, p] : unique)
        if (p)
            out.push_back(std::move(*p));
    for (auto i : order) {
        auto& b = blocks[i];
        r.counts.skipped +=
            b.qe - b.qs - coverage(qcovered[i]) + b.te - b.ts - coverage(tcovered[i]);
    }
    std::stable_sort(out.begin(), out.end(), path_less);
    return out;
}
struct RefineResult {
    Paths control, threaded;
    ThreadWork work;
};
inline RefineResult refine_all(const std::string& q, const std::string& t, BlockResult& r) {
    RefineResult out;
    out.threaded = thread_blocks(q, t, r, out.work);
    r.counts.calls += out.work.gaps;
    r.counts.refined += out.work.gap_bases;
    out.control = refine(q, t, r, 1000000 - out.work.used());
    return out;
}
inline void path_json(Json& j, const Path& p) {
    j.object();
    j.number("query_start", p.qs);
    j.number("query_end", p.qe);
    j.number("target_start", p.ts);
    j.number("target_end", p.te);
    j.string("strand", p.reverse ? "-" : "+");
    j.string("cigar", p.cigar);
    j.string("block_id", p.id);
    j.end();
}
inline void paths_json(Json& j, const Paths& ps) {
    j.array();
    for (auto& p : ps)
        path_json(j, p);
    j.end();
}
inline void refine_json(Json& j, const RefineResult& out, const Counters& counts) {
    j.object();
    j.key("control");
    paths_json(j, out.control);
    j.key("threaded");
    paths_json(j, out.threaded);
    j.key("work");
    j.object();
    const auto& w = out.work;
    j.number("limit", w.limit);
    j.number("states", w.states);
    j.number("comparisons", w.comparisons);
    j.number("rejected", w.rejected);
    j.number("gaps", w.gaps);
    j.number("accepted_gaps", w.accepted_gaps);
    j.number("gap_bases", w.gap_bases);
    j.number("verified_anchors", w.verified_anchors);
    j.number("anchor_visits", w.anchor_visits);
    j.number("reused_comparisons", w.reused_comparisons);
    j.end();
    j.key("counters");
    j.object();
    j.number("refinement_calls", counts.calls);
    j.number("bases_refined", counts.refined);
    j.number("bases_skipped_from_refinement", counts.skipped);
    j.end();
    j.end();
}
}  // namespace standalone::dna
