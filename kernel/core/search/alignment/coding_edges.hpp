#pragma once
namespace standalone {
namespace coding_edges {
struct End {
    int codons, residue, kind;
};  // 0 ATG, 1 stop, 2 acceptor, 3 donor
inline std::vector<End> ends(const std::string& s, i64 origin, int direction) {
    std::vector<End> out;
    for (int n = 1; n <= 192; ++n) {
        i64 at = direction > 0 ? origin + 3 * (n - 1) : origin - 3 * n;
        if (at < 0 || at + 3 > i64(s.size()))
            break;
        char a = aa(s[at], s[at + 1], s[at + 2]);
        if (!a)
            break;
        if (a == '*') {
            if (direction > 0)
                out.push_back({n, 0, 1});
            break;
        }
        if (direction < 0 && s.compare(at, 3, "ATG") == 0)
            out.push_back({n, 0, 0});
        for (int residue = 0; residue < 3; ++residue) {
            i64 boundary = direction > 0 ? origin + 3 * n + residue : origin - 3 * n - residue;
            if (direction > 0 && boundary + 2 <= i64(s.size()) && s.compare(boundary, 2, "GT") == 0)
                out.push_back({n, residue, 3});
            if (direction < 0 && boundary >= 2 && s.compare(boundary - 2, 2, "AG") == 0)
                out.push_back({n, residue, 2});
        }
    }
    return out;
}
inline int nucleotide(char a, char b) {
    if (competitive::base(a) < 0 || competitive::base(b) < 0)
        return -1000000;
    if (a == b)
        return 2;
    return ((a == 'A' && b == 'G') || (a == 'G' && b == 'A') || (a == 'C' && b == 'T') ||
            (a == 'T' && b == 'C'))
               ? -1
               : -2;
}
inline int codon_score(const std::string& a, const std::string& b, int i, int j) {
    const char x = aa(a[3 * i], a[3 * i + 1], a[3 * i + 2]),
               y = aa(b[3 * j], b[3 * j + 1], b[3 * j + 2]);
    if (!x || !y || (x == '*') != (y == '*'))
        return -1000000;
    return nucleotide(a[3 * i], b[3 * j]) + nucleotide(a[3 * i + 1], b[3 * j + 1]) +
           nucleotide(a[3 * i + 2], b[3 * j + 2]) + (x == y ? 4 : -2);
}
inline std::string codon_prefix(const std::string& s, i64 origin, int direction, int n) {
    std::string out;
    out.reserve(3 * n);
    for (int i = 0; i < n; ++i) {
        i64 at = direction > 0 ? origin + 3 * i : origin - 3 * (i + 1);
        out.append(s, at, 3);
    }
    return out;
}
inline std::string global(const std::string& q, const std::string& t) {
    const int m = q.size() / 3, n = t.size() / 3, neg = -10000000;
    using Cell = std::array<int, 3>;
    std::vector<Cell> prev(n + 1, Cell{neg, neg, neg}), cur = prev;
    std::vector<unsigned char> tr((m + 1) * (n + 1));
    auto best = [](const Cell& c) {
        int a = 0;
        for (int k = 1; k < 3; ++k)
            if (c[k] > c[a])
                a = k;
        return a;
    };
    prev[0][0] = 0;
    for (int i = 1; i <= m; ++i) {
        std::fill(cur.begin(), cur.end(), Cell{neg, neg, neg});
        for (int j = 1; j <= n; ++j) {
            auto& c = cur[j];
            int p = best(prev[j - 1]), pi = prev[j][1] - 2 > prev[j][0] - 10 ? 1 : 0,
                pd = cur[j - 1][2] - 2 > cur[j - 1][0] - 10 ? 2 : 0;
            c[0] = prev[j - 1][p] + codon_score(q, t, i - 1, j - 1);
            c[1] = pi ? prev[j][1] - 2 : prev[j][0] - 10;
            c[2] = pd ? cur[j - 1][2] - 2 : cur[j - 1][0] - 10;
            tr[i * (n + 1) + j] = p | (pi << 2) | (pd << 4);
        }
        prev.swap(cur);
    }
    if (prev[n][0] <= neg / 2)
        return {};
    int i = m, j = n, s = 0;
    std::string out;
    while (i || j) {
        int packed = tr[i * (n + 1) + j], p = (packed >> (2 * s)) & 3;
        if (s == 0) {
            if (i < 1 || j < 1)
                return {};
            out += 'M';
            --i;
            --j;
        } else if (s == 1) {
            if (i < 1)
                return {};
            out += 'I';
            --i;
        } else {
            if (j < 1)
                return {};
            out += 'D';
            --j;
        }
        s = p;
    }
    std::reverse(out.begin(), out.end());
    return out;
}
}  // namespace coding_edges
inline PhaseResult refine_coding_edges(const std::string& query, const std::string& target,
                                       const RelationPaths& input,
                                       const std::vector<TerminalPath>& sensitive,
                                       const std::vector<TerminalPath>& near) {
    using namespace phase_detail;
    const i64 nq = query.size(), nt = target.size();
    const std::array<std::string, 2> sq = {query, dna::reverse_complement(query)},
                                     st = {target, dna::reverse_complement(target)};
    Pairs current = pairs(input), initial = current;
    Index qi, ti;
    for (auto v : current) {
        qi[std::get<0>(v)] = v;
        ti[std::get<1>(v)] = v;
    }
    std::map<std::string, i64> counts;
    Value audit = Value::array();
    std::set<std::tuple<i64, i64, bool, bool, int>> seen;
    for (const auto* branch : {&sensitive, &near})
        for (const auto& row : *branch) {
            const auto& p = row.path;
            const bool a = p.a, b = p.b;
            auto seed = pairs({relation_path(p)});
            auto common = intersection(seed, current);
            if (p.score < 30 || seed.size() < 90 || common.size() < .6 * seed.size())
                continue;
            const i64 qs = a ? nq - p.qe : p.qs, qe = a ? nq - p.qs : p.qe,
                      ts = b ? nt - p.te : p.ts, te = b ? nt - p.ts : p.te;
            if (qs % 3 != p.qf || ts % 3 != p.tf || (qe - qs) % 3 || (te - ts) % 3)
                continue;
            for (int dir : {-1, 1}) {
                const i64 x = dir < 0 ? qs + 24 : qe - 24, y = dir < 0 ? ts + 24 : te - 24;
                if (!seen.emplace(x, y, a, b, dir).second)
                    continue;
                bool anchored = true;
                for (i64 k = 0; k < 3; ++k) {
                    i64 xx = dir < 0 ? x - 3 + k : x + k, yy = dir < 0 ? y - 3 + k : y + k;
                    anchored &=
                        current.count({a ? nq - 1 - xx : xx, b ? nt - 1 - yy : yy, a != b}) > 0;
                }
                if (!anchored) {
                    ++counts["unpaired_inner_codon"];
                    continue;
                }
                auto qends = coding_edges::ends(sq[a], x, dir),
                     tends = coding_edges::ends(st[b], y, dir);
                struct Job {
                    coding_edges::End q, t;
                };
                std::vector<Job> jobs;
                for (auto qend : qends)
                    for (auto tend : tends)
                        if (qend.kind == tend.kind && qend.residue == tend.residue &&
                            std::abs(qend.codons - tend.codons) <= 32 && qend.codons >= 3 &&
                            tend.codons >= 3)
                            jobs.push_back({qend, tend});
                std::sort(jobs.begin(), jobs.end(), [](auto x, auto y) {
                    return std::make_tuple(std::abs(x.q.codons - x.t.codons),
                                           std::max(x.q.codons, x.t.codons), x.q.kind,
                                           x.q.residue) <
                           std::make_tuple(std::abs(y.q.codons - y.t.codons),
                                           std::max(y.q.codons, y.t.codons), y.q.kind, y.q.residue);
                });
                if (jobs.size() > 48) {
                    counts["capped_tasks"] += jobs.size() - 48;
                    jobs.resize(48);
                }
                i64 bestgain = 3;
                Pairs bestpart, bestold;
                Value bestrow;
                int bestkind = -1;
                for (auto job : jobs) {
                    i64 cells = job.q.codons * job.t.codons;
                    if (counts["cells"] + cells > 4000000) {
                        ++counts["budget_unvisited"];
                        continue;
                    }
                    counts["cells"] += cells;
                    ++counts["attempted"];
                    auto qt = coding_edges::codon_prefix(sq[a], x, dir, job.q.codons),
                         tt = coding_edges::codon_prefix(st[b], y, dir, job.t.codons);
                    auto ops = coding_edges::global(qt, tt);
                    if (ops.empty())
                        continue;
                    Pairs part = project(ops, x, y, dir, a, b, nq, nt);
                    for (int k = 0; k < job.q.residue; ++k) {
                        i64 xx = dir > 0 ? x + 3 * job.q.codons + k : x - 3 * job.q.codons - 1 - k,
                            yy = dir > 0 ? y + 3 * job.t.codons + k : y - 3 * job.t.codons - 1 - k;
                        part.emplace(a ? nq - 1 - xx : xx, b ? nt - 1 - yy : yy, a != b);
                    }
                    i64 lo = dir < 0 ? x - 3 * job.q.codons : x,
                        hi = dir < 0 ? x : x + 3 * job.q.codons;
                    i64 tl = dir < 0 ? y - 3 * job.t.codons : y,
                        th = dir < 0 ? y : y + 3 * job.t.codons;
                    i64 full_lo = lo - (dir < 0 ? job.q.residue : 0),
                        full_hi = hi + (dir > 0 ? job.q.residue : 0),
                        full_tl = tl - (dir < 0 ? job.t.residue : 0),
                        full_th = th + (dir > 0 ? job.t.residue : 0);
                    Pairs old;
                    bool external = false;
                    for (i64 z = full_lo; z < full_hi; ++z) {
                        auto found = qi.find(a ? nq - 1 - z : z);
                        if (found != qi.end()) {
                            auto v = found->second;
                            i64 yy = b ? nt - 1 - std::get<1>(v) : std::get<1>(v);
                            if (std::get<2>(v) != (a != b) || yy < full_tl || yy >= full_th)
                                external = true;
                            old.insert(v);
                        }
                    }
                    for (i64 z = full_tl; z < full_th; ++z) {
                        auto found = ti.find(b ? nt - 1 - z : z);
                        if (found != ti.end()) {
                            auto v = found->second;
                            i64 xx = a ? nq - 1 - std::get<0>(v) : std::get<0>(v);
                            if (xx < full_lo || xx >= full_hi)
                                external = true;
                            old.insert(v);
                        }
                    }
                    if (external || part.size() < old.size()) {
                        ++counts["external_or_coverage_rejected"];
                        continue;
                    }
                    auto added = difference(part, old), removed = difference(old, part);
                    if (added.empty())
                        continue;
                    Index alternative;
                    for (auto v : part)
                        alternative[std::get<0>(v)] = v;
                    auto before = local_score(sq[a], st[b], lo, hi, a, b, p.tf, qi, nq, nt),
                         after = local_score(sq[a], st[b], lo, hi, a, b, p.tf, alternative, nq, nt);
                    i64 gain = after.score - before.score;
                    // A motif is a proposal boundary, not evidence of homology.
                    if (after.protein < before.protein || after.coherent < before.coherent ||
                        after.score < 10 || gain <= bestgain)
                        continue;
                    if (after.coherent * 3 < 2 * (hi - lo) / 3) {
                        ++counts["weak_coding_rejected"];
                        continue;
                    }
                    bestgain = gain;
                    bestpart = std::move(part);
                    bestold = std::move(old);
                    bestkind = job.q.kind;
                    bestrow = Value::object({{"kind", job.q.kind == 0   ? "ATG"
                                                      : job.q.kind == 1 ? "stop"
                                                      : job.q.kind == 2 ? "splice_acceptor"
                                                                        : "splice_donor"},
                                             {"query_coding_start", full_lo},
                                             {"query_coding_end", full_hi},
                                             {"target_coding_start", full_tl},
                                             {"target_coding_end", full_th},
                                             {"query_reverse", a},
                                             {"target_reverse", b},
                                             {"gain", gain},
                                             {"before", score_value(before)},
                                             {"after", score_value(after)},
                                             {"short_phase_signal", before.broken > after.broken},
                                             {"added_pairs", added.size()},
                                             {"removed_pairs", removed.size()}});
                }
                if (bestkind >= 0) {
                    for (auto v : bestold) {
                        current.erase(v);
                        qi.erase(std::get<0>(v));
                        ti.erase(std::get<1>(v));
                    }
                    for (auto v : bestpart) {
                        current.insert(v);
                        qi[std::get<0>(v)] = v;
                        ti[std::get<1>(v)] = v;
                    }
                    ++counts[bestkind == 0   ? "accepted_ATG"
                             : bestkind == 1 ? "accepted_stop"
                             : bestkind == 2 ? "accepted_acceptor"
                                             : "accepted_donor"];
                    audit.push(std::move(bestrow));
                }
            }
        }
    counts["added_pairs"] = difference(current, initial).size();
    counts["removed_pairs"] = difference(initial, current).size();
    if (current.size() != qi.size() || current.size() != ti.size())
        throw std::logic_error("Coding edge capacity conflict");
    return {compress(current),
            Value::object(
                {{"status", "completed"},
                 {"counts", count_values(counts)},
                 {"audit", std::move(audit)},
                 {"interpretation",
                  "Inferred-frame motif-conditioned proposals scored by DNA plus amino-acid "
                  "evidence; no annotation; GT/AG is a heuristic, not a splice-site truth call"}})};
}
}  // namespace standalone
