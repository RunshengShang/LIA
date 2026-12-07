#pragma once
#include <alignment/coding_augment.hpp>
// Select alternating augmenting paths first, then assess the complete affected
// codons. Coupling codons before checking capacity incorrectly lets an unusable
// path veto a separate, coverage-preserving path in the same codon.
namespace coding_paths {
using competitive::Point;
inline bool enabled = true;
inline coding_rescue::Result refine(const std::string& q, const std::string& t,
                                    const std::vector<Point>& input,
                                    const std::vector<coding_rescue::Candidate>& props,
                                    coding_rescue::ProposalChecks* checks = nullptr) {
    coding_rescue::Result out;
    auto& c = out.counts;
    auto sorted = input;
    std::sort(sorted.begin(), sorted.end());
    auto protected_pairs = protein_splice::exact_cores(q, t, sorted);
    std::set<Point> work(input.begin(), input.end());
    std::vector<int> qm(q.size(), -1), tm(t.size(), -1);
    std::vector<bool> rev(q.size());
    for (auto z : input) {
        qm[z.q] = z.t;
        tm[z.t] = z.q;
        rev[z.q] = z.reverse;
    }
    protein_splice::OrientedSequences oriented(q, t);
    for (std::size_t i = 0; i < props.size(); ++i) {
        const auto& p = props[i];
        if (coding_rescue::static_margin(q, t, p, oriented, checks, i) < 6 ||
            coding_rescue::static_signal(q, t, p, oriented, checks, i).informative < 12)
            continue;
        std::set<Point> before;
        for (auto z : p.pairs) {
            if (qm[z.q] >= 0)
                before.insert({z.q, qm[z.q], rev[z.q]});
            if (tm[z.t] >= 0) {
                int x = tm[z.t];
                before.insert({x, z.t, rev[x]});
            }
        }
        std::map<long long, int> nodes;
        std::vector<int> parent;
        auto node = [&](long long k) {
            auto it = nodes.find(k);
            if (it != nodes.end())
                return it->second;
            int i = parent.size();
            parent.push_back(i);
            nodes[k] = i;
            return i;
        };
        auto find = [&](int i) {
            int r = i;
            while (parent[r] != r)
                r = parent[r];
            while (i != r) {
                int a = parent[i];
                parent[i] = r;
                i = a;
            }
            return r;
        };
        auto unite = [&](int a, int b) {
            a = find(a);
            b = find(b);
            if (a != b)
                parent[b] = a;
        };
        for (auto z : before)
            unite(node(2LL * z.q), node(2LL * z.t + 1));
        for (auto z : p.pairs)
            unite(node(2LL * z.q), node(2LL * z.t + 1));
        std::map<int, std::vector<Point>> olds, news;
        for (auto z : before)
            olds[find(node(2LL * z.q))].push_back(z);
        for (auto z : p.pairs)
            news[find(node(2LL * z.q))].push_back(z);
        std::vector<std::pair<std::vector<Point>, std::vector<Point>>> eligible;
        auto src = [&](Point z) {
            int x = p.job.source_q ? z.q : z.t;
            return p.job.rev ? int(p.job.source_q ? q.size() : t.size()) - 1 - x : x;
        };
        for (auto& [id, next] : news) {
            auto prior = olds[id];
            if (next.size() <= prior.size())
                continue;
            ++c["augmenting_paths"];
            std::set<int> nx, ny;
            std::set<Point> ns(next.begin(), next.end());
            int qlo = INT32_MAX, qhi = -1, tlo = INT32_MAX, thi = -1;
            for (auto z : next) {
                nx.insert(z.q);
                ny.insert(z.t);
                qlo = std::min(qlo, z.q);
                qhi = std::max(qhi, z.q);
                tlo = std::min(tlo, z.t);
                thi = std::max(thi, z.t);
            }
            bool good = qhi - qlo < 384 && thi - tlo < 384;
            for (auto z : prior)
                if (!nx.count(z.q) || !ny.count(z.t) || (protected_pairs.count(z) && !ns.count(z)))
                    good = false;
            if (!good) {
                ++c["capacity_or_core_rejected"];
                continue;
            }
            int left = 0, right = 0;
            for (auto z : p.pairs) {
                if (z.q >= qlo - 512 && z.q < qlo && qm[z.q] == z.t && rev[z.q] == z.reverse)
                    ++left;
                if (z.q > qhi && z.q <= qhi + 512 && qm[z.q] == z.t && rev[z.q] == z.reverse)
                    ++right;
            }
            if (left < 6 || right < 6) {
                ++c["flank_rejected"];
                continue;
            }
            eligible.push_back({prior, next});
        }
        // A second graph joins only feasible paths that touch the same source codon.
        std::vector<int> ep(eligible.size());
        std::iota(ep.begin(), ep.end(), 0);
        auto ef = [&](int i) {
            while (ep[i] != i)
                i = ep[i];
            return i;
        };
        std::map<int, int> codons;
        for (int i = 0; i < int(eligible.size()); ++i)
            for (auto z : eligible[i].second) {
                int k = (src(z) - p.job.start) / 3;
                auto it = codons.find(k);
                if (it == codons.end())
                    codons[k] = i;
                else
                    ep[ef(i)] = ef(it->second);
            }
        std::map<int, std::vector<int>> groups;
        for (int i = 0; i < int(eligible.size()); ++i)
            groups[ef(i)].push_back(i);
        for (auto& [id, ids] : groups) {
            std::set<Point> prior, next;
            for (int i : ids) {
                prior.insert(eligible[i].first.begin(), eligible[i].first.end());
                next.insert(eligible[i].second.begin(), eligible[i].second.end());
            }
            int low = INT32_MAX, high = -1;
            for (auto z : next) {
                low = std::min(low, src(z));
                high = std::max(high, src(z));
            }
            for (auto z : prior) {
                low = std::min(low, src(z));
                high = std::max(high, src(z));
            }
            low = std::max(p.job.start, low - (low - p.job.start) % 3 - 6);
            high = std::min(p.job.end, high + 9);
            if (high - low > 1024)
                continue;
            std::set<Point> context;
            int n = p.job.source_q ? q.size() : t.size();
            for (int a = low; a < high; ++a) {
                int x = p.job.rev ? n - 1 - a : a;
                if (p.job.source_q) {
                    if (qm[x] >= 0)
                        context.insert({x, qm[x], rev[x]});
                } else if (tm[x] >= 0)
                    context.insert({tm[x], x, rev[tm[x]]});
            }
            auto changed = context;
            for (auto z : prior)
                changed.erase(z);
            changed.insert(next.begin(), next.end());
            std::vector<Point> bv(context.begin(), context.end()),
                nv(changed.begin(), changed.end());
            auto j = p.job;
            j.start = low;
            j.end = high;
            auto bs = protein_splice::coding_signal(bv, j, q, t, &oriented),
                 as = protein_splice::coding_signal(nv, j, q, t, &oriented);
            double gain = protein_splice::relation_score(nv, j, q, t, &oriented) -
                          protein_splice::relation_score(bv, j, q, t, &oriented);
            if (as.identical < bs.identical || as.coherent < bs.coherent || gain < 12) {
                ++c["evidence_rejected"];
                continue;
            }
            bool valid = true;
            for (auto z : prior)
                if (qm[z.q] != z.t || rev[z.q] != z.reverse)
                    valid = false;
            for (auto z : next) {
                if (qm[z.q] >= 0 && !prior.count({z.q, qm[z.q], rev[z.q]}))
                    valid = false;
                if (tm[z.t] >= 0 && !prior.count({tm[z.t], z.t, rev[tm[z.t]]}))
                    valid = false;
            }
            if (!valid)
                continue;
            for (auto z : prior) {
                work.erase(z);
                qm[z.q] = -1;
                tm[z.t] = -1;
                if (!next.count(z))
                    ++c["removed_pairs"];
            }
            for (auto z : next) {
                if (qm[z.q] >= 0 || tm[z.t] >= 0)
                    throw std::logic_error("Coding augmenting-path conflict");
                work.insert(z);
                qm[z.q] = z.t;
                tm[z.t] = z.q;
                rev[z.q] = z.reverse;
                protected_pairs.insert(z);
                if (!prior.count(z))
                    ++c["added_pairs"];
            }
            ++c["accepted"];
        }
    }
    out.pairs.assign(work.begin(), work.end());
    return out;
}
}  // namespace coding_paths
