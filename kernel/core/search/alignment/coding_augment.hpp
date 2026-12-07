#pragma once
#include <alignment/coding_rescue.hpp>
namespace coding_augment {
using competitive::Point;
inline bool enabled = true;
inline coding_rescue::Result refine(const std::string& q, const std::string& t,
                                    const std::vector<Point>& input,
                                    const std::vector<coding_rescue::Candidate>* cached = nullptr,
                                    coding_rescue::ProposalChecks* checks = nullptr) {
    coding_rescue::Result out;
    auto& c = out.counts;
    std::vector<coding_rescue::Candidate> fresh;
    if (!cached)
        fresh = coding_rescue::propose(q, t, {}, c, input);
    const auto& props = cached ? *cached : fresh;
    if (cached)
        c["cached_proposals"] = props.size();
    auto sorted = input;
    std::sort(sorted.begin(), sorted.end());
    auto protected_pairs = protein_splice::exact_cores(q, t, sorted);
    std::set<Point> work(input.begin(), input.end());
    std::vector<int> qm(q.size(), -1), tm(t.size(), -1);
    std::vector<bool> rev(q.size());
    for (auto p : input) {
        qm[p.q] = p.t;
        tm[p.t] = p.q;
        rev[p.q] = p.reverse;
    }
    protein_splice::OrientedSequences oriented(q, t);
    for (std::size_t i = 0; i < props.size(); ++i) {
        const auto& p = props[i];
        if (coding_rescue::static_margin(q, t, p, oriented, checks, i) < 6)
            continue;
        auto sig = coding_rescue::static_signal(q, t, p, oriented, checks, i);
        if (sig.informative < 12)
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
        auto node = [&](long long key) {
            auto it = nodes.find(key);
            if (it != nodes.end())
                return it->second;
            int i = parent.size();
            parent.push_back(i);
            nodes[key] = i;
            return i;
        };
        auto find = [&](int i) {
            int x = i;
            while (parent[x] != x)
                x = parent[x];
            while (parent[i] != i) {
                int z = parent[i];
                parent[i] = x;
                i = z;
            }
            return x;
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
        // Protein/genome proposals may contain split codons. Couple columns by the
        // source codon, rather than assuming every three query-sorted points form one.
        std::map<int, int> codons;
        for (auto z : p.pairs) {
            int a = p.job.source_q ? z.q : z.t;
            if (p.job.rev)
                a = int(p.job.source_q ? q.size() : t.size()) - 1 - a;
            if (a < p.job.start || a >= p.job.end)
                continue;
            int k = (a - p.job.start) / 3;
            auto it = codons.find(k);
            if (it == codons.end())
                codons[k] = z.q;
            else
                unite(node(2LL * it->second), node(2LL * z.q));
        }
        std::map<int, std::vector<Point>> olds, news;
        for (auto z : before)
            olds[find(node(2LL * z.q))].push_back(z);
        for (auto z : p.pairs)
            news[find(node(2LL * z.q))].push_back(z);
        for (auto& [id, next] : news) {
            auto prior = olds[id];
            if (next.size() <= prior.size())
                continue;
            ++c["augmenting_components"];
            int lo = next.front().q, hi = next.back().q + 1, tlo = INT32_MAX, thi = -1;
            std::set<int> qnew, tnew;
            std::set<Point> ns(next.begin(), next.end());
            for (auto z : next) {
                qnew.insert(z.q);
                tnew.insert(z.t);
                tlo = std::min(tlo, z.t);
                thi = std::max(thi, z.t + 1);
            }
            if (hi - lo > 384 || thi - tlo > 384)
                continue;
            bool valid = true;
            for (auto z : prior) {
                if (!qnew.count(z.q) || !tnew.count(z.t) ||
                    (!ns.count(z) && protected_pairs.count(z)))
                    valid = false;
                if (qm[z.q] != z.t || rev[z.q] != z.reverse)
                    valid = false;
            }
            if (!valid) {
                ++c["coverage_or_core_rejected"];
                continue;
            }
            auto a = std::lower_bound(p.pairs.begin(), p.pairs.end(), Point{lo, INT32_MIN, false}),
                 b = std::lower_bound(p.pairs.begin(), p.pairs.end(), Point{hi, INT32_MIN, false});
            int left = 0, right = 0;
            for (auto it = a; it != p.pairs.begin() && left < 12;) {
                auto z = *--it;
                if (lo - z.q > 96 || qm[z.q] != z.t || rev[z.q] != z.reverse)
                    break;
                ++left;
            }
            for (auto it = b; it != p.pairs.end() && right < 12; ++it) {
                auto z = *it;
                if (z.q - hi > 96 || qm[z.q] != z.t || rev[z.q] != z.reverse)
                    break;
                ++right;
            }
            if (left < 6 || right < 6) {
                ++c["flank_rejected"];
                continue;
            }
            auto bs = protein_splice::coding_signal(prior, p.job, q, t, &oriented),
                 as = protein_splice::coding_signal(next, p.job, q, t, &oriented);
            double gain = protein_splice::relation_score(next, p.job, q, t, &oriented) -
                          protein_splice::relation_score(prior, p.job, q, t, &oriented);
            if (as.identical < bs.identical || as.coherent < bs.coherent || gain < 12) {
                ++c["evidence_rejected"];
                continue;
            }
            for (auto z : next) {
                if (qm[z.q] >= 0 && !before.count({z.q, qm[z.q], rev[z.q]}))
                    valid = false;
                if (tm[z.t] >= 0 && !before.count({tm[z.t], z.t, rev[tm[z.t]]}))
                    valid = false;
            }
            if (!valid)
                continue;
            for (auto z : prior) {
                work.erase(z);
                qm[z.q] = -1;
                tm[z.t] = -1;
                if (!ns.count(z))
                    ++c["removed_pairs"];
            }
            std::set<Point> os(prior.begin(), prior.end());
            for (auto z : next) {
                if (qm[z.q] >= 0 || tm[z.t] >= 0)
                    throw std::logic_error("Augmentation capacity conflict");
                work.insert(z);
                qm[z.q] = z.t;
                tm[z.t] = z.q;
                rev[z.q] = z.reverse;
                protected_pairs.insert(z);
                if (!os.count(z))
                    ++c["added_pairs"];
            }
            ++c["accepted"];
        }
    }
    out.pairs.assign(work.begin(), work.end());
    return out;
}
}  // namespace coding_augment
