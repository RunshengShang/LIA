#pragma once
#include "chains.hpp"

namespace rawsynteny {

// Add previously unselected complete-projection columns without breaking any
// existing collinear adjacency. Target space is reserved in physical coordinates.
template <class Anchor>
std::int64_t
retain_native(const projection::fs::path& complete, std::vector<std::vector<Anchor>>& anchors,
              std::vector<projection::Free>& target_free, const projection::Fasta& query,
              const projection::Fasta& target, std::ostream& audit, bool independent) {
    using namespace projection;
    std::ifstream edges(complete / "primary-edges.tsv"),
        support(complete / "support.u8", std::ios::binary);
    string line;
    require(bool(std::getline(edges, line)) && line.compare(0, 10, "reference\t") == 0 &&
                bool(support),
            "Missing complete projection");
    for (auto& a : anchors)
        std::sort(a.begin(), a.end(), [](const Anchor& x, const Anchor& y) { return x.q < y.q; });
    vector<vector<Anchor>> more(anchors.size());
    vector<size_t> cursor(anchors.size());
    vector<int> last_query_end(anchors.size(), 0);
    int prev_query = -1, prev_gap_target_end = 0;
    size_t prev_gap = SIZE_MAX;
    std::int64_t added = 0;
    while (std::getline(edges, line)) {
        const auto f = fields<10>(line);
        int qi = query.ids.at(string(f[0])), ti = target.ids.at(string(f[3]));
        int q = num<int>(f[1]), end = num<int>(f[2]), t = num<int>(f[5]);
        bool rev = f[4] == "-";
        int cls = support.get(), tlen = target.seq[ti].length;
        require(cls >= 0 && cls <= 2 && (rev || f[4] == "+") && q >= last_query_end[qi] &&
                    q < end && end <= query.seq[qi].length && t >= 0 &&
                    num<int>(f[6]) - t == end - q && int64_t(t) + end - q <= tlen,
                "Invalid or overlapping complete-projection row");
        last_query_end[qi] = end;
        auto& base = anchors[qi];
        size_t& at = cursor[qi];
        for (int x = q; x < end;) {
            while (at < base.size() && base[at].q + base[at].n <= x)
                ++at;
            const Anchor* right = at < base.size() ? &base[at] : nullptr;
            if (right && right->q <= x) {
                x = std::min(end, right->q + right->n);
                continue;
            }
            const Anchor* left = at ? &base[at - 1] : nullptr;
            int stop = right ? std::min(end, right->q) : end;
            int lo = x, hi = stop;
            bool inside = left && right && left->partner == right->partner &&
                          left->rev == right->rev && left->t + left->n <= right->t;
            auto matches = [&](const Anchor* a) { return a && a->partner == ti && a->rev == rev; };
            if (prev_query != qi || prev_gap != at) {
                prev_gap = at;
                prev_query = qi;
                prev_gap_target_end = 0;
            }
            if (inside) {
                if (!matches(left)) {
                    x = stop;
                    continue;
                }
                auto t0 = std::max(left->t + left->n, prev_gap_target_end);
                lo += std::min(hi - lo, std::max(0, t0 - (t + (lo - q))));
                hi -= std::min(hi - lo, std::max(0, (t + (hi - q)) - right->t));
            } else {
                const int ts = t + (lo - q), te = t + (hi - q);
                bool on_left = matches(left) && ts >= left->t + left->n &&
                               ts - left->t - left->n <= 20000 && lo - left->q - left->n <= 20000;
                bool on_right = matches(right) && te <= right->t && right->t - te <= 20000 &&
                                right->q - hi <= 20000;
                const int minimum = cls == 2 ? 12 : cls == 1 ? 24 : INT_MAX;
                if (!on_left && !on_right && !(independent && hi - lo >= minimum)) {
                    x = stop;
                    continue;
                }
            }
            if (lo < hi) {
                const int ts = t + (lo - q), te = t + (hi - q);
                target_free[ti].take(rev ? tlen - te : ts, rev ? tlen - ts : te, [&](int a, int b) {
                    int u = rev ? tlen - b : a, v = rev ? tlen - a : b;
                    int s = lo + (u - ts);
                    more[qi].push_back({s, u, v - u, ti, rev});
                    audit << query.seq[qi].name << '\t' << s << '\t' << s + v - u << '\t'
                          << target.seq[ti].name << '\t' << (rev ? '-' : '+') << '\t' << u << '\t'
                          << v << '\n';
                    added += v - u;
                    if (inside)
                        prev_gap_target_end = std::max(prev_gap_target_end, v);
                });
            }
            x = stop;
        }
    }
    require(!edges.bad() && support.peek() == EOF && !support.bad(),
            "Incomplete complete-projection stream");
    for (size_t i = 0; i < anchors.size(); ++i)
        anchors[i].insert(anchors[i].end(), more[i].begin(), more[i].end());
    return added;
}
}  // namespace rawsynteny
