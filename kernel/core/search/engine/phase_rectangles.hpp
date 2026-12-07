#pragma once
// Sequence-derived diagnostic mask over discovered translated paths.
// A pair is eligible only in the same orientation and relative codon phase.
namespace lia_protein_priority {
struct Rectangle {
    i64 qs, qe, ts, te;
    bool reverse;
};
inline int phase(i64 q, i64 t, bool reverse) {
    int a = int(q % 3), b = int(t % 3), v = reverse ? a + b : a - b;
    return (v % 3 + 3) % 3;
}
inline std::vector<unsigned char> mask(const std::vector<RankRun>& runs,
                                       const std::vector<Rectangle>& rectangles) {
    std::vector<i64> q, t;
    std::vector<bool> reverse;
    for (auto r : runs)
        for (i64 x = r.qs; x < r.qe; ++x) {
            q.push_back(x);
            t.push_back(r.strand == 1 ? r.ts + (x - r.qs) : r.te - 1 - (x - r.qs));
            reverse.push_back(r.strand != 1);
        }
    std::vector<unsigned char> out(q.size());
    if (q.empty() || rectangles.empty())
        return out;
    std::vector<i64> axes = t, order(q.size());
    std::iota(order.begin(), order.end(), 0);
    std::sort(axes.begin(), axes.end());
    axes.erase(std::unique(axes.begin(), axes.end()), axes.end());
    std::sort(order.begin(), order.end(),
              [&](i64 a, i64 b) { return q[a] != q[b] ? q[a] < q[b] : a < b; });
    struct Event {
        i64 q;
        std::size_t l, r;
        int bucket, delta;
    };
    std::vector<Event> events;
    for (auto r : rectangles) {
        require(r.qs >= 0 && r.qe > r.qs && r.ts >= 0 && r.te > r.ts, "invalid coding rectangle");
        auto l = std::lower_bound(axes.begin(), axes.end(), r.ts) - axes.begin();
        auto end = std::lower_bound(axes.begin(), axes.end(), r.te) - axes.begin();
        int bucket = 3 * int(r.reverse) + phase(r.qs, r.reverse ? r.te - 1 : r.ts, r.reverse);
        events.push_back({r.qs, std::size_t(l), std::size_t(end), bucket, 1});
        events.push_back({r.qe, std::size_t(l), std::size_t(end), bucket, -1});
    }
    std::sort(events.begin(), events.end(),
              [](auto a, auto b) { return std::tie(a.q, a.delta) < std::tie(b.q, b.delta); });
    std::array<std::vector<i64>, 6> tree;
    for (auto& v : tree)
        v.resize(axes.size() + 1);
    auto update = [&](int bucket, std::size_t at, int amount) {
        for (auto k = at + 1; k < tree[bucket].size(); k += k & -k)
            tree[bucket][k] += amount;
    };
    std::size_t ei = 0;
    for (auto i : order) {
        while (ei < events.size() && events[ei].q <= q[i]) {
            auto e = events[ei++];
            update(e.bucket, e.l, e.delta);
            update(e.bucket, e.r, -e.delta);
        }
        int bucket = 3 * int(reverse[i]) + phase(q[i], t[i], reverse[i]);
        i64 count = 0;
        auto at = std::lower_bound(axes.begin(), axes.end(), t[i]) - axes.begin();
        for (auto k = std::size_t(at) + 1; k; k -= k & -k)
            count += tree[bucket][k];
        require(count >= 0, "negative active coding rectangles");
        out[i] = count > 0;
    }
    return out;
}
}  // namespace lia_protein_priority
