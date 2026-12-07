// Test untranslated shoulders of an ORF pair with already matched codons.
// Windows end at the first run of occupied codons on the opposite side.
inline int anchored_domain_tails(const std::vector<Pair>& jobs, const std::vector<Orf>& orfs,
                                 Ledger& map) {
    struct Window {
        int qi, ti, x, y, dir, m, n, room;
    };
    std::vector<Window> windows;
    for (const auto& j : jobs) {
        const auto& s = j.support;
        if (s.syn < 2 || s.count < 9)
            continue;
        for (int dir : {-1, 1}) {
            int x = dir < 0 ? s.first_q : s.last_q, y = dir < 0 ? s.first_t : s.last_t;
            auto extent = [&](const Orf& o, const auto& axis, int edge) {
                int length = 0, free = 0, occupied = 0;
                for (int k = 1; k <= 180; ++k) {
                    int i = edge + dir * k;
                    if (i < 0 || i >= int(o.peptide.size()))
                        break;
                    bool vacant = axis[physical(o.start + 3 * i + 1, axis.size(), o.reverse)] < 0;
                    free += vacant;
                    occupied = vacant ? 0 : occupied + 1;
                    ++length;
                    if (occupied >= 8)
                        break;
                }
                return std::make_pair(length, free);
            };
            auto a = extent(orfs[j.q], map.to, x), b = extent(orfs[j.t], map.from, y);
            int room = std::min(a.second, b.second);
            if (room >= 5)
                windows.push_back({j.q, j.t, x, y, dir, a.first, b.first, room});
        }
    }
    std::stable_sort(windows.begin(), windows.end(), [](const auto& a, const auto& b) {
        return 1LL * a.room * (b.m + b.n) > 1LL * b.room * (a.m + a.n);
    });
    int gain = 0, budget = 600000;
    for (const auto& w : windows) {
        auto& a = orfs[w.qi];
        auto& b = orfs[w.ti];
        int context = std::min({12, w.dir > 0 ? w.x : int(a.peptide.size()) - 1 - w.x,
                                w.dir > 0 ? w.y : int(b.peptide.size()) - 1 - w.y});
        if (context < 4)
            continue;
        int cost = (context + w.m + 1) * (context + w.n + 1);
        if (cost > budget)
            continue;
        budget -= cost;
        auto fragment = [&](const Orf& o, int edge, int length) {
            std::string p;
            p.reserve(context + length + 1);
            for (int k = -context; k <= length; ++k)
                p += o.peptide[edge + w.dir * k];
            return p;
        };
        auto p = fragment(a, w.x, w.m), q = fragment(b, w.y, w.n);
        auto aligned = local(p, q, 10, 1, 1);
        int anchors = 0, identical = 0, positive = 0, tail = 0;
        unsigned letters = 0;
        bool reverse = a.reverse != b.reverse;
        std::vector<Point> free;
        for (auto [i, j] : aligned.codons) {
            int aa = w.x + w.dir * (i - context), bb = w.y + w.dir * (j - context);
            if (i <= context || j <= context) {
                if (i == j && aligned_residue(a, b, aa, map) == bb)
                    ++anchors;
                continue;
            }
            ++tail;
            positive += protein_splice::score_aa(p[i], q[j]) > 0;
            if (p[i] == q[j]) {
                ++identical;
                letters |= 1u << (p[i] - 'A');
            }
            for (int k = 0; k < 3; ++k) {
                Point pos{physical(a.start + 3 * aa + k, map.q.size(), a.reverse),
                          physical(b.start + 3 * bb + k, map.t.size(), b.reverse), reverse};
                if (map.to[pos.q] < 0 && map.from[pos.t] < 0)
                    free.push_back(pos);
            }
        }
        if (anchors >= 4 && tail >= 6 && positive * 2 >= tail && identical * 4 >= tail &&
            __builtin_popcount(letters) >= 3)
            gain += map.add(free);
    }
    return gain;
}
