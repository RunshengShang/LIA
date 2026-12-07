#pragma once
namespace lia_weighted_order {
struct Segment {
    i64 start, end, diagonal, weight;
    bool reverse;
};
inline std::vector<i64> weights(const std::vector<RankRun>& canonical,
                                const std::vector<Segment>& sources, i64 n) {
    using Line = std::pair<bool, i64>;
    struct Event {
        i64 x, weight;
        bool start;
    };
    struct Span {
        i64 a, b, weight;
    };
    std::map<Line, std::vector<Event>> events;
    for (auto s : sources) {
        require(s.start >= 0 && s.end > s.start && s.weight > 0, "weighted source span");
        auto& e = events[{s.reverse, s.diagonal}];
        e.push_back({s.start, s.weight, true});
        e.push_back({s.end, s.weight, false});
    }
    std::map<Line, std::vector<Span>> spans;
    for (auto& [line, es] : events) {
        std::sort(es.begin(), es.end(), [](auto a, auto b) {
            return std::tie(a.x, a.start, a.weight) < std::tie(b.x, b.start, b.weight);
        });
        std::multiset<i64> active;
        std::size_t i = 0;
        while (i < es.size()) {
            auto x = es[i].x;
            do {
                auto e = es[i++];
                if (e.start)
                    active.insert(e.weight);
                else {
                    auto p = active.find(e.weight);
                    require(p != active.end(), "unbalanced source events");
                    active.erase(p);
                }
            } while (i < es.size() && es[i].x == x);
            if (i < es.size() && !active.empty() && es[i].x > x)
                spans[line].push_back({x, es[i].x, *active.rbegin()});
        }
        require(active.empty(), "unclosed source events");
    }
    std::vector<i64> out;
    out.reserve(n);
    for (auto r : canonical) {
        Line key{r.strand != 1, (r.strand == 1 ? r.ts : -r.te) - r.qs};
        auto f = spans.find(key);
        require(f != spans.end(), "canonical run missing source");
        const auto& ss = f->second;
        auto at = std::lower_bound(ss.begin(), ss.end(), r.qs,
                                   [](const auto& s, i64 x) { return s.b <= x; });
        i64 x = r.qs;
        while (x < r.qe) {
            require(at != ss.end() && at->a <= x && at->b > x, "canonical position missing source");
            auto end = std::min(r.qe, at->b);
            out.insert(out.end(), std::size_t(end - x), at->weight);
            x = end;
            ++at;
        }
    }
    require(i64(out.size()) == n, "weighted source count mismatch");
    return out;
}
}  // namespace lia_weighted_order
