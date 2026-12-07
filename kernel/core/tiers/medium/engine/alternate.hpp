#pragma once
// Preserve independent local alignments that passed extension but lost a query
// or target coordinate to a different placement. Exact copies share a key.
struct AlternatePlacements {
    const std::string& q;
    const std::string& t;
    const std::string& rc;
    RelationPaths paths;
    std::set<std::tuple<int, int, int, int, bool>> seen;
    void consider(const Match& h) {
        if (h.ops.size() < 24 || h.merit < 45)
            return;
        if (h.ops.find_first_of("ID") == std::string::npos) {
            int len = int(h.ops.size());
            if (seen.count({h.q, h.q + len, h.t, h.t + len, h.rev}))
                return;
        }
        int x = h.q, y = h.t, same = 0, paired = 0, score = 0;
        unsigned letters = 0;
        char previous = 0;
        const auto& target = h.rev ? rc : t;
        for (char op : h.ops) {
            if (op == 'I' || op == 'D') {
                score -= previous == op ? 18 : 430;
                x += op == 'I';
                y += op == 'D';
            } else {
                int b = base(q[x]);
                if (b >= 0)
                    letters |= 1u << b;
                same += b >= 0 && q[x] == target[y];
                ++paired;
                score += competitive::substitution(q[x++], target[y++]);
            }
            previous = op;
        }
        if (__builtin_popcount(letters) < 3 ||
            (score < 3000 && !(h.codon_supported && paired >= 27 && same * 2 >= paired)))
            return;
        if (!seen.emplace(h.q, x, h.t, y, h.rev).second)
            return;
        std::string geometry = h.ops;
        for (char& op : geometry)
            if (op != 'I' && op != 'D')
                op = 'M';
        int n = int(t.size());
        paths.push_back({h.q, x, h.rev ? n - y : h.t, h.rev ? n - h.t : y, h.rev, cigar(geometry),
                         "alternate-" + std::to_string(paths.size())});
    }
};
inline thread_local AlternatePlacements* active_alternates = nullptr;
struct AlternateScope {
    AlternatePlacements* previous;
    explicit AlternateScope(AlternatePlacements& placements) : previous(active_alternates) {
        active_alternates = &placements;
    }
    ~AlternateScope() {
        active_alternates = previous;
    }
};
