// Estimate a missing local chromosome/orientation vote only between two
// independently reciprocal neighbors. Both axes are read from the original
// arrays, so an inferred vote can never provide evidence for a second one.
using WinnerGrid = std::vector<std::vector<detail::Partner>>;

inline WinnerGrid fill_reciprocal_flanks(const WinnerGrid& own, const WinnerGrid& other) {
    WinnerGrid filled = own;
    for (size_t chr = 0; chr < own.size(); ++chr) {
        const auto& rows = own[chr];
        auto reciprocal = [&](int k) {
            const auto& p = rows[k];
            return p.score &&
                   detail::nearby(other.at(p.chromosome).at(p.bin), {int(chr), k, 0, p.reverse}) &&
                   other[p.chromosome][p.bin].score;
        };
        std::vector<int> right(rows.size(), -1);
        int next = -1;
        for (int k = int(rows.size()) - 1; k >= 0; --k) {
            right[k] = next;
            if (reciprocal(k))
                next = k;
        }
        int left = -1;
        for (int k = 0; k < int(rows.size()); ++k) {
            const int r = right[k];
            if (left >= 0 && r >= 0 && k - left <= 4 && r - k <= 4) {
                const auto& a = rows[left];
                const auto& b = rows[r];
                const int span = r - left;
                const int travel = a.reverse ? a.bin - b.bin : b.bin - a.bin;
                if (a.chromosome == b.chromosome && a.reverse == b.reverse && travel > 0 &&
                    travel <= 2 * span + 1 && rows[k].score < std::min(a.score, b.score)) {
                    const int delta = (travel * (k - left) + span / 2) / span;
                    detail::Partner inferred{a.chromosome, a.bin + (a.reverse ? -delta : delta),
                                             std::min(a.score, b.score), a.reverse};
                    if (!rows[k].score || !detail::nearby(inferred, rows[k]))
                        filled[chr][k] = inferred;
                }
            }
#ifdef LIA_FLANK_CONSENSUS
            // A single local copy can itself be a reciprocal winner. Four
            // separate reciprocal bins, distributed on both sides, may
            // corroborate a different continuous mapping through its center.
            // Competing well-supported predictions leave the original vote.
            std::array<int, 8> witnesses{};
            int count = 0, split = 0;
            for (int n = std::max(0, k - 4); n <= std::min(k + 4, int(rows.size()) - 1); ++n) {
                if (n == k || !reciprocal(n))
                    continue;
                witnesses[count++] = n;
                split += n < k;
            }
            if (split >= 2 && count - split >= 2) {
                detail::Partner consensus{};
                bool ambiguous = false;
                for (int i = 0; i < split && !ambiguous; ++i) {
                    const auto& a = rows[witnesses[i]];
                    for (int j = split; j < count; ++j) {
                        const auto& b = rows[witnesses[j]];
                        const int span = witnesses[j] - witnesses[i];
                        const int travel = a.reverse ? a.bin - b.bin : b.bin - a.bin;
                        if (a.chromosome != b.chromosome || a.reverse != b.reverse || travel < 1 ||
                            travel > 2 * span + 1)
                            continue;
                        int before = 0, after = 0;
                        for (int v = 0; v < count; ++v) {
                            const auto& p = rows[witnesses[v]];
                            const int displacement = a.reverse ? a.bin - p.bin : p.bin - a.bin;
                            const auto error = std::int64_t(displacement) * span -
                                               travel * (witnesses[v] - witnesses[i]);
                            if (p.chromosome != a.chromosome || p.reverse != a.reverse ||
                                std::abs(error) > span)
                                continue;
                            if (v < split)
                                ++before;
                            else
                                ++after;
                        }
                        if (std::min(before, after) < 2)
                            continue;
                        const int delta = (travel * (k - witnesses[i]) + span / 2) / span;
                        detail::Partner vote{a.chromosome, a.bin + (a.reverse ? -delta : delta),
                                             std::min(a.score, b.score), a.reverse};
                        if (!consensus.score)
                            consensus = vote;
                        else if (!detail::nearby(consensus, vote)) {
                            ambiguous = true;
                            break;
                        }
                    }
                }
                if (consensus.score && !ambiguous &&
                    (!rows[k].score || !detail::nearby(consensus, rows[k])))
                    filled[chr][k] = consensus;
            }
#endif
            if (reciprocal(k))
                left = k;
        }
    }
    return filled;
}
