// Included by locus_support.hpp after the original winner definitions.
struct ReciprocalCorridor {
    int chromosome = -1;
    int low = 0;
    int high = 0;
    unsigned support = 0;
    unsigned direct = 0;
    bool reverse = false;

    bool contains(int partner, int bin, bool sign) const {
        return partner == chromosome && reverse == sign && bin >= low - 1 && bin <= high + 1;
    }
};

using CorridorGrid = std::vector<std::vector<ReciprocalCorridor>>;

inline CorridorGrid reciprocal_corridors(const WinnerGrid& own, const WinnerGrid& other) {
    constexpr int flank_limit = 8;
    CorridorGrid result(own.size());
    for (std::size_t chromosome = 0; chromosome < own.size(); ++chromosome) {
        const auto& winners = own[chromosome];
        auto& corridors = result[chromosome];
        corridors.resize(winners.size());

        // Scan original winners only, excluding the center from its own flanks.
        std::vector<int> right(winners.size());
        int next = -1;
        for (int bin = int(winners.size()) - 1; bin >= 0; --bin) {
            right[bin] = next;
            const auto& winner = winners[bin];
            if (!winner.score)
                continue;
            const auto& reciprocal = other.at(winner.chromosome).at(winner.bin);
            if (!reciprocal.score ||
                !detail::nearby(reciprocal, {int(chromosome), bin, 0, winner.reverse}))
                continue;
            corridors[bin].direct = std::min(winner.score, reciprocal.score);
            next = bin;
        }

        int left = -1;
        for (int bin = 0; bin < int(winners.size()); ++bin) {
            auto& corridor = corridors[bin];
            const int end = right[bin];
            if (left >= 0 && end >= 0 && bin - left <= flank_limit && end - bin <= flank_limit) {
                const auto& begin_winner = winners[left];
                const auto& end_winner = winners[end];
                const int travel = begin_winner.reverse ? begin_winner.bin - end_winner.bin
                                                        : end_winner.bin - begin_winner.bin;
                if (begin_winner.chromosome == end_winner.chromosome &&
                    begin_winner.reverse == end_winner.reverse && travel > 0 &&
                    travel <= 2 * (end - left) + 1) {
                    corridor.chromosome = begin_winner.chromosome;
                    corridor.low = std::min(begin_winner.bin, end_winner.bin);
                    corridor.high = std::max(begin_winner.bin, end_winner.bin);
                    corridor.support = std::min(corridors[left].direct, corridors[end].direct);
                    corridor.reverse = begin_winner.reverse;
                }
            }
            if (corridor.direct)
                left = bin;
        }
    }
    return result;
}

inline bool supported_corridor(const ReciprocalCorridor& query, const detail::Partner& query_winner,
                               const ReciprocalCorridor& target,
                               const detail::Partner& target_winner, int query_chromosome,
                               int target_chromosome, int query_bin, int target_bin, bool reverse) {
    if (!query.contains(target_chromosome, target_bin, reverse) ||
        !target.contains(query_chromosome, query_bin, reverse))
        return false;

    const auto support = std::min(query.support, target.support);
    const bool query_rival =
        query.direct > support &&
        !detail::nearby(query_winner, {target_chromosome, target_bin, 0, reverse});
    const bool target_rival =
        target.direct > support &&
        !detail::nearby(target_winner, {query_chromosome, query_bin, 0, reverse});
    return !query_rival && !target_rival;
}
