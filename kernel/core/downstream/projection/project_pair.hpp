#include "local_rank.hpp"
#pragma once
#include "native_parallel.hpp"
#include "locus_support.hpp"
#include "chain_membership.hpp"

namespace rawsynteny {

template <class Metrics>
void score_pair(std::size_t id, const projection::Pair& pair, const projection::Seq& query,
                const projection::Seq& target, const Catalog& catalog,
                const projection::fs::path& work, bool on_query, bool on_target, int slots,
                Metrics& stats, std::array<std::int64_t, 4>& counts) {
    using namespace projection;
    Mapping file(pair.path);
    PairTeam team(slots);
    vector<Block> rows;
    if (slots == 1) {
        parse(file, query, target, [&](Block b) {
            ++stats.rows;
            stats.occurrences += b.paired;
            if (b.paired)
                rows.push_back(b);
        });
    } else {
        auto bounds = boundaries(file, slots);
#ifdef LIA_ENGINEERED
        const auto slices = bounds.size() - 1;
        vector<size_t> offsets(slices + 1);
        team.run(slices, [&](size_t k) {
            const auto lo = bounds[k], hi = bounds[k + 1];
            if (hi > lo)
                offsets[k + 1] =
                    std::count(file.data + lo, file.data + hi, '\n') + (file.data[hi - 1] != '\n');
        });
        std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
        rows.resize(offsets.back());
        vector<int64_t> columns(slices);
        team.run(slices, [&](size_t k) {
            auto cursor = offsets[k];
            parse_slice(file, query, target, bounds[k], bounds[k + 1], [&](Block b) {
                rows[cursor++] = b;
                columns[k] += b.paired;
            });
            require(cursor == offsets[k + 1], "GENERAL row count changed");
        });
        stats.rows += rows.size();
        stats.occurrences += std::accumulate(columns.begin(), columns.end(), int64_t{0});
        rows.erase(
            std::remove_if(rows.begin(), rows.end(), [](const Block& b) { return !b.paired; }),
            rows.end());
#else
        struct Batch {
            vector<Block> rows;
            std::int64_t input = 0, columns = 0;
        };
        vector<Batch> batches(bounds.size() - 1);
        team.run(batches.size(), [&](std::size_t k) {
            auto& batch = batches[k];
            parse_slice(file, query, target, bounds[k], bounds[k + 1], [&](Block b) {
                ++batch.input;
                batch.columns += b.paired;
                if (b.paired)
                    batch.rows.push_back(b);
            });
        });
        std::size_t total = 0;
        for (const auto& batch : batches)
            total += batch.rows.size();
        rows.reserve(total);
        for (auto& batch : batches) {
            rows.insert(rows.end(), batch.rows.begin(), batch.rows.end());
            vector<Block>().swap(batch.rows);
            stats.rows += batch.input;
            stats.occurrences += batch.columns;
        }
#endif
    }
    require(rows.size() < INT_MAX, "Too many rows in one sequence pair");
    vector<int> strands[2];
    for (std::size_t i = 0; i < rows.size(); ++i)
        strands[rows[i].rev].push_back(int(i));

    const bool reciprocal = on_query && on_target && catalog.active() == WeightMode::reciprocal;
    vector<signed char> evidence(reciprocal ? rows.size() : 0);
    const auto groups =
        std::max<std::size_t>(1, std::min<std::size_t>(slots * 4, (rows.size() + 1023) / 1024));
    if (reciprocal)
        team.run(groups, [&](std::size_t group) {
            for (auto i = rows.size() * group / groups; i < rows.size() * (group + 1) / groups;
                 ++i) {
                auto& row = rows[i];
                evidence[i] = catalog.class_of(id, row, file, true);
                // A positive locus witness permits a long-range link. An unknown
                // locus keeps its original weight. An explicit rival gets no bonus.
                if (evidence[i] > 0)
                    row.score *= 4;
            }
        });
    vector<ChainMembership> membership;
    if (on_query && on_target && catalog.active() == WeightMode::sparse)
        weighted_chain(rows, strands, query.length, target.length, catalog.query_cost(pair.q),
                       catalog.target_cost(pair.t), [&](std::size_t n, auto f) { team.run(n, f); });
    else if (reciprocal)
        membership = rank_chain_members(rows, strands, query.length, target.length,
                                        [&](std::size_t n, auto f) { team.run(n, f); });
    else
        pair_chain(rows, strands, query.length, target.length, slots,
                   [&](std::size_t n, auto f) { team.run(n, f); });

    vector<std::int64_t> ranks;
    if (on_query && on_target)
        ranks.resize(rows.size());
    auto partitions =
        std::max<std::size_t>(1, std::min<std::size_t>(slots * 4, (rows.size() + 1023) / 1024));
    vector<std::array<std::int64_t, 4>> partial(partitions);
    team.run(partitions, [&](std::size_t k) {
        for (auto i = rows.size() * k / partitions; i < rows.size() * (k + 1) / partitions; ++i) {
            auto& b = rows[i];

            const int witness = reciprocal ? int(evidence[i]) : catalog.class_of(id, b, file);
            const int support = std::max(0, witness);
            if (reciprocal) {
                const auto weighted_score = b.score;
                auto inherited = (b.rank - b.score) / 4;
                if (support)
                    b.score /= 4;
                if (witness <= 0) {
                    // A missing locus vote may still be genuine. Allow twice
                    // the inherited support available to an explicit rival.
                    inherited = witness < 0 ? local_evidence::inherited(inherited)
                                            : 2 * local_evidence::inherited(inherited / 2);
                }
                inherited =
                    limit_chain_inheritance(membership[i], weighted_score, witness, inherited);
                b.rank = b.score + inherited;
            }
            const auto local_rank = b.rank;
            ++partial[k][support];
            b.rank += std::int64_t(support == 2   ? 64
                                   : support == 1 ? 16
                                                  : 0) *
                      std::min(256, b.paired);
            if (!ranks.empty()) {
                const bool usable = support == 2 || (support == 1 && b.score >= 0) ||
                                    b.score >= std::max<std::int64_t>(800, 8LL * b.paired) ||
                                    local_rank - b.score >= 4000;
                ranks[i] = usable ? b.rank : INT64_MIN;
                if (!usable)
                    ++partial[k][3];
            }
        }
    });
    for (auto& p : partial)
        for (int i = 0; i < 4; ++i)
            counts[i] += p[i];
    if (on_query && on_target)
        write_vec(temp(work, 'r', id), ranks);
    team.run(on_query && on_target ? 2 : 1, [&](std::size_t axis) {
        const bool q = on_query && axis == 0;
        local(rows, file, temp(work, q ? 'q' : 't', id), q, q ? query.length : target.length);
    });
}
}  // namespace rawsynteny
