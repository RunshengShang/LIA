#include "adaptive_route.hpp"
#pragma once

#include "input.hpp"
#include "stream_input.hpp"
#include "../../search/engine/thread_object.hpp"
#ifdef LIA_NATIVE_PAIR_THREADS
#include "native_parallel.hpp"
#endif

#include <chrono>
#include <cstdlib>
#include <memory>
#include <unordered_map>

namespace rawsynteny {
namespace detail {

constexpr int bin_bp = 8192;
constexpr int subbin_bp = 256;
constexpr int strong_minimum = 3;
constexpr int long_minimum = 2000;
constexpr std::size_t max_pair_cells = 65536;
constexpr std::uint64_t target_mask = (std::uint64_t{1} << 31) - 1;

inline std::uint64_t cell_key(int query_bin, int target_bin, bool reverse) {
    return (std::uint64_t(query_bin) << 32) | (std::uint64_t(target_bin) << 1) |
           std::uint64_t(reverse);
}

struct Cell {
    std::uint64_t key;
    std::uint32_t query, target;
};

inline unsigned occupied(std::uint32_t bits) {
    bits -= (bits >> 1) & 0x55555555u;
    bits = (bits & 0x33333333u) + ((bits >> 2) & 0x33333333u);
    return (((bits + (bits >> 4)) & 0x0f0f0f0fu) * 0x01010101u) >> 24;
}

// Bounded in-memory aggregation. Large pairs spill sorted occupancy records;
// merging combines their bitsets, so duplicates spanning spills still count once.
class Cells {
    using Path = projection::fs::path;
    struct Masks {
        std::uint32_t query = 0, target = 0;
    };
    std::unordered_map<std::uint64_t, Masks> pending_;
    std::vector<Path> levels_;
    Path directory_;
    Path combined_;
    std::size_t next_file_ = 0;
    std::size_t capacity_;

    Path new_file() {
        if (directory_.empty()) {
            static std::atomic<std::uint64_t> sequence{0};
            const auto parent = projection::fs::temp_directory_path();
            const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
            while (directory_.empty()) {
                auto candidate = parent / ("lia-locus-" + std::to_string(stamp) + "-" +
                                           std::to_string(sequence++));
                if (projection::fs::create_directory(candidate))
                    directory_ = std::move(candidate);
            }
        }
        return directory_ / std::to_string(next_file_++);
    }

    static bool read(std::istream& input, Cell& cell) {
        if (input.read(reinterpret_cast<char*>(&cell), sizeof(cell)))
            return true;
        projection::require(input.eof() && !input.bad() && input.gcount() == 0,
                            "Truncated locus evidence spill");
        return false;
    }

    static void write(std::ostream& output, const Cell& cell) {
        output.write(reinterpret_cast<const char*>(&cell), sizeof(cell));
    }

    Path merge(const Path& first, const Path& second) {
        const auto result = new_file();
        std::ifstream a(first, std::ios::binary), b(second, std::ios::binary);
        projection::require(bool(a) && bool(b), "Cannot read locus evidence spill");
        std::ofstream out(result, std::ios::binary);
        out.exceptions(std::ios::badbit | std::ios::failbit);
        Cell x{}, y{};
        bool has_x = read(a, x), has_y = read(b, y);
        while (has_x && has_y) {
            if (x.key < y.key) {
                write(out, x);
                has_x = read(a, x);
            } else if (y.key < x.key) {
                write(out, y);
                has_y = read(b, y);
            } else {
                write(out, {x.key, x.query | y.query, x.target | y.target});
                has_x = read(a, x);
                has_y = read(b, y);
            }
        }
        while (has_x) {
            write(out, x);
            has_x = read(a, x);
        }
        while (has_y) {
            write(out, y);
            has_y = read(b, y);
        }
        out.close();
        a.close();
        b.close();
        projection::fs::remove(first);
        projection::fs::remove(second);
        return result;
    }

    void spill() {
        if (pending_.empty())
            return;
        std::vector<Cell> sorted;
        sorted.reserve(pending_.size());
        for (const auto& entry : pending_)
            sorted.push_back({entry.first, entry.second.query, entry.second.target});
        std::sort(sorted.begin(), sorted.end(),
                  [](const Cell& a, const Cell& b) { return a.key < b.key; });
        pending_.clear();
        auto carry = new_file();
        std::ofstream output(carry, std::ios::binary);
        output.exceptions(std::ios::badbit | std::ios::failbit);
        output.write(reinterpret_cast<const char*>(sorted.data()),
                     std::streamsize(sorted.size() * sizeof(Cell)));
        output.close();
        for (auto& level : levels_) {
            if (level.empty()) {
                level = std::move(carry);
                return;
            }
            carry = merge(level, carry);
            level.clear();
        }
        levels_.push_back(std::move(carry));
    }

  public:
    explicit Cells(std::size_t capacity = max_pair_cells) : capacity_(capacity) {
        projection::require(capacity > 0, "Empty locus spill capacity");
    }

    Cells(const Cells&) = delete;
    Cells& operator=(const Cells&) = delete;

    ~Cells() {
        if (!directory_.empty()) {
            std::error_code ignored;
            for (std::size_t i = 0; i < next_file_; ++i)
                projection::fs::remove(directory_ / std::to_string(i), ignored);
            projection::fs::remove(directory_, ignored);
        }
    }

    void combine(std::uint64_t key, std::uint32_t query, std::uint32_t target) {
        auto entry = pending_.find(key);
        if (entry == pending_.end()) {
            if (pending_.size() == capacity_)
                spill();
            entry = pending_.try_emplace(key).first;
        }
        entry->second.query |= query;
        entry->second.target |= target;
    }
    void add(int q, int t, bool reverse) {
        combine(cell_key(q / bin_bp, t / bin_bp, reverse),
                std::uint32_t{1} << ((q % bin_bp) / subbin_bp),
                std::uint32_t{1} << ((t % bin_bp) / subbin_bp));
    }

    void seal() {
        if (levels_.empty())
            return;
        spill();
        for (const auto& level : levels_) {
            if (!level.empty())
                combined_ = combined_.empty() ? level : merge(combined_, level);
        }
    }

    template <class F> void for_each(F consume) const {
        if (combined_.empty()) {
            for (const auto& entry : pending_)
                consume(Cell{entry.first, entry.second.query, entry.second.target});
            return;
        }
        std::ifstream input(combined_, std::ios::binary);
        projection::require(bool(input), "Cannot read merged locus evidence");
        Cell cell{};
        while (read(input, cell))
            consume(cell);
    }
};

inline bool positive(const projection::Block& block) {
    return block.paired >= 24 && block.score >= std::max<std::int64_t>(800, 8LL * block.paired);
}

inline bool gapless(const projection::Block& block) {
    return block.paired == block.e - block.q && block.paired == block.u - block.t;
}

template <class F>
void sample(const projection::Block& block, std::string_view cigar, bool distributed, F consume) {
    std::int64_t next = distributed ? subbin_bp / 2 : block.paired / 2;
    const std::int64_t step = distributed ? subbin_bp : block.paired;
    if (gapless(block)) {
        for (; next < block.paired; next += step)
            consume(block.rev ? block.e - 1 - int(next) : block.q + int(next), block.t + int(next));
        return;
    }
    int q = block.rev ? block.e : block.q;
    int t = block.t;
    std::int64_t paired = 0;
    projection::operations(cigar, [&](int length, char op) {
        if (op == 'm') {
            while (next < paired + length) {
                const int offset = int(next - paired);
                consume(block.rev ? q - 1 - offset : q + offset, t + offset);
                next += step;
            }
            paired += length;
        }
        if (op != 'd')
            q += block.rev ? -length : length;
        if (op != 'i')
            t += length;
    });
}

struct Partner {
    int chromosome = -1;
    int bin = 0;
    unsigned score = 0;
    bool reverse = false;
};

inline bool nearby(const Partner& a, const Partner& b) {
    return a.chromosome == b.chromosome && a.reverse == b.reverse && std::abs(a.bin - b.bin) <= 1;
}

struct Competition {
    // At most three distinct cells can belong to the best partner's local
    // neighborhood in one focal bin, so rank four always exposes the best rival.
    std::array<Partner, 4> best{};

    void add(Partner contender) {
        const auto key = [](const Partner& p) {
            return std::tuple{-int(p.score), p.chromosome, p.reverse, p.bin};
        };
        for (auto& current : best) {
            if (contender.score && (!current.score || key(contender) < key(current)))
                std::swap(contender, current);
        }
    }

    Partner winner() const {
        if (best[0].score < strong_minimum)
            return {};
        for (std::size_t i = 1; i < best.size() && best[i].score; ++i) {
            if (!nearby(best[0], best[i]))
                return 2 * best[0].score >= 3 * best[i].score ? best[0] : Partner{};
        }
        return best[0];
    }
};

template <class Entry> std::vector<std::vector<Entry>> by_bin(const projection::Fasta& fasta) {
    std::vector<std::vector<Entry>> result;
    result.reserve(fasta.seq.size());
    for (const auto& seq : fasta.seq)
        result.emplace_back(std::size_t(seq.length - 1) / bin_bp + 1);
    return result;
}

}  // namespace detail

#include "reciprocal_flanks.hpp"
#include "reciprocal_corridor.hpp"

class Catalog {
    WeightMode active_ = WeightMode::original;
    std::vector<GapAxis> qcost_, tcost_;
    std::vector<projection::Pair> pairs_;
    std::vector<std::vector<detail::Partner>> query_winners_, target_winners_;
    WinnerGrid qflanks_, tflanks_;
    CorridorGrid qcorridors_, tcorridors_;
    bool allow_query_copies_, allow_target_copies_;

    int at(const projection::Pair& pair, bool reverse, int q, int t, bool conflicts) const {
        const int qb = q / detail::bin_bp;
        const int tb = t / detail::bin_bp;
        const bool use_flanks = conflicts && active_ == WeightMode::reciprocal;
        if (use_flanks && supported_corridor(qcorridors_[pair.q][qb], query_winners_[pair.q][qb],
                                             tcorridors_[pair.t][tb], target_winners_[pair.t][tb],
                                             pair.q, pair.t, qb, tb, reverse))
            return 2;
        const auto& qbest = (use_flanks ? qflanks_ : query_winners_)[pair.q][qb];
        const auto& tbest = (use_flanks ? tflanks_ : target_winners_)[pair.t][tb];
        const bool qmatch = qbest.score && detail::nearby(qbest, {pair.t, tb, 0, reverse});
        const bool tmatch = tbest.score && detail::nearby(tbest, {pair.q, qb, 0, reverse});
        if ((!allow_query_copies_ && qbest.score && !qmatch) ||
            (!allow_target_copies_ && tbest.score && !tmatch))
            return conflicts ? -1 : 0;
        return int(qmatch) + int(tmatch);
    }

    int classify(const projection::Pair& pair, const projection::Block& block,
                 std::string_view cigar, bool conflicts = false) const {
        std::array<int, 3> counts{};
        int contrary = 0;
        detail::sample(block, cigar, block.paired >= detail::long_minimum, [&](int q, int t) {
            const int evidence = at(pair, block.rev, q, t, conflicts);
            if (evidence < 0)
                ++contrary;
            else
                ++counts[evidence];
        });
        // A long row can cross a bin boundary at its midpoint. Require a
        // majority of sampled paired columns before elevating the whole row.
        const int majority = (counts[0] + counts[1] + counts[2] + contrary) / 2 + 1;
        if (contrary >= majority)
            return -1;
        if (counts[2] >= majority)
            return 2;
        return counts[1] + counts[2] >= majority ? 1 : 0;
    }

  public:
    Catalog(const std::vector<projection::Pair>& pairs, const projection::Fasta& query,
            const projection::Fasta& target, int threads, bool allow_query_copies = false,
            bool allow_target_copies = false)
        : pairs_(pairs), query_winners_(detail::by_bin<detail::Partner>(query)),
          target_winners_(detail::by_bin<detail::Partner>(target)),
          allow_query_copies_(allow_query_copies), allow_target_copies_(allow_target_copies) {
        projection::require(threads >= 1 && threads <= 64, "Invalid locus evidence thread count");
        std::set<std::pair<int, int>> observed;
        for (const auto& pair : pairs_) {
            projection::require(pair.q >= 0 && std::size_t(pair.q) < query.seq.size() &&
                                    pair.t >= 0 && std::size_t(pair.t) < target.seq.size(),
                                "Invalid locus evidence pair");
            projection::require(observed.emplace(pair.q, pair.t).second,
                                "Duplicate locus evidence pair");
        }
        auto qvotes = detail::by_bin<detail::Competition>(query);
        auto tvotes = detail::by_bin<detail::Competition>(target);
        std::vector<std::mutex> qlocks(query.seq.size()), tlocks(target.seq.size());
        std::vector<std::size_t> order(pairs_.size());
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(),
                  [&](auto a, auto b) { return pairs_[a].bytes > pairs_[b].bytes; });
        std::atomic<std::size_t> next{0};
        std::atomic<bool> failed{false};
        std::exception_ptr error;
        std::mutex error_lock;
        int outer = threads;
#ifdef LIA_NATIVE_PAIR_THREADS
        const PairLayout layout(pairs, threads);
        outer = layout.outer;
#endif
        auto worker = [&] {
            try {
                while (!failed.load(std::memory_order_relaxed)) {
                    const auto index = next.fetch_add(1, std::memory_order_relaxed);
                    if (index >= order.size())
                        break;
                    const auto& pair = pairs_[order[index]];
                    detail::Cells cells;
                    {
                        const projection::Mapping mapped(pair.path);
                        auto vote = [&](detail::Cells& accumulator, const auto& block) {
                            if (!detail::positive(block))
                                return;
                            const std::string_view cigar(mapped.data + block.off, block.len);
                            detail::sample(block, cigar, block.paired >= detail::long_minimum,
                                           [&](int q, int t) { accumulator.add(q, t, block.rev); });
                        };
#ifdef LIA_NATIVE_PAIR_THREADS
                        PairTeam team(layout.slots(mapped.size));
                        if (team.size() > 1) {
                            auto bounds = boundaries(mapped, team.size());
                            std::vector<std::unique_ptr<detail::Cells>> partial(bounds.size() - 1);
                            team.run(partial.size(), [&](std::size_t i) {
                                auto block_cells = std::make_unique<detail::Cells>();
                                stream_input(mapped, query.seq[pair.q], target.seq[pair.t],
                                             bounds[i], bounds[i + 1],
                                             [&](const auto& b) { vote(*block_cells, b); });
                                block_cells->seal();
                                partial[i] = std::move(block_cells);
                            });
                            for (auto& subset : partial)
                                subset->for_each([&](const detail::Cell& c) {
                                    cells.combine(c.key, c.query, c.target);
                                });
                        } else
#endif
                            stream_input(mapped, query.seq[pair.q], target.seq[pair.t], 0,
                                         mapped.size, [&](const auto& b) { vote(cells, b); });
                    }
                    cells.seal();
                    std::scoped_lock lock(qlocks[pair.q], tlocks[pair.t]);
                    cells.for_each([&](const detail::Cell& cell) {
                        const auto score =
                            std::min(detail::occupied(cell.query), detail::occupied(cell.target));
                        if (score < detail::strong_minimum)
                            return;
                        const int qb = int(cell.key >> 32);
                        const int tb = int((cell.key >> 1) & detail::target_mask);
                        const bool reverse = (cell.key & 1) != 0;
                        qvotes[pair.q][qb].add({pair.t, tb, score, reverse});
                        tvotes[pair.t][tb].add({pair.q, qb, score, reverse});
                    });
                }
            } catch (...) {
                std::lock_guard lock(error_lock);
                if (!error)
                    error = std::current_exception();
                failed.store(true, std::memory_order_relaxed);
            }
        };
        std::vector<std::thread> pool;
        try {
            for (std::size_t i = 1; i < std::min(std::size_t(outer), order.size()); ++i)
                pool.emplace_back(worker);
            worker();
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
            for (auto& thread : pool)
                thread.join();
            throw;
        }
        for (auto& thread : pool)
            thread.join();
        if (error)
            std::rethrow_exception(error);
        for (std::size_t i = 0; i < qvotes.size(); ++i)
            for (std::size_t j = 0; j < qvotes[i].size(); ++j)
                query_winners_[i][j] = qvotes[i][j].winner();
        for (std::size_t i = 0; i < tvotes.size(); ++i)
            for (std::size_t j = 0; j < tvotes[i].size(); ++j)
                target_winners_[i][j] = tvotes[i][j].winner();

        if (!allow_query_copies_ && !allow_target_copies_) {
            const char* tier = std::getenv("LIA_NATIVE_UPSTREAM_TIER");
            active_ = choose_weights(Occupancy(query_winners_), Occupancy(target_winners_),
                                     tier ? tier : "auto");
            if (active_ == WeightMode::reciprocal) {
                qflanks_ = fill_reciprocal_flanks(query_winners_, target_winners_);
                tflanks_ = fill_reciprocal_flanks(target_winners_, query_winners_);
                qcorridors_ = reciprocal_corridors(query_winners_, target_winners_);
                tcorridors_ = reciprocal_corridors(target_winners_, query_winners_);
            }
            if (active_ == WeightMode::sparse) {
                for (const auto& bins : query_winners_)
                    qcost_.emplace_back(bins);
                for (const auto& bins : target_winners_)
                    tcost_.emplace_back(bins);
            }
        }
    }
    WeightMode active() const {
        return active_;
    }
    const GapAxis& query_cost(int id) const {
        return qcost_.at(id);
    }
    const GapAxis& target_cost(int id) const {
        return tcost_.at(id);
    }
    int class_of(std::size_t pair_id, const projection::Block& block,
                 const projection::Mapping& mapping, bool conflicts = false) const {
        const auto& pair = pairs_.at(pair_id);
        if (block.paired <= 0)
            return 0;
        if (detail::gapless(block))
            return classify(pair, block, {}, conflicts);
        projection::require(block.off <= mapping.size && block.len <= mapping.size - block.off,
                            "Invalid CIGAR offset in locus evidence lookup");
        return classify(pair, block, {mapping.data + block.off, block.len}, conflicts);
    }

    int class_of(std::size_t pair_id, const projection::Block& block) const {
        const auto& pair = pairs_.at(pair_id);
        if (block.paired <= 0)
            return 0;
        if (detail::gapless(block))
            return classify(pair, block, {});
        // Calls made outside a native parse callback retain at most one raw
        // mapping per thread. Pass the existing mapping in projection hot paths.
        LIA_THREAD_OBJECT(path, projection::fs::path{});
        LIA_THREAD_OBJECT(mapping, std::unique_ptr<projection::Mapping>{});
        if (!mapping || path != pair.path) {
            auto opened = std::make_unique<projection::Mapping>(pair.path);
            path = pair.path;
            mapping = std::move(opened);
        }
        return class_of(pair_id, block, *mapping);
    }
};

}  // namespace rawsynteny
