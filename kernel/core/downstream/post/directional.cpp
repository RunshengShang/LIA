// Directional refinement of a native one-axis projection. Coordinates are
// inherited from the native filter and retained as whole ungapped blocks.
#if defined(__GNUC__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#endif
#define main continuity_project_main_unused
#include "project.cpp"
#undef main
#if defined(__GNUC__)
#pragma GCC diagnostic pop
#endif

#include <limits>
#include <tuple>

namespace {
constexpr int LOOKBACK_PER_BUCKET = 8;

struct TailBucket {
    std::array<int, LOOKBACK_PER_BUCKET> ids{};
    int count = 0;

    void erase(int id) {
        auto last = ids.begin() + count;
        auto position = std::find(ids.begin(), last, id);
        if (position != last) {
            std::move(position + 1, last, position);
            --count;
        }
    }

    void push(int id) {
        if (count == LOOKBACK_PER_BUCKET) {
            std::move(ids.begin() + 1, ids.end(), ids.begin());
            --count;
        }
        ids[count++] = id;
    }
};

struct Chain {
    int first;
    int last;
    int64_t paired = 0;
    int64_t supported = 0;
    int64_t reciprocal = 0;
    bool keep = false;

    void append(int index, int length, unsigned char support) {
        last = index;
        paired += length;
        if (support >= 1)
            supported += length;
        if (support == 2)
            reciprocal += length;
    }

    void apply_floor(int64_t weak) {
        // Select the same support-majority floor used by the adaptive
        // one-to-one candidate. Gap lengths never add to paired support.
        int64_t floor = weak;
        if (2 * reciprocal >= paired)
            floor = (weak + 2) / 3;
        else if (2 * supported >= paired)
            floor = (2 * weak + 1) / 3;
        keep = paired >= floor;
    }
};

void refine_query(const string& query, const std::vector<string>& targets,
                  const std::vector<Block>& blocks, const std::vector<unsigned char>& support,
                  int max_gap, int weak_floor, Counts& stats, Output& out) {
    using Partner = std::pair<int, int>;
    using Buckets = std::map<int64_t, TailBucket>;
    using ConnectionRank = std::tuple<int, int, int, int>;

    const int64_t bucket_width = int64_t(max_gap) + 1;
    std::map<Partner, Buckets> groups;
    std::vector<Chain> chains;
    std::vector<int> next(blocks.size(), -1);
    std::vector<int> owner(blocks.size(), -1);
    for (int index = 0; index < static_cast<int>(blocks.size()); ++index) {
        const Block& block = blocks[index];
        Buckets& tails = groups[{block.target, block.reverse}];
        const int64_t low = std::max(0, block.t - max_gap) / bucket_width;
        const int64_t high = block.t / bucket_width;
        int chosen = -1;
        ConnectionRank best{};
        // A gap at most MAX_GAP can end in either the current target bucket
        // or the preceding one. A bucket retains only eight recent tails.
        for (int64_t key = low; key <= high; ++key) {
            const auto bucket = tails.find(key);
            if (bucket == tails.end())
                continue;
            const auto& recent = bucket->second;
            for (int i = recent.count - 1; i >= 0; --i) {
                const int candidate = recent.ids[i];
                const int last = chains[candidate].last;
                const Block& tail = blocks[last];
                const int query_gap = block.q - (tail.q + tail.length);
                const int target_gap = block.t - (tail.t + tail.length);
                if (query_gap < 0 || query_gap > max_gap || target_gap < 0 || target_gap > max_gap)
                    continue;
                const ConnectionRank rank{continuity::gap_cost(query_gap, target_gap),
                                          std::max(query_gap, target_gap),
                                          std::abs(query_gap - target_gap), -last};
                if (chosen < 0 || rank < best) {
                    chosen = candidate;
                    best = rank;
                }
            }
        }
        if (chosen < 0) {
            chosen = static_cast<int>(chains.size());
            chains.push_back({index, index});
        } else {
            const int last = chains[chosen].last;
            const Block& tail = blocks[last];
            auto old_bucket = tails.find((tail.t + tail.length) / bucket_width);
            old_bucket->second.erase(chosen);
            if (!old_bucket->second.count)
                tails.erase(old_bucket);
            next[last] = index;
        }
        chains[chosen].append(index, block.length, support[index]);
        owner[index] = chosen;
        tails[(block.t + block.length) / bucket_width].push(chosen);
    }

    for (Chain& chain : chains) {
        chain.apply_floor(weak_floor);
        if (chain.keep) {
            ++stats.hist[chain.paired];
            stats.path_bp += chain.paired;
        }
    }
    int previous = -1;
    int node = 0;
    for (int index = 0; index < static_cast<int>(blocks.size()); ++index) {
        const Block& block = blocks[index];
        const string& target = targets[block.target];
        const bool keep = chains[owner[index]].keep;
        out.maf_row(query, target, block, keep);
        if (!keep) {
            ++stats.excluded;
            stats.excluded_bp += block.length;
            continue;
        }
        const char* relation = previous < 0 ? "start" : edge(blocks[previous], block);
        out.edges << query << '\t' << block.q << '\t' << block.q + block.length << '\t' << target
                  << '\t' << (block.reverse ? '-' : '+') << '\t' << block.t << '\t'
                  << block.t + block.length << '\t' << node + 1 << '\t' << node << '\t' << relation
                  << '\n';
        previous = index;
        ++node;
        ++stats.rows;
        stats.bp += block.length;
    }

    std::vector<int> members;
    for (const Chain& chain : chains) {
        if (!chain.keep)
            continue;
        members.clear();
        for (int index = chain.first; index >= 0; index = next[index])
            members.push_back(index);
        const Block& first = blocks[chain.first];
        const Block& last = blocks[chain.last];
        out.paths << query << '\t' << first.q << '\t' << last.q + last.length << '\t'
                  << targets[first.target] << '\t' << (first.reverse ? '-' : '+') << '\t' << first.t
                  << '\t' << last.t + last.length << '\t' << chain.paired << '\t' << members.size()
                  << '\n';
        out.chain(query, targets, blocks, members, chain.paired);
    }
}
}  // namespace

int main(int argc, char** argv) try {
    if (argc != 5)
        throw std::runtime_error("Usage: directional INPUT OUTPUT MAX_GAP WEAK_FLOOR");
    const int max_gap = integer(argv[3]);
    const int weak_floor = integer(argv[4]);
    const fs::path input(argv[1]), output(argv[2]);
    std::ifstream edges(input / "primary-edges.tsv");
    std::ifstream support(input / "support.u8", std::ios::binary);
    string line;
    if (!std::getline(edges, line) || line != header)
        throw std::runtime_error("Invalid native edge header");
    if (!support)
        throw std::runtime_error("Missing per-block raw locus support");
    if (!fs::create_directory(output))
        throw std::runtime_error("Staging directory already exists");
    Output out(input, output, true);
    Counts stats;
    std::vector<Block> blocks;
    std::vector<unsigned char> classes;
    std::vector<string> targets;
    std::map<string, int, std::less<>> target_ids;
    std::map<string, bool> seen;
    string query;
    while (std::getline(edges, line)) {
        const auto fields = columns(line);
        if (fields[0] != query) {
            if (!query.empty())
                refine_query(query, targets, blocks, classes, max_gap, weak_floor, stats, out);
            blocks.clear();
            classes.clear();
            query = fields[0];
            if (query.empty() || !seen.emplace(query, true).second)
                throw std::runtime_error("Unsorted reference groups");
        }
        if (query.empty() || fields[3].empty())
            throw std::runtime_error("Missing query or target name");
        auto target = target_ids.find(fields[3]);
        if (target == target_ids.end()) {
            targets.emplace_back(fields[3]);
            target = target_ids.emplace(targets.back(), static_cast<int>(targets.size() - 1)).first;
        }
        const int q = integer(fields[1]);
        const int t = integer(fields[5]);
        const int length = integer(fields[2]) - q;
        if (length <= 0 || integer(fields[6]) - t != length ||
            (fields[4] != "+" && fields[4] != "-")) {
            throw std::runtime_error("Invalid paired block");
        }
        if ((!blocks.empty() && blocks.back().q > q) ||
            blocks.size() >= std::numeric_limits<int>::max()) {
            throw std::runtime_error("Out-of-order or oversized query batch");
        }
        const int cls = support.get();
        if (cls < 0 || cls > 2)
            throw std::runtime_error("Invalid per-block raw locus support");
        blocks.push_back({q, t, length, target->second, fields[4] == "-"});
        classes.push_back(static_cast<unsigned char>(cls));
    }
    if (edges.bad())
        throw std::runtime_error("Edge read failed");
    if (support.peek() != std::char_traits<char>::eof() || support.bad()) {
        throw std::runtime_error("Trailing or unreadable locus support");
    }
    if (!blocks.empty())
        refine_query(query, targets, blocks, classes, max_gap, weak_floor, stats, out);
    out.finish();
    stats.report();
    return 0;
} catch (const std::exception& error) {
    std::cerr << "directional: " << error.what() << '\n';
    return 1;
}
