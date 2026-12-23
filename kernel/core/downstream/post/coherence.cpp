// Partition an already selected one-to-one projection by local evidence.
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

#include "endpoints.hpp"
#include "../../search/engine/thread_object.hpp"
#include <charconv>
#include <cmath>
#include <limits>
#include <set>
#include <tuple>

namespace {
constexpr int RUN_GAP = 10000;
constexpr int SEED_CELL = 1000;
constexpr int EVIDENCE_CELL = 250000;
constexpr int SINGLE_BLOCK_SEED_BP = 1024;
constexpr int64_t MIN_BACKGROUND_BP = 1000000;

struct Settings {
    double threshold_pct = 5;
    int seed_bp = 512;
    int orphan_bp = 1024;
};

struct Report {
    int64_t query_genome_bp = 0;
    int queries = 0;
    int broad_queries = 0;
    int queries_with_weak = 0;

    bool has_background() const {
        return query_genome_bp >= MIN_BACKGROUND_BP;
    }
};

struct Run {
    int begin, end;
    int64_t paired;
    bool seed;
};

using Sizes = std::map<string, int, std::less<>>;
using Tile = std::tuple<int, int, int, int>;

Sizes load_sizes(const fs::path& path, Report& report) {
    std::ifstream input(path);
    if (!input)
        throw std::runtime_error("Unable to open query sizes");
    Sizes sizes;
    for (string line; std::getline(input, line);) {
        std::istringstream row(line);
        string name, value;
        if (!(row >> name) || name.front() == '#')
            continue;
        if (!(row >> value))
            throw std::runtime_error("Missing query size");
        const int length = integer(value);
        if (!sizes.emplace(name, length).second)
            throw std::runtime_error("Duplicate query size");
        report.query_genome_bp += length;
    }
    if (input.bad() || sizes.empty())
        throw std::runtime_error("Missing query sizes");
    return sizes;
}

double percentage(const char* text) {
    std::size_t end = 0;
    const string input(text);
    const double value = std::stod(input, &end);
    if (end != input.size() || !std::isfinite(value) || value < 0 || value > 100) {
        throw std::runtime_error("Threshold percentage must be between 0 and 100");
    }
    return value;
}

bool local(const Block& left, const Block& right) {
    const int q_gap = right.q - (left.q + left.length);
    const int t_gap = right.t - (left.t + left.length);
    return left.target == right.target && left.reverse == right.reverse && 0 <= q_gap &&
           q_gap <= RUN_GAP && 0 <= t_gap && t_gap <= RUN_GAP;
}

struct OccupiedCells {
    int last = -1;
    int count = 0;

    void add(int start, int length) {
        if (count >= 3)
            return;
        const int first = start / SEED_CELL;
        const int end = (start + length - 1) / SEED_CELL;
        count += std::max(0, end - std::max(first, last + 1) + 1);
        last = end;
    }
};

std::vector<Run> find_runs(const std::vector<Block>& blocks, int seed_bp) {
    std::vector<Run> runs;
    const int size = static_cast<int>(blocks.size());
    for (int first = 0; first < size;) {
        Run run{first, first, 0, false};
        OccupiedCells query, target;
        bool long_block = false;
        do {
            const auto& block = blocks[run.end++];
            run.paired += block.length;
            long_block |= block.length >= SINGLE_BLOCK_SEED_BP;
            query.add(block.q, block.length);
            target.add(block.t, block.length);
        } while (run.end < size && local(blocks[run.end - 1], blocks[run.end]));
        run.seed = long_block || (run.paired >= seed_bp && query.count >= 3 && target.count >= 3);
        runs.push_back(run);
        first = run.end;
    }
    return runs;
}

template <class Visitor>
bool visit_tiles(const std::vector<Block>& blocks, const Run& run, Visitor visit) {
    for (int index = run.begin; index < run.end; ++index) {
        const auto& block = blocks[index];
        int q = block.q, t = block.t, remaining = block.length;
        while (remaining > 0) {
            // Traverse only tiles containing an actual paired column. Taking
            // a Cartesian product of the two axes would add invented support.
            if (visit(q / EVIDENCE_CELL, block.target, block.reverse, t / EVIDENCE_CELL))
                return true;
            const int take = std::min(
                {remaining, EVIDENCE_CELL - q % EVIDENCE_CELL, EVIDENCE_CELL - t % EVIDENCE_CELL});
            q += take;
            t += take;
            remaining -= take;
        }
    }
    return false;
}

bool near_seed(const std::set<Tile>& seeds, int q, int partner, int strand, int t) {
    for (int query_cell = q - 1; query_cell <= q + 1; ++query_cell) {
        const auto entry = seeds.lower_bound({query_cell, partner, strand, t - 1});
        if (entry != seeds.end()) {
            const auto [sq, sp, ss, st] = *entry;
            if (sq == query_cell && sp == partner && ss == strand && st <= t + 1)
                return true;
        }
    }
    return false;
}

void write_edge(std::ostream& out, const string& query, const string& target, const Block& block,
                int node, const char* relation) {
    // One write per row avoids repeated formatted I/O on millions of blocks.
    LIA_THREAD_OBJECT(line, string{});
    line.assign(query);
    auto field = [&](int value) {
        char buf[16];
        auto end = std::to_chars(buf, buf + sizeof(buf), value).ptr;
        line += '\t';
        line.append(buf, end);
    };
    field(block.q);
    field(block.q + block.length);
    line += '\t';
    line += target;
    line += block.reverse ? "\t-" : "\t+";
    field(block.t);
    field(block.t + block.length);
    field(node + 1);
    field(node);
    line += '\t';
    line += relation;
    line += '\n';
    out.write(line.data(), line.size());
}

void filter_query(const string& query, int query_length, const std::vector<string>& targets,
                  const std::vector<Block>& blocks, const Settings& settings, Counts& counts,
                  Report& report, Output& out, std::ostream& weak, std::ostream& audit) {
    const auto runs = find_runs(blocks, settings.seed_bp);
    const int tile_count = (query_length - 1) / EVIDENCE_CELL + 1;
    const int required =
        std::max(3, static_cast<int>(std::ceil(settings.threshold_pct * tile_count / 100.0)));
    std::set<int> query_tiles;
    std::set<Tile> seeds;
    for (const auto& run : runs) {
        if (!run.seed)
            continue;
        visit_tiles(blocks, run, [&](int q, int t, int strand, int t_cell) {
            seeds.emplace(q, t, strand, t_cell);
            query_tiles.insert(q);
            return false;
        });
    }
    const bool enough_background = report.has_background();
    const bool broad =
        enough_background && query_tiles.size() >= static_cast<std::size_t>(required);
    const int64_t before_bp = counts.bp, before_weak = counts.excluded_bp;
    ++report.queries;
    report.broad_queries += broad;
    int previous = -1, node = 0;
    std::map<std::pair<int, bool>, std::vector<endpoint::Fragment>> groups;
    std::vector<int> kept;
    endpoint::Fragment* current = nullptr;
    int fragment = 0;
    for (const auto& run : runs) {
        const bool keep =
            !enough_background || broad || run.seed || run.paired >= settings.orphan_bp ||
            (!seeds.empty() && visit_tiles(blocks, run, [&](int q, int t, int strand, int t_cell) {
                return near_seed(seeds, q, t, strand, t_cell);
            }));
        if (keep) {
            counts.path_bp += run.paired;
            if (out.active) {
                const auto& first = blocks[run.begin];
                const auto& last = blocks[run.end - 1];
                out.paths << query << '\t' << first.q << '\t' << last.q + last.length << '\t'
                          << targets[first.target] << '\t' << (first.reverse ? '-' : '+') << '\t'
                          << first.t << '\t' << last.t + last.length << '\t' << run.paired << '\t'
                          << run.end - run.begin << '\n';
            }
        }
        for (int i = run.begin; i < run.end; ++i) {
            const auto& block = blocks[i];
            const string& target = targets[block.target];
            if (out.active) {
                out.maf_row(query, target, block, keep);
                if (out.qsize.at(query) != query_length)
                    throw std::runtime_error("Query sizes and MAF disagree");
                if (block.t + block.length > out.tsize.at(target))
                    throw std::runtime_error("Invalid MAF target coordinate");
            }
            if (!keep) {
                ++counts.excluded;
                counts.excluded_bp += block.length;
                if (out.active)
                    write_edge(weak, query, target, block, i,
                               i ? edge(blocks[i - 1], block) : "start");
                continue;
            }
            const char* relation = previous < 0 ? "start" : edge(blocks[previous], block);
            const bool boundary = relation[0] != 'c';
            if (boundary)
                ++fragment;
            if (boundary || endpoint::split(block.q - current->xe, block.t - current->ye)) {
                auto& parts = groups[{block.target, block.reverse}];
                parts.push_back({block.q, block.t, 0, 0, 0, fragment, kept.size(), kept.size()});
                current = &parts.back();
            }
            current->xe = block.q + block.length;
            current->ye = block.t + block.length;
            current->bp += block.length;
            if (out.active) {
                kept.push_back(i);
                ++current->end;
                write_edge(out.edges, query, target, block, node, relation);
            }
            counts.bp += block.length;
            ++counts.rows;
            ++node;
            previous = i;
        }
    }
    std::vector<int> members;
    for (auto& group : groups) {
        auto& parts = group.second;
        for (auto path : endpoint::connect(parts, counts.bp - before_bp, query_length)) {
            ++counts.hist[path.bp];
            if (!out.active)
                continue;
            members.clear();
            for (int j = path.head; j >= 0; j = parts[j].next)
                members.insert(members.end(), kept.begin() + parts[j].begin,
                               kept.begin() + parts[j].end);
            out.chain(query, targets, blocks, members, path.bp);
        }
    }
    const int64_t weak_bp = counts.excluded_bp - before_weak;
    report.queries_with_weak += weak_bp > 0;
    if (out.active) {
        const char* policy = !enough_background ? "insufficient-background"
                             : broad            ? "broadly-supported"
                                                : "local-evidence";
        audit << query << '\t' << query_length << '\t' << tile_count << '\t' << query_tiles.size()
              << '\t' << required << '\t' << policy << '\t' << counts.bp - before_bp << '\t'
              << weak_bp << '\n';
    }
}

void print_report(const Counts& metrics, const Settings& settings, const Report& report) {
    std::ostringstream base;
    auto* buffer = std::cout.rdbuf(base.rdbuf());
    try {
        metrics.report();
    } catch (...) {
        std::cout.rdbuf(buffer);
        throw;
    }
    std::cout.rdbuf(buffer);
    int64_t cumulative = 0, n90 = 0;
    for (auto it = metrics.hist.rbegin(); it != metrics.hist.rend(); ++it) {
        cumulative += it->first * it->second;
        if (10 * cumulative >= 9 * metrics.bp) {
            n90 = it->first;
            break;
        }
    }
    const string line = base.str();
    std::cout << line.substr(0, line.rfind('}'))
              << ",\"chain_method\":\"endpoint-dp-v1\",\"n90\":" << n90 << ",\"filter_status\":\""
              << (report.has_background() ? "applied" : "insufficient-background")
              << "\",\"query_genome_bp\":" << report.query_genome_bp
              << ",\"queries_seen\":" << report.queries
              << ",\"queries_broadly_supported\":" << report.broad_queries
              << ",\"queries_with_weak_edges\":" << report.queries_with_weak
              << ",\"threshold_pct\":" << settings.threshold_pct
              << ",\"seed_bp\":" << settings.seed_bp << ",\"orphan_bp\":" << settings.orphan_bp
              << "}\n";
}
}  // namespace

int main(int argc, char** argv) try {
    if (argc < 4 || argc > 7) {
        throw std::runtime_error("Usage: coherence INPUT QUERY.sizes OUTPUT|--survey "
                                 "[THRESHOLD_PCT [SEED_BP [ORPHAN_BP]]]");
    }
    const fs::path input(argv[1]), output(argv[3]);
    const bool writing = string(argv[3]) != "--survey";
    const Settings settings{argc >= 5 ? percentage(argv[4]) : 5.0,
                            argc >= 6 ? integer(argv[5]) : 512,
                            argc >= 7 ? integer(argv[6]) : 1024};
    Report report;
    const Sizes sizes = load_sizes(argv[2], report);
    std::ifstream edges(input / "primary-edges.tsv");
    string line;
    if (!std::getline(edges, line) || line != header)
        throw std::runtime_error("Invalid native edge header");
    if (writing && !fs::create_directory(output))
        throw std::runtime_error("Staging directory already exists");
    Output out(input, output, writing);
    std::ofstream weak, audit;
    if (writing) {
        weak.exceptions(std::ios::failbit | std::ios::badbit);
        audit.exceptions(std::ios::failbit | std::ios::badbit);
        weak.open(output / "weak-edges.tsv");
        audit.open(output / "coherence.tsv");
        weak << header << '\n';
        audit << "reference\tlength_bp\tgrid_count\tseed_query_grids\trequired_"
                 "grids\tpolicy\tretained_bp\tweak_bp\n";
    }
    Counts counts;
    std::vector<Block> blocks;
    std::vector<string> targets;
    std::map<string, int, std::less<>> ids;
    std::set<string> queries;
    string query;
    int length = 0;
    while (std::getline(edges, line)) {
        const auto fields = columns(line);
        if (fields[0] != query) {
            if (!blocks.empty())
                filter_query(query, length, targets, blocks, settings, counts, report, out, weak,
                             audit);
            blocks.clear();
            query = fields[0];
            const auto size = sizes.find(query);
            if (query.empty() || size == sizes.end() || !queries.insert(query).second) {
                throw std::runtime_error("Unknown or unsorted query group in primary edges");
            }
            length = size->second;
        }
        if (query.empty() || fields[3].empty())
            throw std::runtime_error("Missing query or target name");
        auto target = ids.find(fields[3]);
        if (target == ids.end()) {
            targets.emplace_back(fields[3]);
            target = ids.emplace(targets.back(), static_cast<int>(targets.size() - 1)).first;
        }
        const int qs = integer(fields[1]), qe = integer(fields[2]);
        const int ts = integer(fields[5]), te = integer(fields[6]);
        if (qs >= qe || qe > length || te - ts != qe - qs ||
            (fields[4] != "+" && fields[4] != "-")) {
            throw std::runtime_error("Invalid paired block");
        }
        if ((!blocks.empty() && blocks.back().q + blocks.back().length > qs) ||
            blocks.size() >= std::numeric_limits<int>::max()) {
            throw std::runtime_error("Overlapping, unsorted or oversized query batch");
        }
        blocks.push_back({qs, ts, qe - qs, target->second, fields[4] == "-"});
    }
    if (edges.bad())
        throw std::runtime_error("Edge read failed");
    if (!blocks.empty())
        filter_query(query, length, targets, blocks, settings, counts, report, out, weak, audit);
    out.finish();
    if (writing) {
        weak.close();
        audit.close();
    }
    print_report(counts, settings, report);
    return 0;
} catch (const std::exception& error) {
    std::cerr << "coherence: " << error.what() << '\n';
    return 1;
}
