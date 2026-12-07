#include "backbone.hpp"
#include <array>
#include <charconv>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <string_view>

namespace fs = std::filesystem;
using continuity::Block;
using std::int64_t;
using std::string;

const string header =
    "reference\tstart\tend\ttarget\tstrand\toriented_start\toriented_end\tnode\tprevious\tedge";
int integer(std::string_view s) {
    int value;
    auto r = std::from_chars(s.data(), s.data() + s.size(), value);
    if (r.ec != std::errc{} || r.ptr != s.data() + s.size() || value < 0)
        throw std::runtime_error("Invalid nonnegative integer");
    return value;
}
std::array<std::string_view, 10> columns(const string& s) {
    std::array<std::string_view, 10> f;
    std::string_view rest(s);
    for (int i = 0; i < 9; ++i) {
        auto split = rest.find('\t');
        if (split == rest.npos)
            throw std::runtime_error("Missing edge column");
        f[i] = rest.substr(0, split);
        rest.remove_prefix(split + 1);
    }
    f[9] = rest;
    return f;
}
const char* edge(const Block& a, const Block& b) {
    if (a.target != b.target)
        return "intersequence";
    if (a.reverse != b.reverse)
        return "inversion";
    if (a.t + a.length > b.t || a.q + a.length > b.q)
        return "overlap_or_rearrangement";
    return "collinear";
}
struct Counts {
    int64_t bp = 0, rows = 0, excluded = 0, excluded_bp = 0, path_bp = 0;
    std::map<int64_t, int> hist;
    void report() const {
        int64_t chains = 0, n50 = 0, long_chains = 0, long_bp = 0, kb = 0, summed = 0;
        for (auto it = hist.rbegin(); it != hist.rend(); ++it) {
            auto [length, count] = *it;
            chains += count;
            summed += length * count;
            if (2 * summed >= bp && !n50)
                n50 = length;
            if (length >= 1000)
                kb += count;
            if (length >= 10000) {
                long_chains += count;
                long_bp += length * count;
            }
        }
        std::cout << "{\"retained_bp\":" << bp << ",\"blocks\":" << rows
                  << ",\"removed_bp\":" << excluded_bp << ",\"removed_blocks\":" << excluded
                  << ",\"backbone_bp\":" << path_bp << ",\"chains\":" << chains
                  << ",\"n50\":" << n50
                  << ",\"max_bp\":" << (hist.empty() ? 0 : hist.rbegin()->first)
                  << ",\"at_least_1kb\":" << kb << ",\"at_least_10kb\":" << long_chains
                  << ",\"bp_in_10kb\":" << long_bp << "}\n";
    }
};
struct Output {
    std::ifstream maf;
    std::ofstream edges, aligned, paths, chains;
    std::map<string, int> qsize, tsize;
    int chain_id = 0;
    bool active;
    Output(const fs::path& source, const fs::path& dest, bool writing) : active(writing) {
        if (!active)
            return;
        // A caller owns a fresh staging directory and publishes it after all checks.
        maf.open(source / "primary.maf");
        edges.open(dest / "primary-edges.tsv", std::ios::binary);
        aligned.open(dest / "primary.maf", std::ios::binary);
        paths.open(dest / "supported-paths.tsv", std::ios::binary);
        chains.open(dest / "primary.chain", std::ios::binary);
        for (auto* out : {&edges, &aligned, &paths, &chains})
            out->exceptions(std::ios::badbit | std::ios::failbit);
        string line, blank;
        if (!std::getline(maf, line) || line != "##maf version=1" || !std::getline(maf, blank) ||
            !blank.empty())
            throw std::runtime_error("Expected a native one-to-one MAF header");
        aligned << line << "\n\n";
        edges << header << '\n';
        paths << "reference\tstart\tend\ttarget\tstrand\toriented_start\toriented_end\tpaired_"
                 "bp\tblocks\n";
    }
    void maf_row(const string& query, const string& target, const Block& b, bool keep) {
        string a, q, t, blank;
        if (!std::getline(maf, a) || a != "a" || !std::getline(maf, q) || !std::getline(maf, t) ||
            !std::getline(maf, blank) || !blank.empty())
            throw std::runtime_error("Truncated native MAF");
        auto check = [&](const string& row, const string& name, int start, char sign,
                         std::map<string, int>& sizes) {
            string prefix = "s " + name + " " + std::to_string(start) + " " +
                            std::to_string(b.length) + " " + sign + " ";
            if (row.compare(0, prefix.size(), prefix))
                throw std::runtime_error("MAF/edge disagreement");
            if (!sizes.count(name)) {
                auto end = row.find(' ', prefix.size());
                if (end == string::npos)
                    throw std::runtime_error("Missing MAF source length");
                sizes[name] =
                    integer(std::string_view(row).substr(prefix.size(), end - prefix.size()));
            }
        };
        check(q, query, b.q, '+', qsize);
        check(t, target, b.t, b.reverse ? '-' : '+', tsize);
        if (keep)
            aligned << a << '\n' << q << '\n' << t << "\n\n";
    }
    void chain(const string& query, const std::vector<string>& targets, const std::vector<Block>& v,
               const std::vector<int>& ids, int64_t paired) {
        if (ids.empty())
            return;
        const auto& first = v[ids.front()];
        const auto& last = v[ids.back()];
        const auto& target = targets[first.target];
        chains << "chain " << paired << ' ' << query << ' ' << qsize.at(query) << " + " << first.q
               << ' ' << last.q + last.length << ' ' << target << ' ' << tsize.at(target) << ' '
               << (first.reverse ? '-' : '+') << ' ' << first.t << ' ' << last.t + last.length
               << ' ' << ++chain_id << '\n';
        for (size_t i = 1; i < ids.size(); ++i) {
            const auto& a = v[ids[i - 1]];
            const auto& b = v[ids[i]];
            chains << a.length << '\t' << b.q - a.q - a.length << '\t' << b.t - a.t - a.length
                   << '\n';
        }
        chains << last.length << "\n\n";
    }
    void finish() {
        if (!active)
            return;
        if (maf.peek() != std::ifstream::traits_type::eof() || maf.bad())
            throw std::runtime_error("Trailing or unreadable MAF data");
        edges.close();
        aligned.close();
        paths.close();
        chains.close();
    }
};

#include "selector.hpp"

void process(const string& query, const std::vector<string>& targets, const std::vector<Block>& v,
             const continuity::Settings& cfg, Counts& stats, Output& out, bool sparse) {
    auto selected = continuity::choose(v, cfg);
    if (sparse)
        refine_selection(v, selected, cfg.orphan_bp);
    int previous = -1, node = 0, path_begin = -1, path_end = -1, path_blocks = 0;
    int64_t length = 0, path_bp = 0;
    std::vector<int> chain_rows;
    auto close_path = [&] {
        if (path_begin < 0)
            return;
        const auto& a = v[path_begin];
        const auto& b = v[path_end];
        out.paths << query << '\t' << a.q << '\t' << b.q + b.length << '\t' << targets[a.target]
                  << '\t' << (a.reverse ? '-' : '+') << '\t' << a.t << '\t' << b.t + b.length
                  << '\t' << path_bp << '\t' << path_blocks << '\n';
        path_begin = -1;
        path_blocks = 0;
        path_bp = 0;
    };
    for (int i = 0; i < int(v.size()); ++i) {
        const auto& b = v[i];
        const int id = selected.path[i];
        if (out.active)
            out.maf_row(query, targets[b.target], b, id >= 0);
        if (id < 0) {
            ++stats.excluded;
            stats.excluded_bp += b.length;
            continue;
        }
        const char* link = previous < 0 ? "start" : edge(v[previous], b);
        if (link[0] != 'c' && length) {
            ++stats.hist[length];
            if (out.active)
                out.chain(query, targets, v, chain_rows, length);
            chain_rows.clear();
            length = 0;
        }
        if (out.active)
            chain_rows.push_back(i);
        length += b.length;
        stats.bp += b.length;
        ++stats.rows;
        if (id > 0)
            stats.path_bp += b.length;
        if (out.active) {
            if (path_begin >= 0 && selected.path[path_begin] != id)
                close_path();
            if (id > 0) {
                if (path_begin < 0)
                    path_begin = i;
                path_end = i;
                path_bp += b.length;
                ++path_blocks;
            }
            out.edges << query << '\t' << b.q << '\t' << b.q + b.length << '\t' << targets[b.target]
                      << '\t' << (b.reverse ? '-' : '+') << '\t' << b.t << '\t' << b.t + b.length
                      << '\t' << node + 1 << '\t' << node << '\t' << link << '\n';
        }
        previous = i;
        ++node;
    }
    if (length) {
        ++stats.hist[length];
        if (out.active)
            out.chain(query, targets, v, chain_rows, length);
    }
    if (out.active)
        close_path();
}

int main(int argc, char** argv) try {
    if (argc < 7 || argc > 10)
        throw std::runtime_error("Usage: project INPUT_DIR STAGING_DIR|--survey OPENING SKIP_COST "
                                 "MAX_GAP LOOKBACK [ORPHAN_BP [SECONDARY_OPEN [SECONDARY_SKIP]]]");
    fs::path input(argv[1]);
    bool writing = string(argv[2]) != "--survey";
    continuity::Settings cfg{integer(argv[3]), integer(argv[4]), integer(argv[5]),
                             integer(argv[6])};
    if (argc >= 8)
        cfg.orphan_bp = integer(argv[7]);
    if (argc >= 9)
        cfg.secondary_open = integer(argv[8]);
    if (argc == 10)
        cfg.secondary_skip = integer(argv[9]);
    if (!cfg.opening || !cfg.skip_cost || !cfg.lookback)
        throw std::runtime_error("Opening, skip cost and lookback must be positive");
    if (writing && !fs::create_directory(argv[2]))
        throw std::runtime_error("Staging directory already exists");
    Output out(input, argv[2], writing);
    std::ifstream support(input / "support.u8", std::ios::binary);
    if (!support)
        throw std::runtime_error("Missing per-block raw locus support");
    std::ifstream routing(input / "weight-rule.tsv");
    string route;
    std::getline(routing, route);
    const bool sparse = route == "sparse-gap";
    std::ifstream edges(input / "primary-edges.tsv");
    string line, current;
    Counts stats;
    if (!std::getline(edges, line) || line != header)
        throw std::runtime_error("Invalid native edge header");
    std::vector<Block> blocks;
    std::vector<string> names;
    std::map<string, int, std::less<>> ids;
    std::map<string, bool> seen;
    while (std::getline(edges, line)) {
        auto f = columns(line);
        if (f[0] != current) {
            if (!current.empty())
                process(current, names, blocks, cfg, stats, out, sparse);
            blocks.clear();
            current = f[0];
            if (current.empty() || !seen.emplace(current, true).second)
                throw std::runtime_error("Unsorted reference groups");
        }
        auto id = ids.find(f[3]);
        if (id == ids.end()) {
            names.emplace_back(f[3]);
            id = ids.emplace(names.back(), int(names.size() - 1)).first;
        }
        const int q = integer(f[1]), t = integer(f[5]), len = integer(f[2]) - q;
        if (len <= 0 || integer(f[6]) - t != len || (f[4] != "+" && f[4] != "-"))
            throw std::runtime_error("Invalid paired block");
        const int cls = support.get();
        if (cls < 0 || cls > 2)
            throw std::runtime_error("Invalid raw locus support");
        blocks.push_back({q, t, len, id->second, f[4] == "-", cls});
    }
    if (support.peek() != std::char_traits<char>::eof() || support.bad())
        throw std::runtime_error("Trailing or unreadable locus support");
    if (edges.bad())
        throw std::runtime_error("Edge read failed");
    if (!blocks.empty())
        process(current, names, blocks, cfg, stats, out, sparse);
    out.finish();
    stats.report();
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
