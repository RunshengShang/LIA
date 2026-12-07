#pragma once
#include <chrono>
#include <iomanip>
#include <unordered_set>

// Align each record of the first assembly to every record of the second.
// Ordinal filenames keep FASTA identifiers out of filesystem paths.
namespace assembly_batch {
namespace fs = std::filesystem;
namespace chr = standalone::chromosome;
using Clock = std::chrono::steady_clock;

template <class Visitor>
void read_records(const fs::path& path, Visitor visit, std::streamoff offset = 0,
                  std::streamoff bytes = 0) {
    std::ifstream in(path, std::ios::binary);
    if (!in)
        throw std::runtime_error("Cannot open " + path.string());
    std::unordered_set<std::string> identifiers;
    std::string name, dna, line;
    bool first = offset == 0;
    if (bytes) {
        in.seekg(offset);
        dna.reserve(bytes);
    }
    auto finish = [&](bool another) {
        if (name.empty())
            return;
        if (dna.empty())
            throw std::runtime_error("Empty FASTA record: " + name);
        visit(name, std::move(dna), another);
        dna.clear();
    };
    while (std::getline(in, line)) {
        if (first && line.compare(0, 3, "\xef\xbb\xbf") == 0)
            line.erase(0, 3);
        first = false;
        if (!line.empty() && line.front() == '>') {
            if (bytes && !name.empty()) {
                finish(false);
                return;
            }
            finish(true);
            std::istringstream header(line.substr(1));
            if (!(header >> name) || !identifiers.insert(name).second)
                throw std::runtime_error("Empty or duplicate FASTA identifier in " + path.string());
        } else {
            size_t a = 0, b = line.size();
            while (a < b && whitespace(line[a]))
                ++a;
            while (b > a && whitespace(line[b - 1]))
                --b;
            if (a == b)
                continue;
            if (name.empty())
                throw std::runtime_error("Missing FASTA header in " + path.string());

            size_t i = a;
#if defined(__SSE2__)
            for (; i + 16 <= b; i += 16) {
                auto v = _mm_loadu_si128(reinterpret_cast<const __m128i*>(line.data() + i));
                if (_mm_movemask_epi8(v))
                    throw std::runtime_error("Native FASTA sequence must be ASCII");
            }
#endif
            for (; i < b; ++i)
                if (static_cast<unsigned char>(line[i]) >= 128)
                    throw std::runtime_error("Native FASTA sequence must be ASCII");
            dna.append(line, a, b - a);
        }
    }
    if (in.bad())
        throw std::runtime_error("Error reading " + path.string());
    finish(false);
    if (identifiers.empty())
        throw std::runtime_error("Empty assembly: " + path.string());
}

struct Axis {
    std::string name, dna, seed, seed_reverse, reverse;
    standalone::PackedMask packed;
    size_t input_size;
    bool softmasked;
    bool checked_score_axis = false;
    std::string scored_reverse;
    void prepare_score_axis() {
        if (checked_score_axis)
            return;
        checked_score_axis = true;
        auto i = dna.find('X');
        if (i == std::string::npos)
            return;
        scored_reverse = reverse;
        for (; i != std::string::npos; i = dna.find('X', i + 1))
            scored_reverse[dna.size() - 1 - i] = 'X';
    }
    std::optional<chr::SeedRuns> runs, reverse_runs;
    chr::TargetSamples target_samples;
    Axis(std::string id, std::string sequence)
        : name(std::move(id)), dna(std::move(sequence)), input_size(dna.size()),
          softmasked(standalone::SeedMasks::contains_softmask(dna)) {
        if (std::getenv("LIA_REFERENCE_SCAN"))
            standalone::SeedMasks::prepare_axis(dna, seed, seed_reverse, false);
        else
            packed.prepare(dna);
        if (dna.capacity() - dna.size() > dna.size() / 4)
            dna.shrink_to_fit();
        if (dna.empty() || dna.size() > size_t(std::numeric_limits<int>::max()))
            throw std::runtime_error("Record outside supported alignment coordinate range: " +
                                     name);
    }
    void prepare_chromosome(bool clear_runs, bool need_reverse = true) {
        if (need_reverse && reverse.empty())
            reverse = competitive::revcomp(dna);
        if (clear_runs && !runs) {
            runs.emplace(std::string_view{});
            int start = 0, end = 0;
            auto flush = [&] {
                if (end - start >= 20)
                    runs->spans.emplace_back(start, end);
            };
            packed.spans(0, packed.length, true, [&](int a, int b) {
                if (a != end) {
                    flush();
                    start = a;
                }
                end = b;
            });
            flush();
            reverse_runs.emplace(runs->reflected(int(dna.size())));
        }
    }
};

struct QueryIndex {
    std::optional<chr::CoarseBuckets> nucleotide;
    std::optional<chr::QueryPeptides> peptide;
};

inline void align_one(Axis& q, Axis& t, QueryIndex& index, std::ostream& output, bool more_queries,
                      bool last_target, unsigned threads = 1) {
    const bool masked = std::min(q.input_size, t.input_size) > 2000000 ||
                        std::max(q.input_size, t.input_size) > 4000000 || q.softmasked ||
                        t.softmasked;
    if (lia_compact::active || lia_compact::direct || lia_compact::biological_json) {
        if (lia_compact::direct && lia_compact::short_general_names) {
            auto names = lia_sequence_ids::pair(lia_compact::pair_name.filename().string());
            lia_compact::query_name = std::move(names.first);
            lia_compact::target_name = std::move(names.second);
        } else {
            lia_compact::query_name = q.name;
            lia_compact::target_name = t.name;
        }
    }
    if (lia_compact::direct) {
        if (t.reverse.empty())
            t.reverse = competitive::revcomp(t.dna);
        t.prepare_score_axis();
        lia_compact::q_bases = q.dna;
        lia_compact::t_bases = t.dna;
        lia_compact::reverse_target = t.scored_reverse.empty() ? t.reverse : t.scored_reverse;
    }
    Json writer(output);
    standalone::Value timing;
    if (masked) {
        bool clear = !std::getenv("LIA_REFERENCE_SCAN");
        const bool lazy_qrc = clear && &q != &t;
        q.prepare_chromosome(clear, !lazy_qrc);
        t.prepare_chromosome(clear);
        std::optional<chr::RunViews> runs;
        if (clear)
            runs.emplace(chr::RunViews{&*q.runs, &*q.reverse_runs, &*t.runs, &*t.reverse_runs});
        chr::BatchPair batch{q.reverse,
                             t.reverse,
                             runs ? &*runs : nullptr,
                             index.nucleotide,
                             index.peptide,
                             (more_queries || t.target_samples[0]) ? &t.target_samples : nullptr,
                             last_target};
        batch.lazy_qrc = lazy_qrc;
        standalone::SeedViews masks(clear ? q.dna : q.seed, clear ? t.dna : t.seed,
                                    clear ? t.reverse : t.seed_reverse,
                                    clear ? q.reverse : q.seed_reverse);
        if (clear) {
            masks.packed_q = &q.packed;
            masks.packed_t = &t.packed;
        }
        frontends(writer, q.dna, t.dna, threads, true, false, timing, false, false, masks, &batch);
    } else {
        standalone::SeedMasks empty;
        lia_parallel::Lease lease(threads - 1);
        frontends(writer, q.dna, t.dna, lease.extra + 1, true, false, timing, false, false, empty);
    }
    if (!lia_compact::direct && (!lia_compact::active || !lia_compact::active->block_mode))
        output << '\n';
}

#include <engine/batch_queue.hpp>
inline int run(int argc, char** argv) {
    fs::path query, target, dest;
    std::string search_mode, rescue_mode;
    unsigned pair_limit = 0;
    lia_compact::enabled = true;
    lia_compact::general_mode = lia_compact::GeneralMode::plain;
    unsigned threads = 1;
    for (int i = 2; i < argc; i += 2) {
        if (i + 1 == argc)
            throw std::invalid_argument("Missing batch option value");
        std::string key = argv[i], value = argv[i + 1];
        if (key == "--search-mode") {
            if (!search_mode.empty() || value.empty())
                throw std::invalid_argument("Empty or repeated --search-mode");
            search_mode = value;
        } else if (key == "--rescue-mode") {
            if (!rescue_mode.empty() || value.empty())
                throw std::invalid_argument("Empty or repeated --rescue-mode");
            rescue_mode = value;
        } else if (key == "--query")
            query = value;
        else if (key == "--target")
            target = value;
        else if (key == "--output")
            dest = value;
        else if (key == "--output-format") {
            using G = lia_compact::GeneralMode;
            lia_compact::paf_rows = value == "paf" || value == "paf-gzip";
            if (lia_compact::paf_rows)
                value = value == "paf" ? "general" : "general-gzip";
            lia_compact::short_general_names =
                value == "general-short" || value == "general-short-gzip";
            if (lia_compact::short_general_names)
                value = value == "general-short" ? "general" : "general-gzip";

            if (value == "general")
                lia_compact::general_mode = G::plain;
            else if (value == "general-gzip")
                lia_compact::general_mode = G::gzip;
            else if (value == "general-zstd")
                lia_compact::general_mode = G::zstd;
            else if (value == "general-xz")
                lia_compact::general_mode = G::xz;
            else if (value == "json" || value == "compact")
                lia_compact::general_mode = G::off;
            else
                throw std::invalid_argument("Unknown alignment output format");
            lia_compact::enabled = value != "json";
            lia_compact::biological_json = value == "json";
        } else if (key == "--concurrent-pairs") {
            auto n = integer(value);
            if (n < 1 || n > 64)
                throw std::invalid_argument("concurrent pairs must be 1..64");
            pair_limit = unsigned(n);
        } else if (key == "--compression-level") {
            auto n = integer(value);
            if (n < 1 || n > 19)
                throw std::invalid_argument("compression level must be 1..19");
            lia_compact::compression_level = int(n);
        } else if (key == "--threads") {
            auto n = integer(value);
            if (n < 1 || n > 64)
                throw std::invalid_argument("threads must be 1..64");
            threads = unsigned(n);
        } else
            throw std::invalid_argument("Unknown batch option: " + key);
    }
    if (pair_limit > threads)
        throw std::invalid_argument("concurrent pairs cannot exceed thread count");
    if (lia_compact::compression_level) {
        using G = lia_compact::GeneralMode;
        if ((lia_compact::general_mode != G::gzip && lia_compact::general_mode != G::xz &&
             lia_compact::general_mode != G::zstd) ||
            (lia_compact::general_mode != G::zstd && lia_compact::compression_level > 9))
            throw std::invalid_argument(
                "Compression level requires gzip/xz (1..9) or zstd (1..19)");
    }
    native_alignment::configure(search_mode, rescue_mode);
    if (query.empty() || target.empty() || dest.empty())
        throw std::invalid_argument(
            "align-batch requires --query FASTA --target FASTA --output NEW_DIRECTORY");
    if (fs::exists(dest))
        throw std::runtime_error("Output already exists: " + dest.string());
    if (dest.has_parent_path())
        fs::create_directories(dest.parent_path());
    fs::path stage = dest;
    stage += ".partial";
    if (!fs::create_directory(stage))
        throw std::runtime_error("Batch staging directory exists: " + stage.string());
    try {
        if (threads > 1) {
            parallel_batch(query, target, stage, threads, pair_limit);
            fs::rename(stage, dest);
            return 0;
        }
        auto start = Clock::now();
        std::ofstream manifest(stage / "pairs.tsv");
        manifest.exceptions(std::ios::failbit | std::ios::badbit);
        manifest << ((lia_compact::enabled || lia_compact::biological_json)
                         ? "query\ttarget\toutput\n"
                         : "query\ttarget\toutput\tpair_seconds\n")
                 << std::setprecision(12);
        std::vector<Axis> targets;
        read_records(target, [&](const std::string& name, std::string sequence, bool) {
            targets.emplace_back(name, std::move(sequence));
        });
        size_t nq = 0;
        read_records(query, [&](const std::string& name, std::string sequence, bool more_queries) {
            Axis q(name, std::move(sequence));
            ++nq;
            QueryIndex index;
            for (size_t i = 0; i < targets.size(); ++i) {
                auto tick = Clock::now();
                auto file =
                    "q" + std::to_string(nq) + "_t" + std::to_string(i + 1) + lia_compact::suffix();
                lia_compact::PairFile out(stage / file);
                align_one(q, targets[i], index, out.output(), more_queries,
                          i + 1 == targets.size());
                out.close();
                if (lia_compact::enabled || lia_compact::biological_json)
                    manifest << name << '\t' << targets[i].name << '\t' << file << '\n';
                else
                    manifest << name << '\t' << targets[i].name << '\t' << file << '\t'
                             << std::chrono::duration<double>(Clock::now() - tick).count() << '\n';
            }
            manifest.flush();
        });
        manifest.close();
        if (!lia_compact::enabled && !lia_compact::biological_json) {
            std::ofstream summary(stage / "batch.json");
            summary.exceptions(std::ios::failbit | std::ios::badbit);
            summary << "{\"threads\":1,\"query_records\":" << nq
                    << ",\"target_records\":" << targets.size()
                    << ",\"pairs\":" << nq * targets.size()
                    << ",\"total_seconds\":" << std::setprecision(12)
                    << std::chrono::duration<double>(Clock::now() - start).count() << "}\n";
            summary.close();
        }
        fs::rename(stage, dest);
    } catch (...) {
        std::cerr << "Incomplete batch retained at " << stage << '\n';
        throw;
    }
    return 0;
}
}  // namespace assembly_batch
