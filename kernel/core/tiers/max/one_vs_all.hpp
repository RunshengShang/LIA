// Included after assembly_batch.hpp in the High and Max translation units.
// Each process inherits one prepared chromosome. QueryPeptides keeps references
// to the Axis, so neither object may move between construction and the join.
namespace one_vs_all {
using namespace assembly_batch;
struct PartnerRecord {
    size_t assembly, ordinal;
    Record record;
};
#include "prepare.hpp"
#include "reference_profile.hpp"
#include "lanes.hpp"
#include "dispatch_history.hpp"
inline std::string body(size_t q, size_t t) {
    return "q" + std::to_string(q + 1) + "_t" + std::to_string(t + 1) + ".general";
}
inline void chromosome(Axis& fixed, bool fixed_query, size_t ordinal,
                       const std::vector<fs::path>& paths,
                       const std::vector<PartnerRecord>& partners, const std::vector<size_t>& order,
                       const fs::path& stage, unsigned threads, bool partner_masked,
                       std::streamoff longest_partner_bytes, const ScaffoldBank& bank,
                       DispatchHistory& history, double reference_cost, ReferenceProfile& profile) {
    QueryIndex shared_index;
#ifdef _WIN32
    unsigned workers = 1;
#else
    unsigned workers = std::min<size_t>(threads, order.size());
#endif
    const bool clear = !std::getenv("LIA_REFERENCE_SCAN");
    if (!fixed_query) {
        fixed.reverse = competitive::revcomp(fixed.dna);
        fixed.prepare_score_axis();
    }
    // FASTA byte lengths conservatively bound the number of bases. The pair
    // still makes its original exact routing decision after normalization.
    bool chromosome_pair = fixed.softmasked || partner_masked || fixed.input_size > 4000000 ||
                           longest_partner_bytes > 4000000 ||
                           (fixed.input_size > 2000000 && longest_partner_bytes > 2000000);
    if (clear && chromosome_pair) {
        fixed.prepare_chromosome(true, !fixed_query);
        ns_make_tables(1);
        if (fixed_query) {
            unsigned bits = 12;
            while (bits < 24 && (1u << bits) < fixed.dna.size() / 4)
                ++bits;
            chr::RunViews runs{&*fixed.runs, &*fixed.reverse_runs, nullptr, nullptr};
            standalone::SeedViews masks(fixed.dna, fixed.dna, fixed.dna, fixed.reverse);
            shared_index.nucleotide.emplace(fixed.dna, bits, &*fixed.runs);
            shared_index.peptide.emplace(fixed.dna, fixed.reverse, masks, &runs, true);
        } else {
            if (order.size() >= 16)
                lia_parallel::strands(threads, [&](bool rev) {
                    auto& spans = rev ? *fixed.reverse_runs : *fixed.runs;
                    spans.prepare_postings(rev ? fixed.reverse : fixed.dna, &bank.seed_demand);
                });
            bool routed =
                !fixed.runs->word_offsets.empty() && !fixed.reverse_runs->word_offsets.empty();
            if (!routed && bank.filter && bank.all)
                filtered_target(fixed, bank, threads);
            if (routed || !bank.all || !bank.filter || !chr::scaffold_streams[0].dna ||
                !chr::scaffold_streams[1].dna)
                lia_parallel::strands(threads, [&](bool rev) {
                    auto& words = fixed.target_samples[rev].emplace();
                    auto codons = chr::TargetCodons(rev ? fixed.reverse : fixed.dna,
                                                    rev ? *fixed.reverse_runs : *fixed.runs);
                    // Count first to avoid vector growth and its transient peak.
                    size_t n = 0;
                    codons.sample([&](uint32_t h, int) {
                        n += !bank.seed_demand.complete || bank.seed_demand.has(h);
                    });
                    words.reserve(n);
                    codons.sample([&](uint32_t h, int y) {
                        if (!bank.seed_demand.complete || bank.seed_demand.has(h))
                            words.push_back({h, uint32_t(y)});
                    });
                    if (order.size() >= 16)
                        fixed.target_samples.directory[rev].prepare(words);
                });
            if (!routed && bank.filter && !bank.all)
                filtered_target(fixed, bank, threads);
        }
    }
    struct Queue {
        std::atomic<size_t> next{0};
        std::atomic<bool> failed{false};
    };
#ifdef _WIN32
    Queue queue;
#else
    void* mem =
        mmap(nullptr, sizeof(Queue), PROT_READ | PROT_WRITE, MAP_SHARED | MAP_ANONYMOUS, -1, 0);
    if (mem == MAP_FAILED)
        throw std::runtime_error("Cannot allocate shared job cursor");
    struct Release {
        void* p;
        ~Release() {
            munmap(p, sizeof(Queue));
        }
    } release{mem};
    auto& queue = *new (mem) Queue;
#endif
    pair_budget->free.fetch_add(int(threads - workers));
    auto worker = [&] {
        struct Reset {
            ~Reset() {
                lia_parallel::spare = nullptr;
            }
        } reset;
        lia_parallel::spare = &pair_budget->free;
        try {
            while (!queue.failed) {
                size_t pos = queue.next.fetch_add(1);
                if (pos >= order.size())
                    break;
                auto began = std::chrono::steady_clock::now();
                const auto& p = partners[order[pos]];
                std::optional<Axis> local;
                Axis* axis = bank.axes.empty() ? nullptr : bank.axes[order[pos]].get();
                if (!axis) {
                    local.emplace(read_axis(paths[p.assembly], p.record));
                    axis = &*local;
                }
                Axis& variable = *axis;
                chr::active_group = bank.groups.empty() ? 0 : bank.groups[order[pos]];
                chr::use_scaffold_stream = bank.filter && bank.eligible[order[pos]];
                auto file =
                    body(fixed_query ? ordinal : p.ordinal, fixed_query ? p.ordinal : ordinal);
                lia_compact::PairFile out(stage / std::to_string(p.assembly + 1) / file);
                QueryIndex private_index;
                align_one(fixed_query ? fixed : variable, fixed_query ? variable : fixed,
                          fixed_query ? shared_index : private_index, out.output(), false,
                          !fixed_query, pair_budget->total);
                out.close();
                auto elapsed = std::chrono::steady_clock::now() - began;
                history.observe(order[pos], reference_cost, elapsed);
                profile.observe(order[pos], elapsed);
            }
        } catch (...) {
            queue.failed = true;
            throw;
        }
        ++pair_budget->free;
    };
#ifdef _WIN32
    worker();
#else
    std::vector<pid_t> children;
    children.reserve(workers - 1);
    for (unsigned k = 1; k < workers; ++k) {
        auto pid = fork();
        if (pid < 0) {
            queue.failed = true;
            break;
        }
        if (pid == 0) {
            try {
                worker();
                _exit(0);
            } catch (const std::exception& e) {
                std::cerr << e.what() << '\n';
                _exit(1);
            }
        }
        children.push_back(pid);
    }
    std::exception_ptr error;
    try {
        worker();
    } catch (...) {
        error = std::current_exception();
    }
    for (auto pid : children) {
        int status = 0;
        pid_t got;
        do {
            got = waitpid(pid, &status, 0);
        } while (got < 0 && errno == EINTR);
        if (got != pid || !WIFEXITED(status) || WEXITSTATUS(status))
            queue.failed = true;
    }
    if (error)
        std::rethrow_exception(error);
    if (queue.failed)
        throw std::runtime_error("1vsall worker failed");
#endif
}
inline int run(int argc, char** argv) {
    if (argc < 7)
        throw std::invalid_argument(
            "1vsall query|target FIXED.fa THREADS NEW_DIRECTORY PARTNER1.fa PARTNER2.fa [...]");
    std::string side = argv[2];
    if (side != "query" && side != "target")
        throw std::invalid_argument("Expected query or target");
    bool fixed_query = side == "query";
    auto threads = integer(argv[4]);
    if (threads < 1 || threads > 64)
        throw std::invalid_argument("threads must be 1..64");
    native_alignment::configure("full", "band");
    lia_compact::enabled = true;
    lia_compact::general_mode = lia_compact::GeneralMode::plain;
    const auto fixed = roster(argv[3]);
    fs::path dest = argv[5], stage = dest;
    stage += ".partial";
    if (fs::exists(dest))
        throw std::runtime_error("1vsall output already exists");
    if (dest.has_parent_path())
        fs::create_directories(dest.parent_path());
    if (!fs::create_directory(stage))
        throw std::runtime_error("1vsall staging directory already exists");
    std::vector<fs::path> paths;
    std::vector<PartnerRecord> partners;
    bool partner_masked = false;
    std::streamoff longest_partner_bytes = 0;
    for (int i = 6; i < argc; ++i) {
        auto records = roster(argv[i], &partner_masked);
        size_t assembly = paths.size();
        paths.emplace_back(argv[i]);
        auto dir = stage / std::to_string(assembly + 1);
        fs::create_directory(dir);
        std::ofstream manifest(dir / "pairs.tsv");
        manifest.exceptions(std::ios::failbit | std::ios::badbit);
        manifest << "query\ttarget\toutput\n";
        const auto& qs = fixed_query ? fixed : records;
        const auto& ts = fixed_query ? records : fixed;
        for (size_t q = 0; q < qs.size(); ++q)
            for (size_t t = 0; t < ts.size(); ++t)
                manifest << qs[q].name << '\t' << ts[t].name << '\t' << body(q, t) << '\n';
        manifest.close();
        for (size_t j = 0; j < records.size(); ++j) {
            longest_partner_bytes = std::max(longest_partner_bytes, records[j].bytes);
            partners.push_back({assembly, j, std::move(records[j])});
        }
    }
    std::vector<size_t> order(partners.size());
    std::iota(order.begin(), order.end(), size_t{0});
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        return partners[a].record.searchable() > partners[b].record.searchable();
    });
    ScaffoldBank bank(paths, partners, fixed_query);
    DispatchHistory history(partners.size(), (fixed.size() > 2 || std::getenv("LIA_HISTORY_IN")) &&
                                                 option("LIA_LEARN_ORDER", true));
    target_lanes(fixed, threads, [&](size_t i, unsigned lane_threads) {
        auto axis = read_axis(argv[3], fixed[i]);
        ReferenceProfile profile(fixed[i], i, partners);
        std::vector<size_t> learned;
        size_t observations = 0;
        bool historical = false;
        if (history.enabled()) {
            learned = order;
            observations = history.rank(learned, partners);
            historical = profile.rank(learned);
            if (historical)
                observations = partners.size();
        }
        if (const char* path = std::getenv("LIA_DISPATCH_STATS")) {
            std::ofstream log(fs::path(path) / ("reference-" + std::to_string(i) + ".tsv"));
            log.exceptions(std::ios::failbit | std::ios::badbit);
            log << "observed_partners\tchanged_positions\tfirst_partner\thistorical\n";
            size_t changed = 0;
            for (size_t j = 0; j < learned.size(); ++j)
                changed += learned[j] != order[j];
            log << observations << '\t' << changed << '\t'
                << (learned.empty() ? order : learned).front() << '\t' << historical << '\n';
        }
        chromosome(axis, fixed_query, i, paths, partners, learned.empty() ? order : learned, stage,
                   lane_threads, partner_masked, longest_partner_bytes, bank, history,
                   fixed[i].searchable(), profile);
        profile.save(partners);
        chr::use_scaffold_stream = false;
        chr::scaffold_streams = {};
        chr::group_streams = {};
    });
    fs::rename(stage, dest);
    return 0;
}
}  // namespace one_vs_all
