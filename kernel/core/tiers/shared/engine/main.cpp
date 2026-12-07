#ifdef _WIN32
#include <engine/windows_runtime.hpp>
#else
#include <fcntl.h>
#ifdef __aarch64__
#include <vendor/sse2neon.h>
#endif
#endif
#ifdef _WIN32
#include <process.h>
#else
#include <unistd.h>
#endif
#include <engine/firstpass_search.hpp>
#include <engine/rescue_mode.hpp>
#include <engine/alignment_cigar.hpp>
#include <engine/native_paf.hpp>
#include <engine/gapfill_budget.hpp>
#include <cstddef>
namespace lia_elastic {
template <class F> void chunks(std::size_t, unsigned, F);
}
#include <engine/exact_records.hpp>
#include <engine/short_sequence_ids.hpp>
#include <engine/observed_paths.hpp>
// Independent C++ complete alignment and intermediate-stage entry points.
// Stage output marks intermediate results with complete_alignment:false.
#include <engine/anchored_gaps.hpp>
#include <engine/copy_flanks.hpp>
#include <kernels/kernels.cpp>
#include <engine/index_fast.hpp>
#include <engine/geometry_fast.hpp>
#include <scoring/wavefront.hpp>
#include <scoring/novelty.hpp>
#include <engine/json.hpp>
#include <engine/compact_restore.hpp>
#include <engine/translated.hpp>
#include <engine/terminal.hpp>
#include <engine/evidence_json.hpp>
#include <atomic>
#include <fstream>
#include <filesystem>
#include <functional>
#include <iostream>
#include <memory>
#include <mutex>
#include <thread>

static bool whitespace(unsigned char c) {
    return c == ' ' || c == '\t' || c == '\r' || c == '\n' || c == '\v' || c == '\f';
}
static std::string fasta(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in)
        throw std::runtime_error("Cannot read FASTA: " + path);
    std::string line, sequence, record;
    unsigned records = 0;
    bool first = true;
    auto flush = [&]() {
        if (!sequence.empty()) {
            ++records;
            record = std::move(sequence);
            sequence.clear();
        }
    };
    while (std::getline(in, line)) {
        if (first && line.compare(0, 3, "\xef\xbb\xbf") == 0)
            line.erase(0, 3);
        first = false;
        if (!line.empty() && line[0] == '>') {
            flush();
            continue;
        }
        std::size_t a = 0, b = line.size();
        while (a < b && whitespace(line[a]))
            ++a;
        while (a < b && whitespace(line[b - 1]))
            --b;
        for (auto i = a; i < b; ++i)
            if (static_cast<unsigned char>(line[i]) >= 128)
                throw std::runtime_error("Native FASTA sequence must be ASCII");
        sequence.append(line, a, b - a);
    }
    if (in.bad())
        throw std::runtime_error("FASTA read failed: " + path);
    flush();
    if (records != 1)
        throw std::runtime_error("Exactly one FASTA record required per input");
    return record;
}
static std::string normalized(std::string_view text) {
    std::string out;
    for (char c : text)
        if (!whitespace(c))
            out += upper(c);
    return out;
}
static void jobs(const std::vector<std::function<void()>>& work, unsigned threads) {
    std::atomic<std::size_t> next{0};
    std::exception_ptr failure;
    std::mutex mutex;
    auto worker = [&]() {
        for (;;) {
            auto i = next.fetch_add(1);
            if (i >= work.size())
                return;
            try {
                work[i]();
            } catch (...) {
                std::lock_guard<std::mutex> lock(mutex);
                if (!failure)
                    failure = std::current_exception();
            }
        }
    };
    std::vector<std::thread> pool;
    try {
        for (unsigned i = 1; i < std::min<std::size_t>(threads, work.size()); ++i)
            pool.emplace_back(worker);
    } catch (...) {
        for (auto& thread : pool)
            thread.join();
        throw;
    }
    worker();
    for (auto& thread : pool)
        thread.join();
    if (failure)
        std::rethrow_exception(failure);
}
static void ranges(Json& j, const std::vector<DNASpan>& spans) {
    j.array();
    for (auto p : spans) {
        j.array();
        j.number(p.start);
        j.number(p.end);
        j.end();
    }
    j.end();
}
static void dna_json(Json& j, const DNAResult& dna) {
    j.object();
    j.key("anchors");
    j.array();
    for (auto a : dna.anchors) {
        j.object();
        j.number("query_pos", a.q);
        j.number("target_pos", a.t);
        j.string("strand", a.strand == 1 ? "+" : "-");
        j.key("weight");
        j.real(a.weight);
        j.number("key", a.key);
        j.number("span", a.span);
        j.end();
    }
    j.end();
    j.key("counters");
    j.object();
    j.number("seeds_discovered", dna.stats[0]);
    j.number("seeds_filtered", dna.stats[1]);
    j.number("candidate_hits", dna.stats[2]);
    j.end();
    j.key("evidence");
    j.object();
    j.number("repeat_key_count", dna.stats[3]);
    j.key("query_repeat_intervals");
    ranges(j, dna.repeats[0]);
    j.key("target_repeat_intervals");
    ranges(j, dna.repeats[1]);
    j.key("duplication_votes");
    j.array();
    for (std::size_t i = 0; i < dna.votes.size();) {
        auto key = dna.votes[i].key;
        j.array();
        j.number(key);
        j.array();
        do {
            auto v = dna.votes[i++];
            j.array();
            j.number(v.q);
            j.number(v.t);
            j.string(v.strand == 1 ? "+" : "-");
            j.end();
        } while (i < dna.votes.size() && dna.votes[i].key == key);
        j.end();
        j.end();
    }
    j.end();
    j.end();
    j.end();
}
static void seq_counts(Json& j, const u64* values) {
    j.object();
    int i = 0;
    for (auto key : {"translated_codons", "amino_acid_codons", "stop_codons", "ambiguous_codons",
                     "seed_occurrences"})
        j.number(key, values[i++]);
    j.end();
}
static void occurrence(Json& j, const Occ& p) {
    j.object();
    j.number("start", p.start);
    j.number("end", p.end);
    j.string("strand", p.strand ? "-" : "+");
    j.number("frame", p.frame);
    j.end();
}
static void exact_json(Json& j, const PairIndex& index, const ExactHits& result,
                       bool indexed_query) {
    j.object();
    j.string("schema_version", "translated-seed-prototype-1");
    j.number("genetic_code", 1);
    j.key("parameters");
    j.object();
    j.number("aa_k", 8);
    j.number("max_occurrences", 32);
    j.number("max_pairs_per_key", 128);
    j.number("max_hits", 50000);
    j.end();
    j.key("counters");
    j.object();
    j.string("indexed_axis", indexed_query ? "query" : "target");
    j.key("query");
    seq_counts(j, index.counts + (indexed_query ? 0 : 5));
    j.key("target");
    seq_counts(j, index.counts + (indexed_query ? 5 : 0));
    j.number("indexed_unique_keys", index.stats[3]);
    j.number("shared_unique_keys", index.rows.size());
    j.number("indexed_frequency_capped_keys", index.stats[4]);
    int i = 0;
    for (auto key :
         {"shared_frequency_filtered_keys", "candidate_pairs_before_filters",
          "pairs_excluded_by_frequency", "pair_capped_keys", "pairs_excluded_by_per_key_cap",
          "pairs_excluded_by_global_cap", "retained_hits"}) {
        j.number(key, result.counts[i++]);
    }
    j.end();
    j.string("interpretation",
             "Seed candidates only; not CDS recall, orthology, or nucleotide alignment.");
    j.key("hits");
    j.array();
    for (const auto& hit : result.hits) {
        const auto& q = indexed_query ? hit.own : hit.other;
        const auto& t = indexed_query ? hit.other : hit.own;
        j.object();
        j.key("query");
        occurrence(j, q);
        j.key("target");
        occurrence(j, t);
        j.string("relative_strand", q.strand == t.strand ? "+" : "-");
        auto key = hit.key;
        std::string amino(8, ' ');
        for (int k = 7; k >= 0; --k) {
            amino[k] = "ACDEFGHIKLMNPQRSTVWY"[key & 31];
            key >>= 5;
        }
        j.string("amino_acids", amino);
        j.number("query_frequency", indexed_query ? hit.own_count : hit.other_count);
        j.number("target_frequency", indexed_query ? hit.other_count : hit.own_count);
        j.string("evidence_type", "exact_translated_amino_acid_seed");
        j.boolean("nucleotide_identity_claimed", false);
        j.end();
    }
    j.end();
    j.end();
}
static void hit_json(Json& j, const Hit& h) {
    j.array();
    j.number(h.q);
    j.number(h.t);
    j.array();
    j.number(h.key >> 20);
    j.number(h.key & ((1 << 20) - 1));
    j.end();
    j.end();
}
static void proposal_json(Json& j, const Proposal& p, bool near) {
    j.object();
    j.key("group");
    j.array();
    j.string(p.a ? "-" : "+");
    j.string(p.b ? "-" : "+");
    j.number(p.qf);
    j.number(p.tf);
    j.number(p.diag);
    j.end();
    j.number("qs", p.qs);
    j.number("qe", p.qe);
    j.number("ts", p.ts);
    j.number("te", p.te);
    j.key("witnesses");
    j.array();
    hit_json(j, p.left);
    hit_json(j, p.right);
    j.end();
    if (near) {
        j.key("codon_waypoints");
        j.array();
        static const int shapes[2][4] = {{0, 1, 3, 6}, {0, 2, 4, 6}};
        for (auto h : {p.left, p.right})
            for (auto offset : shapes[h.key >> 20]) {
                j.array();
                j.number((h.q - p.qs) / 3 + offset);
                j.number((h.t - p.ts) / 3 + offset);
                j.end();
            }
        j.end();
    }
    j.end();
}
static void geometry_json(Json& j, const PairIndex& index, const Geometry& result, bool near) {
    j.object();
    j.key("counts");
    j.object();
    int i = 0;
    for (auto key : {"short_words", "long_words", "shared_words"})
        j.number(key, index.stats[i++]);
    i = 0;
    for (auto key : {"frequency_excluded_pairs", "hit_pairs", "hit_budget_excluded_pairs",
                     "geometry_checks", "unvisited_geometry_groups", "raw_corridors",
                     "duplicate_corridors", "corridor_cap_excluded"}) {
        j.number(key, result.counts[i++]);
    }
    j.end();
    j.key("proposals");
    j.array();
    for (auto p : result.proposals)
        proposal_json(j, p, near);
    j.end();
    j.end();
}
#include <engine/sensitive.hpp>
#include <engine/post_search.hpp>
#include <engine/fast_pipeline.hpp>
#include <alignment/collinear.hpp>
#include <engine/two_block_output.hpp>
#include <engine/sparse_copy_output.hpp>
#include <engine/full_pipeline.hpp>
static standalone::RelationPaths path_file(const std::string& name) {
    std::ifstream in(name);
    if (!in)
        throw std::runtime_error("Cannot read path table: " + name);
    standalone::RelationPaths out;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty())
            continue;
        std::istringstream row(line);
        standalone::RelationPath p;
        std::string strand;
        if (!(row >> p.qs >> p.qe >> p.ts >> p.te >> strand >> p.cigar >> p.id) ||
            (strand != "+" && strand != "-"))
            throw std::invalid_argument("Invalid path table row");
        p.reverse = strand == "-";
        out.push_back(std::move(p));
    }
    return out;
}
static standalone::Value graph_stage(const std::string& q, const std::string& t,
                                     const standalone::RelationPaths& paths) {
    auto order = standalone::rank_order(paths);
    auto graph = standalone::build_graph(q, t, paths, order);
    auto selected = standalone::select_representative(paths, order, graph);
    return standalone::Value::object({{"order", std::move(order.audit)},
                                      {"graph", std::move(graph.audit)},
                                      {"representative", std::move(selected.audit)}});
}
#include <engine/fasta_blocks.hpp>
#include <engine/seed_mask.hpp>
#include <engine/reciprocal_graph.hpp>
#include <numeric>
#include <engine/parallel_windows.hpp>
namespace lia_elastic {
// Grow the team at chunk boundaries as other pairs finish. Each chunk owns
// a disjoint range. Expensive memory-owning passes can pass a smaller limit.
template <class Run> void chunks(size_t count, unsigned threads, Run run) {
    if (count < 2 || threads < 2) {
        for (size_t i = 0; i < count; ++i)
            run(i);
        return;
    }
    std::atomic<size_t> next{0};
    std::atomic<bool> failed{false};
    std::exception_ptr error;
    std::mutex mutex;
    auto one = [&] {
        if (failed)
            return false;
        auto i = next.fetch_add(1);
        if (i >= count)
            return false;
        try {
            run(i);
        } catch (...) {
            std::lock_guard<std::mutex> lock(mutex);
            if (!error)
                error = std::current_exception();
            failed = true;
        }
        return true;
    };
    std::vector<std::thread> helpers;
    auto join = [&] {
        for (auto& h : helpers)
            h.join();
    };
    try {
        do {
            while (helpers.size() + 1 < threads && next.load() + 1 < count) {
                lia_parallel::Lease claim(1);
                if (!claim.extra)
                    break;
                helpers.emplace_back([&] {
                    while (one()) {
                    }
                    if (lia_parallel::spare)
                        ++*lia_parallel::spare;
                });
                claim.extra = 0;
            }
        } while (one());
    } catch (...) {
        failed = true;
        join();
        throw;
    }
    join();
    if (error)
        std::rethrow_exception(error);
}
}  // namespace lia_elastic

#include <engine/exact_indels.hpp>
#include <engine/chromosome.hpp>
#include <engine/coordinate_validation.hpp>
#include <engine/inversion_certificate.hpp>
#include <unordered_set>
#include <engine/clean_result.hpp>
// CIGAR rescoring and formatting of each selected row are independent.
// Parallel blocks never write to the shared stream or change result order.
template <class Paths> void write_ordered_rows(const Paths& paths, unsigned threads) {
    using namespace lia_compact;
    auto* sink = direct;
    auto scalar = [&](size_t i) {
        const auto& p = paths[i];
        sink->row(p.qs, p.qe, p.ts, p.te, p.reverse, p.cigar);
    };
    if (paths.size() < 2048 || threads < 2 || general_mode != GeneralMode::plain || paf_rows) {
        for (size_t i = 0; i < paths.size(); ++i)
            scalar(i);
        return;
    }
    const auto query = q_bases, target = t_bases, rc = reverse_target;
    const auto qid = query_name, tid = target_name;
    constexpr size_t block = 128;
    std::vector<std::string> buffers(threads), scratch(threads);
    for (size_t at = 0; at < paths.size();) {
        size_t blocks = (paths.size() - at + block - 1) / block;
        lia_parallel::Lease lease(std::min<size_t>(threads - 1, blocks - 1));
        size_t n = 1 + lease.extra;
        if (n == 1) {
            size_t until = std::min(paths.size(), at + block);
            while (at < until)
                scalar(at++);
            continue;
        }
        std::vector<std::function<void()>> tasks;
        tasks.reserve(n);
        for (size_t j = 0; j < n; ++j) {
            tasks.emplace_back([&, j] {
                q_bases = query;
                t_bases = target;
                reverse_target = rc;
                query_name = qid;
                target_name = tid;
                auto& buf = buffers[j];
                buf.clear();
                const size_t first = at + j * block, end = std::min(paths.size(), first + block);
                for (size_t i = first; i < end; ++i) {
                    const auto& p = paths[i];
                    GeneralSink::format_row(buf, scratch[j], p.qs, p.qe, p.ts, p.te, p.reverse,
                                            p.cigar);
                }
            });
        }
        jobs(tasks, unsigned(n));
        for (size_t j = 0; j < n; ++j)
            sink->append_formatted(buffers[j]);
        at += n * block;
    }
}

static void frontends(Json& out, const std::string& q, const std::string& t, unsigned threads,
                      bool complete, bool audit, standalone::Value& time_data, bool independent,
                      bool recover, const standalone::SeedViews& masks,
                      standalone::chromosome::BatchPair* batch = nullptr) {
    lia_native::EvidenceMemo evidence_memo(q, t);
    protein_splice::OrfMemo orf_memo(q, t);
    standalone::Timings timings;
    bool snapshots = !complete || audit;
    if (complete && !independent && !recover && std::min(q.size(), t.size()) >= 8192 &&
        std::max(q.size(), t.size()) >=
            std::min(q.size(), t.size()) + std::min(q.size(), t.size()) / 4 &&
        std::max(q.size(), t.size()) <= 2000000 && masks.q.empty() &&
        !std::getenv("LIA_NO_TWO_BLOCK")) {
        std::optional<lia_two_block::Match> two_blocks;
        timings.run("two_block_seed", [&] { two_blocks = lia_two_block::find(q, t); });
        if (two_blocks) {
            auto result =
                standalone::two_block_output(*two_blocks, q.size(), t.size(), threads, timings);
            time_data = result.at("timings");
            lia_compact::write_result(out, result, q.size(), t.size());
            return;
        }
    }
    if (complete && !independent && !recover && std::min(q.size(), t.size()) >= 8192 &&
        std::max(q.size(), t.size()) >=
            std::min(q.size(), t.size()) + std::min(q.size(), t.size()) / 4 &&
        std::max(q.size(), t.size()) <= 2000000 && masks.q.empty() &&
        !std::getenv("LIA_NO_SPARSE_COPY_PROJECTION")) {
        std::optional<lia_sparse_copy::Match> copy;
        timings.run("sparse_copy_seed", [&] { copy = lia_sparse_copy::find(q, t); });
        if (copy) {
            auto result =
                standalone::sparse_copy_output(*copy, q.size(), t.size(), threads, timings);
            time_data = result.at("timings");
            lia_compact::write_result(out, result, q.size(), t.size());
            return;
        }
    }
    std::optional<collinear::Result> deferred;

    if (complete && !independent && !recover && !std::getenv("LIA_NO_COLLINEAR") &&
        competitive::enabled && competitive::discovery_enabled && !competitive::coding_update &&
        competitive::adaptive_discovery && standalone::supported_endpoints_enabled &&
        standalone::adjacent_endpoints_enabled && standalone::micro_tail_trim_enabled &&
        endpoint_recovery::ends_enabled && endpoint_recovery::micro_enabled &&
        coding_rescue::enabled && !coding_rescue::reduced_enabled && coding_augment::enabled &&
        coding_paths::enabled && anchored_coding::enabled && coordinate_refine::enabled &&
        !cds_discovery::enabled && protein_splice::enabled) {
        // Retain locus-sized pairs, including those supported by the existing
        // 4 Mb collinear route. Longer targets also use chromosome discovery
        // when the query is short, and vice versa.
        if (!masks.q.empty()) {
            standalone::RelationPaths paths;
            auto result =
                standalone::chromosome::align(q, t, threads, timings, masks, paths, batch);
            time_data = timings.value();
            if (lia_compact::direct) {
                write_ordered_rows(paths, threads);
                lia_compact::benchmark_metadata(result, time_data);
                return;
            }
            if (lia_compact::active) {
                lia_compact::benchmark_metadata(result, time_data);
                lia_compact::store(lia_compact::skeleton(q.size(), t.size()), paths);
                return;
            }
            if (lia_compact::biological_json) {
                lia_compact::axes(out, q.size(), t.size());
                out.array();
                for (const auto& p : paths) {
                    out.object();
                    out.number("query_start", p.qs);
                    out.number("query_end", p.qe);
                    out.number("target_start", p.ts);
                    out.number("target_end", p.te);
                    out.string("strand", p.reverse ? "-" : "+");
                    out.string("cigar", p.cigar);
                    out.end();
                }
                out.end();
                out.end();
                return;
            }
            auto write_paths = [&] {
                out.key("base_alignments");
                out.array();
                for (const auto& p : paths) {
                    out.object();
                    out.string("block_id", p.id);
                    out.string("cigar", p.cigar);
                    out.number("query_end", p.qe);
                    out.number("query_start", p.qs);
                    out.string("strand", p.reverse ? "-" : "+");
                    out.number("target_end", p.te);
                    out.number("target_start", p.ts);
                    out.end();
                }
                out.end();
            };
            out.object();
            for (const auto& kv : std::get<standalone::Value::Object>(result.data)) {
                out.key(kv.first);
                kv.second.write(out);
            }
            out.key("selected");
            out.object();
            write_paths();
            out.string("status", "completed");
            out.end();
            out.key("supported_block_graph");
            out.object();
            write_paths();
            out.end();
            out.key("timings");
            time_data.write(out);
            out.end();
            return;
        }
        if (!audit && std::max(q.size(), t.size()) <= 2000000) {
            std::string cigar;
            timings.run("exact_run_verification", [&] { cigar = lia_indels::trace(q, t); });
            if (!cigar.empty()) {
                standalone::RelationPaths paths{
                    {0, int(q.size()), 0, int(t.size()), false, std::move(cigar), "exact-runs"}};
                using V = standalone::Value;
                time_data = timings.value();
                auto exact_result =
                    V::object({{"schema_version", "lia-native-complete-1"},
                               {"complete_alignment", true},
                               {"algorithm_frozen", true},
                               {"algorithm_variant", "LIA1.0.0"},
                               {"execution_route", "exact_runs_with_isolated_gaps"},
                               {"threads", threads},
                               {"lengths", V::object({{"query", q.size()}, {"target", t.size()}})},
                               {"selected", standalone::selected_value(paths)},
                               {"supported_block_graph",
                                V::object({{"base_alignments", standalone::paths_value(paths)}})},
                               {"timings", time_data}});
                lia_compact::write_result(out, exact_result, q.size(), t.size());
                return;
            }
        }
        collinear::Result local;
        timings.run("collinear_anchor_refinement", [&] { local = collinear::find(q, t); });
        // For locally divergent chromosomes, start with translated exon
        // chains, then fill their complement with nucleotide anchors. No
        // provisional alignment or protein is supplied to the exon graph.
        if (5LL * local.exact < static_cast<long long>(std::min(q.size(), t.size())) &&
            std::min(q.size(), t.size()) >= 2048 && std::max(q.size(), t.size()) <= 2000000 &&
            std::max(q.size(), t.size()) <= 3 * std::min(q.size(), t.size())) {
            auto inverted = coordinate_validation::split_inversion(q, t);
            if (!inverted.empty()) {
                auto result = standalone::Value::object(
                    {{"schema_version", "lia-native-complete-1"},
                     {"complete_alignment", true},
                     {"algorithm_frozen", true},
                     {"algorithm_variant", "LIA1.0.0"},
                     {"execution_route", "split_inversion"},
                     {"selected", standalone::selected_value(inverted)},
                     {"threads", threads},
                     {"lengths",
                      standalone::Value::object({{"query", q.size()}, {"target", t.size()}})},
                     {"supported_block_graph",
                      standalone::Value::object(
                          {{"base_alignments", standalone::paths_value(inverted)}})}});
                time_data = timings.value();
                result["timings"] = time_data;
                lia_compact::write_result(out, result, q.size(), t.size());
                return;
            }
            standalone::exon_graph::Model exons;
            timings.run("reciprocal_exon_graph",
                        [&] { exons = standalone::exon_graph::predict(q, t); });
            if (exons.pairs.size() >= 90) {
                using Point = competitive::Point;
                std::vector<bool> usedq(q.size()), usedt(t.size());
                std::vector<Point> pairs;
                auto coding = exons.pairs.size();
                std::vector<std::pair<int, int>> keys;
                for (const auto& n : exons.nodes)
                    keys.emplace_back(n.q, n.t);
                std::sort(keys.begin(), keys.end());
                standalone::domain_refine::ExonScope coding_scope(keys);
                auto add = [&](const collinear::Block& b, bool rev) {
                    int x = b.q, u = b.t;
                    for (char op : b.ops) {
                        if (op != 'I' && op != 'D') {
                            int y = rev ? int(t.size()) - 1 - u : u;
                            if (!usedq[x] && !usedt[y]) {
                                usedq[x] = usedt[y] = true;
                                pairs.push_back({x, y, rev});
                            }
                        }
                        x += op != 'D';
                        u += op != 'I';
                    }
                };
                // Protect reciprocal translated chains with codon
                // substitution evidence. Neutral DNA has no such priority.
                for (const auto& node : exons.nodes) {
                    if (node.syn < 3 || node.identical < 12 ||
                        9 * node.identical < int(node.pairs.size()))
                        continue;
                    for (size_t i = 0; i < node.pairs.size(); i += 3) {
                        bool free = true;
                        for (int j = 0; j < 3; ++j) {
                            auto h = node.pairs[i + j];
                            free &= !usedq[h.q] && !usedt[h.t];
                        }
                        if (free)
                            for (int j = 0; j < 3; ++j) {
                                auto h = node.pairs[i + j];
                                usedq[h.q] = usedt[h.t] = true;
                                pairs.push_back(h);
                            }
                    }
                }
                for (const auto& b : local.blocks)
                    add(b, local.reverse);
                timings.run("residual_nucleotide_seeds", [&] {
                    for (auto& e : collinear::search_free(q, t, local))
                        add(e.block, e.reverse);
                    // Strong nucleotide evidence settles close paralogs.
                    // Only free coordinates are then assigned to reciprocal
                    // exon-graph nodes and reconstructed junctions.
                    for (auto p : exons.pairs)
                        if (!usedq[p.q] && !usedt[p.t]) {
                            usedq[p.q] = usedt[p.t] = true;
                            pairs.push_back(p);
                        }
                    for (auto& e : collinear::search_free(q, t, local, &usedq, &usedt))
                        add(e.block, e.reverse);
                });
                std::sort(pairs.begin(), pairs.end());
                auto paths = standalone::compact_output(standalone::competitive_paths(pairs));
                timings.run("bounded_exon_refinement", [&] {
                    standalone::recover_primary(q, t, paths, &local, false);
                    standalone::repair_coding_windows(q, t, paths);
                    standalone::recover_peptide_tips(q, t, paths);
                    standalone::coding_domains(q, t, paths);
                });
                coordinate_validation::refine(q, t, paths);
                standalone::RelationPaths uncertain;
                standalone::separate_isolated_repeats(q, t, paths, uncertain);
                const int repeats = uncertain.size();
                standalone::separate_composition_background(q, t, paths, uncertain);
                auto graph = standalone::paths_value(paths);
                standalone::append_values(graph, standalone::paths_value(uncertain));
                auto result = standalone::Value::object(
                    {{"schema_version", "lia-native-complete-1"},
                     {"complete_alignment", true},
                     {"algorithm_frozen", true},
                     {"algorithm_variant", "LIA1.0.0"},
                     {"execution_route", "reciprocal_exon_graph"},
                     {"selected", standalone::selected_value(paths)},
                     {"threads", threads},
                     {"exon_nodes", exons.nodes.size()},
                     {"exon_links", exons.edges},
                     {"junction_pairs", exons.bridged},
                     {"graph_coding_pairs", coding},
                     {"lengths",
                      standalone::Value::object({{"query", q.size()}, {"target", t.size()}})},
                     {"supported_block_graph",
                      standalone::Value::object(
                          {{"base_alignments", std::move(graph)},
                           {"unresolved_repeat_blocks", repeats},
                           {"composition_alternatives", uncertain.size() - repeats}})}});
                time_data = timings.value();
                result["timings"] = time_data;
                lia_compact::write_result(out, result, q.size(), t.size());
                return;
            }
        }
        std::vector<collinear::Extra> sparse;
        if (local.blocks.empty() && local.sparse_probe) {
            timings.run("sparse_local_search",
                        [&] { sparse = collinear::search_free(q, t, local); });
            if (sparse.empty() || std::none_of(sparse.begin(), sparse.end(), [](const auto& h) {
                    return h.score >= 6000 && h.block.qe - h.block.q >= 64;
                }))
                sparse.clear();
        }
        if (!sparse.empty() || standalone::dense_collinear(local, int(q.size()), int(t.size()))) {
            standalone::RelationPaths paths;
            for (const auto& b : local.blocks) {
                const i64 n = t.size();
                paths.push_back({b.q, b.qe, local.reverse ? n - b.te : b.t,
                                 local.reverse ? n - b.t : b.te, local.reverse,
                                 standalone::cigar(b.ops),
                                 "primary-" + std::to_string(paths.size())});
            }
            for (const auto& e : sparse) {
                const auto& b = e.block;
                const int n = t.size();
                paths.push_back({b.q, b.qe, e.reverse ? n - b.te : b.t, e.reverse ? n - b.t : b.te,
                                 e.reverse, standalone::cigar(b.ops),
                                 "island-" + std::to_string(paths.size())});
            }
            standalone::RelationPaths protein;
            if (3LL * local.exact < static_cast<long long>(std::min(q.size(), t.size()))) {
                timings.run("conserved_protein_seeds", [&] {
                    bool iq = q.size() <= t.size();
                    const auto& a = iq ? q : t;
                    const auto& b = iq ? t : q;
                    std::unique_ptr<PairIndex> index(standalone::make_index_fast(
                        a.data(), a.size(), b.data(), b.size(), 8, 32, false));
                    std::unique_ptr<ExactHits> hits(
                        static_cast<ExactHits*>(lia_exact_hits(index.get(), 32, 128, 50000)));
                    if (!hits)
                        throw std::runtime_error(lia_error());
                    auto pilot = standalone::refine_translated(q, t, *hits, iq);
                    auto extended = standalone::continue_paths(q, t, pilot);
                    for (const auto& item :
                         standalone::terminal_motifs(q, t, extended.paths).paths) {
                        const auto& p = item.path;
                        protein.push_back({p.qs, p.qe, p.ts, p.te, p.a != p.b, p.cigar, p.id});
                    }
                });
            }
            int added = 0;
            timings.run("free_interval_recovery", [&] {
                added = standalone::recover_primary(q, t, paths, &local, true, true, &protein);
            });
            if (3LL * local.exact < static_cast<long long>(std::min(q.size(), t.size()))) {
                timings.run("regional_coding_refinement", [&] {
                    auto current = standalone::competitive_points(paths);
                    current = endpoint_recovery::refine(q, t, current).pairs;
                    std::vector<coding_rescue::Candidate> proposals;
                    coding_rescue::ProposalChecks checks;
                    coding_rescue::Config cfg;
                    cfg.threads = threads;
                    current = coding_rescue::refine(q, t, current, cfg, &proposals, &checks).pairs;
                    current = coding_augment::refine(q, t, current, &proposals, &checks).pairs;
                    current = coding_paths::refine(q, t, current, proposals, &checks).pairs;
                    current = anchored_coding::refine(q, t, current).pairs;
                    coordinate_refine::Config coord;
                    coord.threads = threads;
                    current = coordinate_refine::refine(q, t, current, coord).pairs;
                    paths = standalone::compact_output(standalone::competitive_paths(current));
                    standalone::exchange_protein(q, t, protein, paths);
                });
            }
            timings.run("codon_windows", [&] { standalone::repair_coding_windows(q, t, paths); });
            int tip_pairs = 0;
            timings.run("translated_tips",
                        [&] { tip_pairs = standalone::recover_peptide_tips(q, t, paths); });
            timings.run("coding_domains", [&] { standalone::coding_domains(q, t, paths); });
            standalone::RelationPaths uncertain;
            {
                standalone::separate_isolated_repeats(q, t, paths, uncertain);
            }
            const auto repeat_count = uncertain.size();
            standalone::separate_composition_background(q, t, paths, uncertain);
            auto graph = standalone::paths_value(paths);
            standalone::append_values(graph, standalone::paths_value(uncertain));
            auto result = standalone::Value::object(
                {{"schema_version", "lia-native-complete-1"},
                 {"complete_alignment", true},
                 {"algorithm_frozen", true},
                 {"algorithm_variant", "LIA1.0.0"},
                 {"execution_route", "collinear_anchor_refinement"},
                 {"selected", standalone::selected_value(paths)},
                 {"threads", threads},
                 {"exact_anchor_bases", local.exact},
                 {"anchor_count", local.anchors},
                 {"recovered_pairs", added},
                 {"sparse_local_blocks", sparse.size()},
                 {"translated_tip_pairs", tip_pairs},
                 {"lengths",
                  standalone::Value::object({{"query", q.size()}, {"target", t.size()}})},
                 {"supported_block_graph",
                  standalone::Value::object(
                      {{"base_alignments", std::move(graph)},
                       {"unresolved_repeat_blocks", repeat_count},
                       {"composition_alternatives", uncertain.size() - repeat_count}})},
                 {"limitations",
                  standalone::Value::array({"Single syntenic chain; nucleotide support alone does "
                                            "not establish orthology."})}});
            time_data = timings.value();
            result["timings"] = time_data;
            lia_compact::write_result(out, result, q.size(), t.size());
            return;
        }
        deferred = std::move(local);
    }
    auto qn = normalized(q), tn = normalized(t), qu = q, tu = t;
    for (char& c : qu)
        c = upper(c);
    for (char& c : tu)
        c = upper(c);
    bool iq = qn.size() < tn.size() || (qn.size() == tn.size() && qn <= tn),
         isq = q.size() <= t.size();
    standalone::dna::BlockResult blocks;
    standalone::dna::RefineResult dna_refined;
    standalone::dna::Paths dna_final;
    std::unique_ptr<DNAResult> dna;
    std::unique_ptr<PairIndex> exact, spaced;
    std::unique_ptr<ExactHits> hits;
    std::unique_ptr<Geometry> same, near;
    standalone::ProteinResult pilot, continued;
    standalone::TerminalResult terminal;
    standalone::SensitiveResult sensitive, displaced;
    const bool fast_eligible = complete && !independent && !recover;
    const bool similar_dna = fast_eligible && standalone::close_sketch(q, t);
    // Retain the established long-seed backbone for similar inputs. Divergent
    // inputs already run the dense short-seed nucleotide discovery in parallel.
    // This is an ablation of overlapping generators, not an equivalence claim.
    const bool dna_backbone_enabled = !fast_eligible || similar_dna;
    bool dna_ready = false;
    auto run_dna = [&] {
        if (dna_ready || !dna_backbone_enabled)
            return;
        timings.run("dna", [&] {
            std::array<double, 16> terms{};
            std::array<double, 11> spaced_terms{};
            for (int i = 1; i <= 15; ++i) {
                double f = double(i) / 15;
                terms[i] = f * std::log2(f);
            }
            for (int i = 1; i <= 10; ++i) {
                double f = double(i) / 10;
                spaced_terms[i] = f * std::log2(f);
            }
            timings.run("dna_seeds", [&] {
                dna.reset(dna_frontend(qn.data(), qn.size(), tn.data(), tn.size(), 15, 10, 22, 32,
                                       128, 100000, false, 1.5, terms.data(), spaced_terms.data()));
            });
            timings.run("dna_blocks",
                        [&] { blocks = standalone::dna::discover_blocks(qn, tn, *dna); });
            timings.run("dna_refine",
                        [&] { dna_refined = standalone::dna::refine_all(qn, tn, blocks); });
            timings.run("dna_finalize",
                        [&] { dna_final = standalone::dna::finalize(dna_refined, blocks); });
        });
        dna_ready = true;
    };
    if (similar_dna) {
        run_dna();
        standalone::Selection early;
        std::optional<standalone::DnaCompleteness> early_completeness;
        auto early_complete = [&](std::size_t threshold) {
            if (!standalone::reuse_early_completeness)
                return standalone::complete_dna(q, t, early.representative.paths, threshold);
            if (!early_completeness)
                early_completeness =
                    standalone::measure_dna_completeness(q, t, early.representative.paths);
            return early_completeness->meets(threshold);
        };
        timings.run("early_selection", [&] {
            auto direct = standalone::consistent_dna(q, t, dna_final);
            if (direct && standalone::reuse_early_completeness)
                early_completeness = standalone::measure_dna_completeness(q, t, *direct);
            if (direct && (early_completeness ? early_completeness->meets(980)
                                              : standalone::complete_dna(q, t, *direct, 980))) {
                early.representative.paths = std::move(*direct);
                early.representative.audit = standalone::Value::object(
                    {{"status", "completed"},
                     {"certificate", "independently_supported_conflict_free_DNA"}});
            } else {
                early_completeness.reset();
                early = standalone::select_initial(q, t, dna_final, audit);
            }
        });
        if (std::get<std::string>(early.representative.audit.at("status").data) == "completed" &&
            !early_complete(995) && early_complete(980)) {
            timings.run("early_small_gap_completion", [&] {
                standalone::rescue::Config cfg;
                cfg.max_gap = 512;
                cfg.max_window_cells = 400000;
                cfg.max_cells = 16000000;
                cfg.max_regions = 256;
                cfg.extension_radius = 64;
                auto filled = standalone::anchor_rescue(q, t, early.representative.paths, nullptr,
                                                        cfg, false);
                early.representative.paths = std::move(filled.paths);
                early_completeness.reset();
            });
        }
        if (std::get<std::string>(early.representative.audit.at("status").data) == "completed" &&
            early_complete(995)) {
            auto result =
                standalone::finish_early(q, t, early.representative.paths, timings, audit, threads);
            time_data = timings.value();
            result["timings"] = time_data;
            lia_compact::write_result(out, result, q.size(), t.size());
            return;
        }
    }
    std::vector<competitive::Proposal> discovered;
    competitive::SearchStats discovery_stats;
    jobs({[&] {
              if (complete && !independent && !recover && competitive::discovery_enabled)
                  timings.run("shared_dna_discovery",
                              [&] { discovered = competitive::discover(q, t, discovery_stats); });
          },
          run_dna,
          [&] {
              timings.run("translated", [&] {
                  const auto& a = iq ? qn : tn;
                  const auto& b = iq ? tn : qn;
                  exact.reset(standalone::make_index_fast(a.data(), a.size(), b.data(), b.size(), 8,
                                                          32, false));
                  hits.reset(static_cast<ExactHits*>(lia_exact_hits(exact.get(), 32, 128, 50000)));
                  if (!hits)
                      throw std::runtime_error(lia_error());
                  pilot = standalone::refine_translated(q, t, *hits, iq);
                  continued = standalone::continue_paths(q, t, pilot);
                  terminal = standalone::terminal_motifs(q, t, continued.paths);
              });
          },
          [&] {
              timings.run("spaced_index", [&] {
                  const auto& a = isq ? qu : tu;
                  const auto& b = isq ? tu : qu;
                  spaced.reset(standalone::make_index_fast(a.data(), a.size(), b.data(), b.size(),
                                                           7, 128, true));
              });
              std::unique_ptr<GeometrySharedHits> shared_geometry;
              timings.run("shared_geometry_hits", [&] {
                  shared_geometry =
                      prepare_geometry_hits(*spaced, q.size(), t.size(), isq, 128, 1000000);
              });
              // Shared immutable hits live until both dependent jobs have joined.
              jobs({[&] {
                        timings.run("sensitive", [&] {
                            same.reset(make_geometry_fast(*spaced, q.size(), t.size(), isq, 0, 128,
                                                          1000000, 2000000, 4096, 64, 8,
                                                          shared_geometry.get()));
                            sensitive = standalone::sensitive_refine(qu, tu, *spaced, *same, false,
                                                                     snapshots);
                        });
                    },
                    [&] {
                        timings.run("near", [&] {
                            near.reset(make_geometry_fast(*spaced, q.size(), t.size(), isq, 2, 128,
                                                          1000000, 2000000, 4096, 64, 8,
                                                          shared_geometry.get()));
                            displaced = standalone::sensitive_refine(qu, tu, *spaced, *near, true,
                                                                     snapshots);
                        });
                    }},
                   threads >= 5 ? 2 : 1);
          }},
         threads);
    auto initial_paths = dna_final;
    for (const auto& row : terminal.paths) {
        const auto& p = row.path;
        initial_paths.push_back({p.qs, p.qe, p.ts, p.te, p.a != p.b, p.cigar, p.id});
    }
    if (complete && !independent && !recover) {
        standalone::RelationPaths dna_paths;
        dna_paths.reserve(discovered.size());
        for (std::size_t i = 0; i < discovered.size(); ++i)
            dna_paths.push_back(standalone::discovered_path(discovered[i], i));
        initial_paths.insert(initial_paths.end(), dna_paths.begin(), dna_paths.end());
        for (const auto* branch : {&sensitive.paths, &displaced.paths})
            for (const auto& row : *branch)
                initial_paths.push_back(standalone::relation_path(row.path));
        initial_paths = standalone::deduplicate(initial_paths);
        standalone::Selection core;
        timings.run("single_selection", [&] {
            core = standalone::select_initial(q, t, std::move(initial_paths), audit);
        });
        if (std::get<std::string>(core.representative.audit.at("status").data) != "completed")
            throw std::runtime_error("Initial alignment representative incomplete");
        dna.reset();
        exact.reset();
        spaced.reset();
        hits.reset();
        same.reset();
        near.reset();
        blocks = {};
        dna_refined = {};
        dna_final = {};
        pilot = {};
        continued = {};
        terminal = {};
        auto result = standalone::finish_fast(
            q, t, core, sensitive.paths, displaced.paths, discovered, dna_paths,
            deferred ? &*deferred : nullptr, timings, audit, threads);
        result["dna_backbone_enabled"] = dna_backbone_enabled;
        result["dna_search"] =
            standalone::Value::object({{"seeds", discovery_stats.seeds},
                                       {"hsps", discovery_stats.hsps},
                                       {"cells", discovery_stats.cells},
                                       {"proposals", discovery_stats.proposals},
                                       {"truncated", discovery_stats.truncated},
                                       {"adaptive_band", competitive::adaptive_discovery}});
        time_data = timings.value();
        result["timings"] = time_data;
        lia_compact::write_result(out, result, q.size(), t.size());
        return;
    }
    standalone::Selection selection;
    timings.run("initial_selection", [&]() {
        selection = standalone::select_initial(q, t, std::move(initial_paths), snapshots);
    });
    standalone::Value initial_graph, after_upper, selected_core,
        core_status = standalone::Value::object();
    if (snapshots)
        initial_graph = standalone::selection_value(selection);
    timings.run("upper_and_reselection", [&]() {
        auto upper =
            standalone::optimize_upper(q, t, selection.paths, selection.order, selection.graph);
        standalone::reselect(q, t, selection, std::move(upper.paths), upper.audit, false,
                             snapshots);
        core_status["upper_optimizer"] = upper.audit.at("status");
        core_status["upper_optimizer_selection"] = upper.audit.at("selection_update");
        if (snapshots) {
            after_upper = standalone::selection_value(selection);
            after_upper["paths"] = standalone::paths_value(selection.paths);
            after_upper["optimizer"] = std::move(upper.audit);
        }
    });
    timings.run("translated_reselection_and_bridge", [&]() {
        auto sensitive_selection =
                 standalone::add_translated(q, t, selection, sensitive.paths, snapshots),
             near_selection =
                 standalone::add_translated(q, t, selection, displaced.paths, snapshots);
        core_status["sensitive_translated_selection"] =
            sensitive_selection.at("selection").at("selection_update");
        core_status["near_diagonal_translated_selection"] =
            near_selection.at("selection").at("selection_update");
        auto typed = terminal.paths;
        typed.insert(typed.end(), sensitive.paths.begin(), sensitive.paths.end());
        auto codon = standalone::propose_codon_bridges(q, t, selection.paths, typed);
        standalone::reselect(q, t, selection, std::move(codon.paths), codon.audit, true, snapshots);
        core_status["codon_terminal_bridge"] = codon.audit.at("status");
        core_status["codon_terminal_bridge_selection"] = codon.audit.at("selection_update");
        if (snapshots) {
            selected_core = standalone::selection_value(selection);
            selected_core["paths"] = standalone::paths_value(selection.paths);
            selected_core["sensitive_selection"] = std::move(sensitive_selection);
            selected_core["near_selection"] = std::move(near_selection);
            selected_core["codon_bridge"] = std::move(codon.audit);
        }
    });
    // Discovery jobs are joined and typed bridge inputs are no longer needed.
    // Compact alignment retains only the data used by the remaining stages.
    if (!snapshots) {
        dna.reset();
        exact.reset();
        spaced.reset();
        hits.reset();
        same.reset();
        near.reset();
        blocks = {};
        dna_refined = {};
        dna_final = {};
        pilot = {};
        continued = {};
        terminal = {};
        std::string().swap(qn);
        std::string().swap(tn);
        std::string().swap(qu);
        std::string().swap(tu);
    }
    if (complete &&
        std::get<std::string>(selection.representative.audit.at("status").data) != "completed")
        throw std::runtime_error("Core representative incomplete");
    standalone::PostSearch post;
    timings.run("post_search", [&]() {
        post = standalone::post_search(q, t, selection, timings, snapshots, independent, recover,
                                       threads);
    });
    if (complete) {
        auto result =
            standalone::finish_full(q, t, post, selection, sensitive.paths, displaced.paths,
                                    timings, audit, independent, recover, threads);
        result["threads"] = threads;
        core_status["order"] = selection.order.status;
        core_status["graph"] = selection.graph.status;
        core_status["representative"] = selection.representative.audit.at("status");
        core_status["sensitive_translated"] =
            sensitive.partial ? "partial_search" : "bounded_search_completed";
        core_status["near_diagonal_translated"] =
            displaced.partial ? "partial_search" : "bounded_search_completed";
        result["core_stage_status"] = std::move(core_status);
        if (audit) {
            result["selected_core"] = std::move(selected_core);
            result["after_upper"] = std::move(after_upper);
            result["initial_graph"] = std::move(initial_graph);
        }
        time_data = timings.value();
        result["timings"] = time_data;
        lia_compact::write_result(out, result, q.size(), t.size());
        return;
    }
    time_data = timings.value();
    out.object();
    out.string("schema_version", "lia-native-stage-migration-1");
    out.boolean("complete_alignment", false);
    out.string("runtime", "C++17; no Python runtime or subprocess");
    out.number("threads", threads);
    out.key("timings");
    time_data.write(out);
    out.key("post_search");
    post.audit.write(out);
    out.key("selected_core");
    selected_core.write(out);
    out.key("after_upper");
    after_upper.write(out);
    out.key("initial_graph");
    initial_graph.write(out);
    out.key("dna_primary");
    dna_json(out, *dna);
    out.key("dna_blocks");
    standalone::dna::blocks_json(out, blocks);
    out.key("dna_refinement");
    standalone::dna::refine_json(out, dna_refined, blocks.counts);
    out.key("dna_alignments");
    standalone::dna::paths_json(out, dna_final);
    out.key("translated_exact");
    exact_json(out, *exact, *hits, iq);
    out.key("translated_refinement");
    standalone::protein_json(out, pilot, false);
    out.key("translated_continuation");
    standalone::protein_json(out, continued, true);
    out.key("translated_terminal");
    standalone::terminal_json(out, terminal);
    out.key("sensitive_refinement");
    standalone::sensitive_json(out, sensitive);
    out.key("near_refinement");
    standalone::sensitive_json(out, displaced);
    out.key("sensitive_exact");
    geometry_json(out, *spaced, *same, false);
    out.key("sensitive_indexed");
    geometry_json(out, *spaced, *near, true);
    out.end();
}

static i64 integer(const std::string& raw) {
    std::size_t used;
    auto v = std::stoll(raw, &used);
    if (used != raw.size())
        throw std::invalid_argument("Invalid integer: " + raw);
    return v;
}
#ifdef _WIN32
#include <engine/windows_runtime.hpp>
#else
#include <sys/mman.h>
#include <sys/wait.h>
#include <unistd.h>
#endif
// The chromosome code uses only the standard translation table. Initialize
// its process-wide arrays exactly once, before any parallel readers use them.
extern "C" int lia_init_tables(int);
extern "C" int ns_make_tables(int code) {
    if (code != 1)
        throw std::invalid_argument("Unsupported genetic code");
    static const int result = lia_init_tables(1);
    return result;
}
#include <engine/assembly_batch.hpp>
#include "one_vs_all.hpp"
#include <engine/gapfill_stream.hpp>
#include <engine/paf_table.hpp>
#include <engine/edge_fill.hpp>
int main(int argc, char** argv) {
    try {
        if (argc == 2 && std::string(argv[1]) == "--version") {
            std::cout << "LIA1.0.0\n";
            return 0;
        }
        if (argc == 3 && std::string(argv[1]) == "view-pair") {
            std::ios::sync_with_stdio(false);
            std::cout.exceptions(std::ios::badbit | std::ios::failbit);
            lia_compact::restore(argv[2], std::cout);
            std::cout.flush();
            return 0;
        }
        if (argc == 4 && std::string(argv[1]) == "plan-edges")
            return lia_edges::plan(argv[2], lia_gapfill::integer(argv[3]));
        if (argc == 3 && std::string(argv[1]) == "fill-edges")
            return lia_edges::extend(argv[2]);
        if (argc >= 2 && std::string(argv[1]) == "paf-table")
            return lia_paf_table::run(argc, argv);
        if (argc == 4 && std::string(argv[1]) == "fill-window-stream")
            return lia_gapfill::run(argv[2], lia_gapfill::integer(argv[3]));
        if (argc >= 2 && std::string(argv[1]) == "1vsall")
            return one_vs_all::run(argc, argv);
        if (argc >= 2 && std::string(argv[1]) == "align-batch")
            return assembly_batch::run(argc, argv);
        if (argc < 2)
            throw std::invalid_argument(
                "Commands: align, align-evidence, align-recover, frontends, gap, graph");
        std::string command = argv[1], query, target, output, path_input, timing_output;
        unsigned threads = 1;
        i64 band = 64, limit = 1000000;
        bool audit = false;
        const bool pair_alignment =
            command == "align" || command == "align-evidence" || command == "align-recover";
        bool plain_pair = pair_alignment;
        for (int i = 2; i < argc; ++i) {
            std::string name = argv[i];
            if (++i == argc)
                throw std::invalid_argument("Missing value for " + name);
            std::string value = argv[i];
            if (name == "--query")
                query = value;
            else if (name == "--target")
                target = value;
            else if (name == "--output")
                output = value;
            else if (name == "--paths")
                path_input = value;
            else if (name == "--timings")
                timing_output = value;
            else if (name == "--output-format" && pair_alignment) {
                if (value == "general" || value == "auto")
                    plain_pair = true;
                else if (value == "json")
                    plain_pair = false;
                else
                    throw std::invalid_argument(
                        "Single-pair output format must be general or json");
            } else if (name == "--audit") {
                if (value != "true" && value != "false")
                    throw std::invalid_argument("--audit must be true or false");
                audit = value == "true";
            } else if (name == "--competition") {
                if (value != "true" && value != "false")
                    throw std::invalid_argument("Invalid competition flag");
                competitive::enabled = value == "true";
            } else if (name == "--endpoint-recovery") {
                if (value != "true" && value != "false")
                    throw std::invalid_argument("Invalid endpoint flag");
                endpoint_recovery::ends_enabled = value == "true";
            } else if (name == "--coding-microgaps") {
                if (value != "true" && value != "false")
                    throw std::invalid_argument("Invalid microgap flag");
                endpoint_recovery::micro_enabled = value == "true";
            } else if (name == "--cds-discovery") {
                if (value != "true" && value != "false")
                    throw std::invalid_argument("Invalid CDS discovery flag");
                cds_discovery::enabled = value == "true";
            } else if (name == "--coding-rescue") {
                if (value != "true" && value != "false")
                    throw std::invalid_argument("Invalid coding rescue flag");
                coding_rescue::enabled = value == "true";
            } else if (name == "--coding-rescue-reduced") {
                if (value != "true" && value != "false")
                    throw std::invalid_argument("Invalid reduced seed flag");
                coding_rescue::reduced_enabled = value == "true";
            } else if (name == "--coding-augment") {
                if (value != "true" && value != "false")
                    throw std::invalid_argument("Invalid coding augmentation flag");
                coding_augment::enabled = value == "true";
            } else if (name == "--coding-paths") {
                if (value != "true" && value != "false")
                    throw std::invalid_argument("Invalid coding paths flag");
                coding_paths::enabled = value == "true";
            } else if (name == "--splice-recovery") {
                if (value != "true" && value != "false")
                    throw std::invalid_argument("Invalid splice recovery flag");
                anchored_coding::enabled = value == "true";
            } else if (name == "--coordinate-refinement") {
                if (value != "true" && value != "false")
                    throw std::invalid_argument("Invalid coordinate refinement flag");
                coordinate_refine::enabled = value == "true";
            } else if (name == "--micro-tail-trim") {
                if (value != "true" && value != "false")
                    throw std::invalid_argument("Invalid micro tail trim flag");
                standalone::micro_tail_trim_enabled = value == "true";
            } else if (name == "--supported-endpoints") {
                if (value != "true" && value != "false")
                    throw std::invalid_argument("Invalid supported endpoint flag");
                standalone::supported_endpoints_enabled = value == "true";
            } else if (name == "--adjacent-endpoints") {
                if (value != "true" && value != "false")
                    throw std::invalid_argument("Invalid supported endpoint flag");
                standalone::adjacent_endpoints_enabled = value == "true";
            } else if (name == "--adaptive-dna") {
                if (value != "true" && value != "false")
                    throw std::invalid_argument("Invalid adaptive DNA flag");
                competitive::adaptive_discovery = value == "true";
            } else if (name == "--fresh-search") {
                if (value != "true" && value != "false")
                    throw std::invalid_argument("Invalid fresh-search flag");
                competitive::discovery_enabled = value == "true";
            } else if (name == "--protein-splice") {
                if (value != "true" && value != "false")
                    throw std::invalid_argument("Invalid protein-splice flag");
                protein_splice::enabled = value == "true";
            } else if (name == "--coding-update") {
                if (value != "true" && value != "false")
                    throw std::invalid_argument("Invalid coding-update flag");
                competitive::coding_update = value == "true";
            } else if (name == "--threads") {
                auto n = integer(value);
                if (n < 1 || n > 64)
                    throw std::invalid_argument("threads must be 1..64");
                threads = n;
            } else if (name == "--band") {
                band = integer(value);
                if (band < 0 || band >= INT64_MAX / 4)
                    throw std::invalid_argument("Invalid band");
            } else if (name == "--limit")
                limit = integer(value);
            else
                throw std::invalid_argument("Unknown option: " + name);
        }
        if (query.empty() || target.empty() || output.empty())
            throw std::invalid_argument("--query, --target and --output are required");
        if (command != "align" && command != "align-evidence" && command != "align-recover" &&
            command != "frontends" && command != "gap" && command != "graph" &&
            command != "local-probe")
            throw std::invalid_argument("Unsupported command");
        bool clean_q = false, clean_t = false;
        auto q = command == "align" ? alignment_fasta(query, clean_q) : fasta(query);
        auto t = command == "align" ? alignment_fasta(target, clean_t) : fasta(target);
        standalone::SeedMasks masks;
        bool masked_search = command == "align" && (std::min(q.size(), t.size()) > 2000000 ||
                                                    std::max(q.size(), t.size()) > 4000000 ||
                                                    standalone::SeedMasks::contains_softmask(q) ||
                                                    standalone::SeedMasks::contains_softmask(t));
        if (masked_search && !std::getenv("LIA_REFERENCE_SCAN")) {
            masks.prepare_axis(q, masks.q, masks.qr, clean_q);
            masks.prepare_axis(t, masks.t, masks.tr, clean_t);
        } else if (command == "align" || command == "align-evidence" ||
                   command == "align-recover") {
            if (masked_search)
                masks.prepare(q, t);
            q = normalized(q);
            t = normalized(t);
        }
        if (q.empty() || t.empty())
            throw std::invalid_argument("Empty sequence");
        const std::filesystem::path dest(output);
        const auto qpath = std::filesystem::weakly_canonical(query),
                   tpath = std::filesystem::weakly_canonical(target);
        const auto opath = std::filesystem::weakly_canonical(output),
                   tmpath = std::filesystem::weakly_canonical(output + ".tmp");
        if (tmpath == qpath || tmpath == tpath)
            throw std::invalid_argument("Temporary output must differ from input FASTA");
        if (!timing_output.empty()) {
            auto path = std::filesystem::weakly_canonical(timing_output);
            if (path == qpath || path == tpath || path == opath || path == tmpath)
                throw std::invalid_argument(
                    "Timing output must differ from input FASTA and alignment outputs");
        }
        if (std::filesystem::weakly_canonical(dest) == std::filesystem::weakly_canonical(query) ||
            std::filesystem::weakly_canonical(dest) == std::filesystem::weakly_canonical(target))
            throw std::invalid_argument("Output must differ from input FASTA");
        if (!dest.parent_path().empty())
            std::filesystem::create_directories(dest.parent_path());
        const std::string temporary = output + ".tmp";
        std::ofstream file(temporary);
        if (!file)
            throw std::runtime_error("Cannot write output: " + temporary);
        Json j(file);
        standalone::Value time_data;
        std::unique_ptr<lia_compact::GeneralSink> standard_pair;
        std::string scoring_reverse;
        lia_compact::biological_json = pair_alignment && !plain_pair;
        if (pair_alignment) {
            auto identifier = [](const std::string& path, const char* fallback) {
                std::ifstream input(path, std::ios::binary);
                if (!input)
                    throw std::runtime_error("Cannot read FASTA identifier");
                if (input.peek() == 0xef) {
                    char bom[3];
                    input.read(bom, 3);
                }
                input >> std::ws;
                if (input.peek() != '>')
                    return std::string(fallback);
                input.get();
                std::string name;
                std::string header;
                std::getline(input, header);
                std::istringstream token(header);
                if (!(token >> name))
                    throw std::runtime_error("Missing FASTA identifier");
                return name;
            };
            lia_compact::query_name = identifier(query, "query");
            lia_compact::target_name = identifier(target, "target");
        }
        if (plain_pair) {
            lia_compact::general_mode = lia_compact::GeneralMode::plain;
            lia_compact::q_bases = q;
            lia_compact::t_bases = t;
            scoring_reverse = competitive::revcomp(t);
            for (auto i = t.find('X'); i != t.npos; i = t.find('X', i + 1))
                scoring_reverse[t.size() - 1 - i] = 'X';
            lia_compact::reverse_target = scoring_reverse;
            lia_compact::general_path = dest;
            lia_compact::pair_name = dest.filename();
            standard_pair = std::make_unique<lia_compact::GeneralSink>(file, dest);
            lia_compact::direct = standard_pair.get();
        }
        if (command == "frontends" || command == "align" || command == "align-evidence" ||
            command == "align-recover")
            frontends(j, q, t, threads, command != "frontends", audit, time_data,
                      command == "align-evidence" || command == "align-recover",
                      command == "align-recover", masks);
        else if (command == "graph")
            graph_stage(q, t, path_file(path_input)).write(j);
        else if (command == "local-probe") {
            const auto paths = path_file(path_input);
            lia_native::EvidenceMemo memo(q, t);
            auto micro = standalone::micro_seed_search(q, t, paths, threads);
            auto novel = standalone::novel_gate(q, t, paths, micro.raw, true);
            auto kept = standalone::supported_novel_sources(q, t, paths, micro.raw, true, true);
            auto strict = standalone::anchor_rescue(q, t, paths, nullptr, {}, true);
            auto loose = standalone::anchor_rescue(q, t, paths, nullptr, {}, false);
            standalone::Value::object({{"counts", standalone::count_values(micro.counts)},
                                       {"raw", standalone::paths_value(micro.raw)},
                                       {"novel", standalone::paths_value(novel)},
                                       {"kept", standalone::paths_value(kept)},
                                       {"strict", standalone::selected_value(strict.paths)},
                                       {"loose", standalone::selected_value(loose.paths)},
                                       {"strict_audit", strict.audit},
                                       {"loose_audit", loose.audit}})
                .write(j);
        }

        else {
            auto result = lia_native::bounded_gap(q, t, band, limit);
            j.object();
            j.boolean("completed", result.completed);
            j.number("states", result.states);
            j.number("comparisons", result.comparisons);
            j.key("operations");
            if (result.completed)
                j.string(result.operations);
            else
                j.null();
            j.end();
        }
        if (standard_pair) {
            standard_pair->close();
            lia_compact::direct = nullptr;
        } else
            file << '\n';
        file.close();
        if (!file)
            throw std::runtime_error("Output write failed");
        std::filesystem::rename(temporary, output);
        if (!timing_output.empty()) {
            std::ofstream timing_file(timing_output);
            if (!timing_file)
                throw std::runtime_error("Cannot write timing output");
            Json timing_json(timing_file);
            time_data.write(timing_json);
            timing_file << '\n';
            timing_file.close();
            if (!timing_file)
                throw std::runtime_error("Timing output write failed");
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "lia-native: " << error.what() << '\n';
        return 2;
    }
}
