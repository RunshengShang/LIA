#pragma once
#include <alignment/search.hpp>
#include <alignment/locus_flat_counts.hpp>
#include <alignment/boundary_intervals.hpp>
#include <alignment/point_context.hpp>
#include <optional>
#include <alignment/optimal_consensus.hpp>
#include <alignment/evidence_filter.hpp>
#include <alignment/protein_splice.hpp>
#include <alignment/splice_cache.hpp>
#include <map>
#include <set>
#include <utility>
#include <future>
#include <atomic>
#include <mutex>
#include <thread>

// Immutable locus-local candidate graph built from FASTA, primary pairs, and coding witnesses.
namespace locus_graph {
using competitive::Point;
struct Config {
    int seed = 15, max_span = 4096, max_imbalance = 128, consensus_tolerance = 225;
    long long cells = 32000000;
    unsigned threads = 1;
};
struct Audit {
    int qs, qe, us, ue;
    bool reverse;
    std::string decision, kind;
    int added = 0, removed = 0;
    double gain = 0;
};
struct Result {
    std::vector<Point> pairs;
    std::map<std::string, long long> counts;
    std::vector<Audit> audit;
};
struct Window {
    int qs, qe, us, ue;
    bool reverse;
    std::vector<Point> old;
};
struct Candidate {
    std::vector<Point> points;
    int protein_job = -1;
    std::string kind;
    int dna_job = -1;
};
inline std::vector<bool> tandem_mask(const std::string& s) {
    // Three complete copies, at least six bases; keep old coordinates in these
    // intervals rather than adjudicating equal sequence with an indel prior.
    std::vector<int> delta(s.size() + 1);
    for (int period = 1; period <= 6; ++period) {
        int start = 0, run = 0;
        for (int i = period; i <= int(s.size()); ++i) {
            if (i < int(s.size()) && competitive::base(s[i]) >= 0 && s[i] == s[i - period]) {
                if (!run)
                    start = i - period;
                ++run;
            } else {
                int length = run + period;
                if (run >= 2 * period && length >= 6) {
                    ++delta[start];
                    --delta[start + length];
                }
                run = 0;
            }
        }
    }
    std::vector<bool> mask(s.size());
    int active = 0;
    for (int i = 0; i < int(s.size()); ++i) {
        active += delta[i];
        mask[i] = active > 0;
    }
    return mask;
}
inline int oriented(const Point& p, int nt) {
    return p.reverse ? nt - 1 - p.t : p.t;
}
inline bool ordered(const std::vector<Point>& ps, bool rev, int nt) {
    int x = -1, u = -1;
    for (auto p : ps) {
        int v = oriented(p, nt);
        if (p.reverse != rev || p.q <= x || v <= u)
            return false;
        x = p.q;
        u = v;
    }
    return true;
}
inline int difference(const std::string& q, const std::string& t, const std::vector<Point>& ps) {
    int result = 0;
    for (auto p : ps)
        result += competitive::base(q[p.q]) < 0 ||
                  q[p.q] != (p.reverse ? competitive::complement(t[p.t]) : t[p.t]);
    return result;
}
inline bool inside(const Point& p, const Window& w, int nt) {
    int u = oriented(p, nt);
    return p.reverse == w.reverse && p.q >= w.qs && p.q < w.qe && u >= w.us && u < w.ue;
}
inline double score(const Window& w, const std::vector<Point>& ps, const std::string& q,
                    const std::string& t) {
    int x = w.qs, u = w.us;
    double result = 0.;
    auto penalty = [](int d) {
        return d <= 0     ? 0.
               : d <= 128 ? 400. + 30. * d
                          : 4240. + 100. * std::log1p(double(d - 128) / 128.);
    };
    for (auto p : ps) {
        result +=
            competitive::substitution(q[p.q], p.reverse ? competitive::complement(t[p.t]) : t[p.t]);
        if (!inside(p, w, t.size()))
            continue;
        int v = oriented(p, t.size());
        int dq = p.q - x, dt = v - u;
        // Disconnected old structural edges receive their own sequence score.
        // They do not impose a nucleotide-level global alignment across the jump.
        if (dq < 0 || dt < 0)
            continue;
        result -= penalty(dq) + penalty(dt);
        x = p.q + 1;
        u = v + 1;
    }
    result -= penalty(w.qe - x) + penalty(w.ue - u);
    return result;
}
inline std::vector<Point> from_alignment(const competitive::Alignment& a, const Window& w, int nt) {
    std::vector<Point> result;
    int x = w.qs, u = w.us;
    for (char op : a.ops) {
        if (op == '=' || op == 'X')
            result.push_back({x, w.reverse ? nt - 1 - u : u, w.reverse});
        if (op != 'D')
            ++x;
        if (op != 'I')
            ++u;
    }
    return result;
}
inline std::vector<Point> supplement(const Window& w, std::vector<Point> candidate, int nt) {
    std::sort(candidate.begin(), candidate.end());
    candidate.erase(std::unique(candidate.begin(), candidate.end()), candidate.end());
    if (!ordered(candidate, w.reverse, nt))
        return {};
    std::set<int> q, t;
    for (auto p : candidate) {
        q.insert(p.q);
        t.insert(p.t);
    }
    // Atomic replacement removes only actual two-axis conflicts. Unrelated
    // inherited branches remain even when their ordering differs from this branch.
    for (auto p : w.old) {
        if (q.count(p.q) || t.count(p.t))
            continue;
        candidate.push_back(p);
        q.insert(p.q);
        t.insert(p.t);
    }
    std::sort(candidate.begin(), candidate.end());
    // The added branch must be ordered (checked above); inherited disjoint
    // structural branches may cross each other. Requiring their entire union to
    // be one chain wrongly rejects valid local recovery beside a rearrangement.
    return candidate;
}
// The caller has validated old as capacity-one and sorted every window.
// Use one invocation-owned stamp buffer; no cache survives input mutation.
class SupplementWorkspace {
    std::vector<std::uint32_t> qmark, tmark;
    std::uint32_t generation = 0;

  public:
    SupplementWorkspace(std::size_t nq, std::size_t nt) : qmark(nq), tmark(nt) {
    }
    std::vector<Point> combine(const Window& w, std::vector<Point> candidate, int nt) {
        if (!std::is_sorted(candidate.begin(), candidate.end()))
            std::sort(candidate.begin(), candidate.end());
        candidate.erase(std::unique(candidate.begin(), candidate.end()), candidate.end());
        if (!ordered(candidate, w.reverse, nt))
            return {};
        if (++generation == 0) {
            std::fill(qmark.begin(), qmark.end(), 0);
            std::fill(tmark.begin(), tmark.end(), 0);
            generation = 1;
        }
        for (auto p : candidate) {
            qmark[p.q] = generation;
            tmark[p.t] = generation;
        }
        std::vector<Point> inherited;
        inherited.reserve(w.old.size());
        // Old pairs cannot conflict with each other. Their uniqueness was proved
        // once at refine entry, so newly inherited pairs need no repeated insertion.
        for (auto p : w.old)
            if (qmark[p.q] != generation && tmark[p.t] != generation)
                inherited.push_back(p);
        std::vector<Point> result;
        result.reserve(candidate.size() + inherited.size());
        std::merge(candidate.begin(), candidate.end(), inherited.begin(), inherited.end(),
                   std::back_inserter(result));
        return result;
    }
};
inline Result refine(const std::string& q, const std::string& t, const std::vector<Point>& input,
                     const std::vector<Point>& coding_required = {}, const Config& cfg = {},
                     const std::vector<competitive::Proposal>* discovered = nullptr) {
    if (q.size() > INT32_MAX || t.size() > INT32_MAX)
        throw std::invalid_argument("Coordinate range");
    const int nq = int(q.size()), nt = int(t.size());
    std::vector<bool> validq(nq), validt(nt);
    for (auto p : input) {
        if (p.q < 0 || p.q >= nq || p.t < 0 || p.t >= nt || validq[p.q] || validt[p.t])
            throw std::invalid_argument("Invalid primary matching");
        validq[p.q] = true;
        validt[p.t] = true;
    }
    competitive::SearchStats search;
    std::future<std::vector<competitive::Proposal>> dna_task;
    if (!discovered && cfg.threads > 1 && competitive::discovery_enabled)
        dna_task =
            std::async(std::launch::async, [&]() { return competitive::discover(q, t, search); });
    // Establish coding evidence before removal-only segmentation. Recognizing
    // it after pruning cannot protect a divergent exon already mistaken for a tail.
    ns_make_tables(1);
    protein_splice::Stats witness_stats;
    protein_splice::Config witness_cfg;
    auto immutable = input;
    if (!std::is_sorted(immutable.begin(), immutable.end()))
        std::sort(immutable.begin(), immutable.end());
    auto witness_jobs = protein_splice::enabled
                            ? protein_splice::jobs(q, t, immutable, witness_cfg, witness_stats)
                            : std::vector<protein_splice::Job>{};
    std::set<Point> prune_witness(coding_required.begin(), coding_required.end());
    int witness_count = 0;
    {
        splice_cache::Screening witness_screening(q, t, immutable);
        PointContextIndex witness_context(immutable, nq, nt);
        for (const auto& j : witness_jobs) {
            if (witness_count++ >= witness_cfg.max_jobs)
                break;
            auto z = witness_screening.coding_signal(j, true);
            if (z.informative >= 8 && z.syn[0] - std::max(z.syn[1], z.syn[2]) >= 3) {
                for (auto p : witness_context.between(j.source_q, j.rev, j.start, j.end))
                    if ((p.reverse != j.rev) == j.trev)
                        prune_witness.insert(p);
            }
        }
    }
    std::vector<Point> prune_required(prune_witness.begin(), prune_witness.end());
    auto filtered = filter_unsupported(q, t, input, coding_required, prune_required);
    std::vector<Point> old = std::move(filtered.pairs);
    std::sort(old.begin(), old.end());
    const int initial_differences = difference(q, t, input);
    std::vector<int> qm(nq, -1), tm(nt, -1);
    for (int i = 0; i < int(old.size()); ++i) {
        auto p = old[i];
        if (p.q < 0 || p.q >= nq || p.t < 0 || p.t >= nt || qm[p.q] >= 0 || tm[p.t] >= 0)
            throw std::invalid_argument("Invalid primary matching");
        qm[p.q] = tm[p.t] = i;
    }
    std::vector<competitive::Anchor> anchors;
    std::vector<bool> required_query(nq);
    // Only immutable old pairs can be removed. Its capacity-one lookup gives
    // exact membership without storing or repeatedly searching another tree.
    for (auto p : coding_required)
        if (p.q >= 0 && p.q < nq && qm[p.q] >= 0 && old[qm[p.q]] == p)
            required_query[p.q] = true;
    {  // Frequency tables and sequence keys are used only to recognize anchors.
        auto qkey = competitive::keys(q, cfg.seed), tkey = competitive::keys(t, cfg.seed);
        lia_locus_counts::Counts qc(qkey), tc(tkey);
        for (std::size_t a = 0; a < old.size();) {
            auto p = old[a];
            if (competitive::base(q[p.q]) < 0 ||
                q[p.q] != (p.reverse ? competitive::complement(t[p.t]) : t[p.t])) {
                ++a;
                continue;
            }
            auto b = a + 1;
            int u = oriented(p, nt);
            while (b < old.size()) {
                auto x = old[b], prior = old[b - 1];
                if (x.reverse != p.reverse || x.q != prior.q + 1 ||
                    oriented(x, nt) != oriented(prior, nt) + 1 || competitive::base(q[x.q]) < 0 ||
                    q[x.q] != (x.reverse ? competitive::complement(t[x.t]) : t[x.t]))
                    break;
                ++b;
            }
            if (b - a >= 16)
                for (auto i = a; i < b; ++i)
                    required_query[old[i].q] = true;
            bool unique = false;
            for (int x = p.q; x + cfg.seed <= old[b - 1].q + 1; ++x) {
                auto key = qkey[x];
                if (key != UINT32_MAX && qc.count(key) == 1 && tc.count(key) == 1) {
                    unique = true;
                    break;
                }
            }
            if (unique)
                anchors.push_back({p.q, old[b - 1].q + 1, u, u + int(b - a), p.reverse});
            a = b;
        }
    }
    Result result;
    auto& counts = result.counts;
    counts["boundary_score_tolerance"] = cfg.consensus_tolerance;
    counts["anchors"] = anchors.size();
    counts["presegmentation_coding_witnesses"] = prune_required.size();
    counts["accepted"] = 0;
    counts["unsupported_removed"] = filtered.removed;
    counts["unsupported_terminal_removed"] = filtered.terminal_removed;
    counts["nucleotide_differences_before"] = initial_differences;
    counts["nucleotide_differences_after_pruning"] = difference(q, t, old);
    std::vector<Window> windows;
    for (std::size_t i = 1; i < anchors.size(); ++i) {
        auto a = anchors[i - 1], b = anchors[i];
        int m = b.qs - a.qe, n = b.us - a.ue;
        if (a.reverse != b.reverse || m <= 0 || n <= 0 || std::max(m, n) > 65536) {
            ++counts["structural_or_open_gap"];
            continue;
        }
        Window w{a.qe, b.qs, a.ue, b.us, a.reverse, {}};
        std::set<int> footprint;
        for (int x = w.qs; x < w.qe; ++x)
            if (qm[x] >= 0)
                footprint.insert(qm[x]);
        for (int u = w.us; u < w.ue; ++u) {
            int y = w.reverse ? nt - 1 - u : u;
            if (tm[y] >= 0)
                footprint.insert(tm[y]);
        }
        for (int index : footprint)
            w.old.push_back(old[index]);
        std::sort(w.old.begin(), w.old.end());
        if (std::max(m, n) > cfg.max_span || std::abs(m - n) > cfg.max_imbalance)
            ++counts["structural_loci"];
        windows.push_back(std::move(w));
    }
    // Window footprints now own their old pairs; the full-axis lookup arrays
    // are no longer read by any downstream generator or selector.
    std::vector<int>().swap(qm);
    std::vector<int>().swap(tm);
    counts["closed_loci"] = windows.size();
    auto maskq = tandem_mask(q), maskt = tandem_mask(t);
    std::vector<std::vector<Candidate>> pool(windows.size());
    // All generators see exactly the same immutable input, before selection.
    ns_make_tables(1);
    protein_splice::Stats protein;
    protein_splice::Config pc;
    std::vector<protein_splice::Job> jobs;
    if (protein_splice::enabled) {
        // Both configurations are default-constructed. Reuse only if pruning left
        // the entire immutable matching unchanged, including strand and order.
        if (old == immutable) {
            jobs = std::move(witness_jobs);
            protein.orfs = witness_stats.orfs;
            protein.anchored = witness_stats.anchored;
        } else
            jobs = protein_splice::jobs(q, t, old, pc, protein);
    }
    std::vector<protein_splice::Proposal> proteins;
    // Retain established translated anchor runs. These are derived from current
    // sequence pairs, not supplied CDS intervals; alternative ORFs cannot displace
    // a coherent existing anchor merely by increasing their aggregate score.
    int witnessed_jobs = 0;
    for (const auto& j : jobs) {
        if (witnessed_jobs++ >= pc.max_jobs)
            break;
        int slen = j.source_q ? nq : nt, tlen = j.source_q ? nt : nq;
        for (int a = j.anchor; a < j.anchor_end; ++a)
            for (int k = 0; k < 3; ++k) {
                int x = j.start + 3 * a + k, y = j.ganchor + 3 * (a - j.anchor) + k;
                if (j.rev)
                    x = slen - 1 - x;
                if (j.trev)
                    y = tlen - 1 - y;
                Point point =
                    j.source_q ? Point{x, y, j.rev != j.trev} : Point{y, x, j.rev != j.trev};
                if (!std::binary_search(old.begin(), old.end(), point))
                    throw std::logic_error("Coding anchor absent from immutable input");
                counts["coding_anchor_pairs"] += !required_query[point.q];
                required_query[point.q] = true;
            }
    }
    protein_splice::OrientedSequences oriented_cache(q, t);
    const auto& tr = oriented_cache.tr;
    const auto& qr = oriented_cache.qr;
    const std::size_t protein_count = std::min(jobs.size(), std::size_t(pc.max_jobs));
    auto target_for = [&](const protein_splice::Job& j) -> const std::string& {
        return j.source_q ? (j.trev ? tr : t) : (j.trev ? qr : q);
    };
    // The miniprot calls are independent only when every scheduled flank fits
    // the shared cell budget. Otherwise keep the sequential budget decisions.
    auto flank_cost = [&](const protein_splice::Job& j, const std::string& target, bool left) {
        int a0 = left ? std::max(0, j.anchor - pc.max_aa) : j.anchor_end;
        int a1 = left ? j.anchor : std::min(int(j.peptide.size()), j.anchor_end + pc.max_aa);
        int g0 =
            left ? std::max(0, j.ganchor - pc.flank) : j.ganchor + (j.anchor_end - j.anchor) * 3;
        int g1 = left ? j.ganchor : std::min(int(target.size()), g0 + pc.flank);
        return a1 - a0 < 4 || g1 - g0 < 3 ? 0LL : 2LL * (g1 - g0) * (a1 - a0);
    };
    long long independent_cost = 0;
    for (std::size_t i = 0; i < protein_count; ++i) {
        const auto& j = jobs[i];
        const auto& target = target_for(j);
        independent_cost += flank_cost(j, target, true) + flank_cost(j, target, false);
    }
    if (cfg.threads > 1 && protein_count > 1 && independent_cost <= pc.cells) {
        std::vector<protein_splice::Proposal> ready(protein_count);
        std::vector<protein_splice::Stats> local(protein_count);
        std::atomic<std::size_t> next{0};
        std::exception_ptr failure;
        std::mutex failure_mutex;
        auto worker = [&]() {
            for (;;) {
                auto i = next.fetch_add(1);
                if (i >= protein_count)
                    return;
                try {
                    ready[i] =
                        protein_splice::align_job(jobs[i], q, t, target_for(jobs[i]), pc, local[i]);
                } catch (...) {
                    std::lock_guard<std::mutex> lock(failure_mutex);
                    if (!failure)
                        failure = std::current_exception();
                    return;
                }
            }
        };
        std::vector<std::thread> workers;
        for (std::size_t i = 1; i < std::min<std::size_t>(cfg.threads, protein_count); ++i)
            workers.emplace_back(worker);
        worker();
        for (auto& thread : workers)
            thread.join();
        if (failure)
            std::rethrow_exception(failure);
        for (std::size_t i = 0; i < protein_count; ++i) {
            ++protein.jobs;
            protein.cells += local[i].cells;
            protein.subcodon_flanks += local[i].subcodon_flanks;
            protein.budget_rejects += local[i].budget_rejects;
            auto& p = ready[i];
            if (p.pairs.size() > std::size_t(jobs[i].support * 3 + 9) && p.frameshifts <= 2)
                proteins.push_back(std::move(p));
        }
    } else
        for (const auto& j : jobs) {
            if (protein.jobs >= pc.max_jobs)
                break;
            ++protein.jobs;
            auto p = protein_splice::align_job(j, q, t, target_for(j), pc, protein);
            if (p.pairs.size() > std::size_t(j.support * 3 + 9) && p.frameshifts <= 2)
                proteins.push_back(std::move(p));
        }
    auto fresh = discovered ? std::vector<competitive::Proposal>{}
                            : (dna_task.valid() ? dna_task.get()
                                                : (competitive::discovery_enabled
                                                       ? competitive::discover(q, t, search)
                                                       : std::vector<competitive::Proposal>{}));
    const auto& dna = discovered ? *discovered : fresh;
    counts["reused_dna_proposals"] = discovered ? dna.size() : 0;
    counts["dna_proposals"] = dna.size();
    counts["dna_search_cells"] = search.cells;
    counts["dna_search_truncated"] = search.truncated;
    if (std::getenv("LIA_LOCUS_TRACE")) {
        for (int i = 0; i < int(dna.size()); ++i) {
            std::cerr << "POOL DNA " << i;
            for (auto p : dna[i].points)
                std::cerr << " " << p.q << ":" << p.t << ":" << p.reverse;
            std::cerr << "\n";
        }
        for (int i = 0; i < int(proteins.size()); ++i) {
            std::cerr << "POOL CODING " << i;
            for (auto p : proteins[i].pairs)
                std::cerr << " " << p.q << ":" << p.t << ":" << p.reverse;
            std::cerr << "\n";
        }
    }
    counts["protein_jobs"] = protein.jobs;
    counts["protein_proposals"] = proteins.size();
    counts["protein_cells"] = protein.cells;
    counts["protein_budget_rejected"] = protein.budget_rejects;
    auto distribute = [&](const std::vector<Point>& points, int job, const std::string& kind,
                          int dna_id = -1) {
        // Windows are disjoint on query; assign by binary search, then require the
        // corresponding target corridor too. Opposite/remote copies cannot donate.
        std::map<int, std::vector<Point>> parts;
        for (auto p : points) {
            auto it = std::upper_bound(windows.begin(), windows.end(), p.q,
                                       [](int x, const Window& w) { return x < w.qs; });
            if (it == windows.begin())
                continue;
            --it;
            if (p.q >= it->qe || p.reverse != it->reverse)
                continue;
            int u = oriented(p, nt);
            if (u < it->us || u >= it->ue) {
                ++counts["outside_locus_proposal_pairs"];
                continue;
            }
            parts[int(it - windows.begin())].push_back(p);
        }
        for (auto& [index, ps] : parts)
            pool[index].push_back({std::move(ps), job, kind, dna_id});
    };
    for (int i = 0; i < int(dna.size()); ++i)
        distribute(dna[i].points, -1, "dna_seed", i);
    for (int i = 0; i < int(proteins.size()); ++i)
        distribute(proteins[i].pairs, i, "coding");
    std::vector<int> mapping(nq, -1), workowner(nt, -1);
    std::vector<bool> reverse(nq);
    std::map<int, std::set<Point>> dna_consensus, dna_stable;
    std::vector<std::optional<BoundaryIntervals>> dna_boundaries(dna.size());
    struct ProteinContext {
        std::vector<Point> before;
        protein_splice::CodingSignal signal;
        std::optional<double> score;
    };
    std::vector<std::optional<ProteinContext>> protein_contexts(proteins.size());
    PointContextIndex context_index(old, nq, nt);
    std::set<int> consensus_unavailable;
    SupplementWorkspace supplementation(nq, nt);
    for (auto p : old) {
        mapping[p.q] = p.t;
        reverse[p.q] = p.reverse;
        workowner[p.t] = p.q;
    }
    for (std::size_t i = 0; i < windows.size(); ++i) {
        auto& w = windows[i];
        int m = w.qe - w.qs, n = w.ue - w.us;
        competitive::Config ac;
        ac.max_span = cfg.max_span;
        ac.cell_budget = cfg.cells - counts["local_cells"];
        bool small = std::max(m, n) <= cfg.max_span && std::abs(m - n) <= cfg.max_imbalance;
        std::set<std::pair<int, int>> consensus, stable;
        bool have_consensus = false;
        if (small && ac.cell_budget > 0) {
            const auto qs = q.substr(w.qs, m), ts = (w.reverse ? tr : t).substr(w.us, n);
            long long cost = (m + 1LL) * (2 * (ac.band + std::abs(m - n)) + 1);
            competitive::Alignment a;
            if (counts["consensus_cells"] + cost <= cfg.cells) {
                stable = mandatory_pairs(qs, ts, ac, cfg.consensus_tolerance, nullptr, &consensus,
                                         cost <= ac.cell_budget ? &a : nullptr);
                counts["consensus_cells"] += cost;
                have_consensus = true;
            } else {
                ++counts["consensus_budget_rejected"];
                a = competitive::align(qs, ts, ac);
            }
            counts["local_cells"] += a.cells;
            if (a.completed)
                pool[i].push_back({from_alignment(a, w, nt), -1, "closed_affine"});
            else
                ++counts["local_budget_rejected"];
        } else if (small)
            ++counts["local_budget_rejected"];
        double oldscore = score(w, w.old, q, t);
        struct Edit {
            std::vector<Point> removed, added;
            double gain;
            std::string kind;
            int qs, qe, us, ue, delta;
        };
        std::vector<Edit> edits;
        std::vector<Point> best;
        std::string best_kind = "compatible_chain";
        double best_gain = 0.;
        int best_added = 0, best_removed = 0;
        std::set<std::pair<int, std::vector<Point>>> seen;
        for (auto& raw : pool[i]) {
            auto trace = [&](const std::string& reason) {
                if (std::getenv("LIA_LOCUS_DECISIONS"))
                    std::cerr << "DECISION " << w.qs << " " << w.qe << " " << raw.kind << " "
                              << raw.dna_job << " " << raw.protein_job << " " << reason << "\n";
            };
            // These sources can only reproduce the immutable old window. In the
            // DNA case skip only when this window's consensus is already charged, so
            // lazy source-consensus budgets and rejection counters stay unchanged.
            if ((raw.protein_job >= 0 || have_consensus) &&
                std::all_of(raw.points.begin(), raw.points.end(), [&](auto p) {
                    return std::binary_search(w.old.begin(), w.old.end(), p);
                }))
                continue;
            auto proposed = raw.points;
            auto scoring_next = supplementation.combine(w, raw.points, nt);
            if (scoring_next.empty())
                continue;
            // A short indel has a coordinate boundary that is sensitive to nearby SNPs.
            // Within one indel-length of it, use the one-column score-perturbation test
            // (-125..100 HOXD70). Structural gaps use the exact path consensus instead.
            BoundaryIntervals local_boundary;
            const BoundaryIntervals* boundary_query = &local_boundary;
            if (raw.protein_job < 0) {
                if (raw.dna_job >= 0) {
                    auto& cache = dna_boundaries[raw.dna_job];
                    if (!cache)
                        cache.emplace(dna[raw.dna_job].points, nq, nt);
                    boundary_query = &*cache;
                } else
                    local_boundary = BoundaryIntervals(raw.points, nq, nt);
            }
            if (raw.protein_job < 0) {
                if (!have_consensus && raw.dna_job < 0)
                    continue;
                if (!have_consensus && !dna_consensus.count(raw.dna_job) &&
                    !consensus_unavailable.count(raw.dna_job)) {
                    const auto& ps = dna[raw.dna_job].points;
                    int qs = ps.front().q, qe = ps.back().q + 1, us = oriented(ps.front(), nt),
                        ue = oriented(ps.back(), nt) + 1;
                    int mm = qe - qs, nn = ue - us;
                    long long cost = (mm + 1LL) * (2 * (ac.band + std::abs(mm - nn)) + 1);
                    if (mm > 4096 || nn > 4096 || mm <= 0 || nn <= 0 ||
                        counts["consensus_cells"] + cost > cfg.cells)
                        consensus_unavailable.insert(raw.dna_job);
                    else {
                        std::set<std::pair<int, int>> local;
                        auto robust = mandatory_pairs(q.substr(qs, mm),
                                                      (ps.front().reverse ? tr : t).substr(us, nn),
                                                      ac, cfg.consensus_tolerance, nullptr, &local);
                        counts["consensus_cells"] += cost;
                        auto& stable_cache = dna_stable[raw.dna_job];
                        for (auto [x, y] : robust)
                            stable_cache.insert({qs + x,
                                                 ps.front().reverse ? nt - 1 - us - y : us + y,
                                                 ps.front().reverse});
                        auto& cache = dna_consensus[raw.dna_job];
                        for (auto [x, y] : local)
                            cache.insert({qs + x, ps.front().reverse ? nt - 1 - us - y : us + y,
                                          ps.front().reverse});
                    }
                }
                if (!have_consensus && consensus_unavailable.count(raw.dna_job)) {
                    ++counts["consensus_budget_rejected"];
                    continue;
                }
                proposed.erase(
                    std::remove_if(
                        proposed.begin(), proposed.end(),
                        [&](auto p) {
                            if (std::binary_search(w.old.begin(), w.old.end(), p))
                                return false;
                            bool ambiguous =
                                have_consensus
                                    ? !consensus.count({p.q - w.qs, oriented(p, nt) - w.us})
                                    : !dna_consensus.at(raw.dna_job).count(p);
                            if (boundary_query->contains(p.q))
                                ambiguous =
                                    ambiguous ||
                                    (have_consensus
                                         ? !stable.count({p.q - w.qs, oriented(p, nt) - w.us})
                                         : !dna_stable.at(raw.dna_job).count(p));
                            ambiguous = ambiguous || maskq[p.q] || maskt[p.t];
                            counts["ambiguous_dna_columns"] += ambiguous;
                            return ambiguous;
                        }),
                    proposed.end());
            }
            auto next = raw.protein_job >= 0 ? scoring_next
                                             : supplementation.combine(w, std::move(proposed), nt);
            if (next.empty() || next == w.old || !seen.insert({raw.protein_job, next}).second)
                continue;
            std::vector<Point> removed, added;
            std::set_difference(w.old.begin(), w.old.end(), next.begin(), next.end(),
                                std::back_inserter(removed));
            std::set_difference(next.begin(), next.end(), w.old.begin(), w.old.end(),
                                std::back_inserter(added));
            bool blocked = false;
            for (auto p : removed)
                blocked |= required_query[p.q];
            if (blocked) {
                trace("protected");
                ++counts["rejected_protected_pair"];
                continue;
            }
            // Low-complexity *new* relations remain ambiguous. Low-complexity old
            // occupancy is not itself evidence that a conflicting new unique locus is wrong.
            bool repetitive = false;
            for (auto p : added)
                repetitive |= maskq[p.q] || maskt[p.t];
            if (repetitive && raw.protein_job < 0) {
                ++counts["rejected_repeat_ambiguity"];
                continue;
            }
            // Score the latent path before confidence masking. An unreported column
            // is uncertainty, not evidence for an extra biological gap.
            double newscore = score(w, scoring_next, q, t), gain = (newscore - oldscore) / 100.;
            if (raw.protein_job < 0) {
                if (small && scoring_next.size() < w.old.size()) {
                    ++counts["rejected_dna_capacity_loss"];
                    continue;
                }
                if (gain <= 1. || newscore < 0) {
                    trace("score");
                    ++counts["rejected_dna_score"];
                    continue;
                }
            } else {
                const auto& p = proteins[raw.protein_job];
                // Score complete locus alternatives in the same inferred coding frame.
                // Flanking context outside this locus is identical in both alternatives.
                auto& context = protein_contexts[raw.protein_job];
                if (!context) {
                    ProteinContext cached;
                    cached.before =
                        context_index.between(p.job.source_q, p.job.rev, p.job.start, p.job.end);
                    cached.signal =
                        protein_splice::coding_signal(cached.before, p.job, q, t, &oriented_cache);
                    context = std::move(cached);
                }
                const auto& before_context = context->before;
                std::vector<Point> after_context;
                after_context.reserve(before_context.size() + next.size());
                for (auto x : before_context)
                    if (x.q < w.qs || x.q >= w.qe)
                        after_context.push_back(x);
                after_context.insert(after_context.end(), next.begin(), next.end());
                const auto& bs = context->signal;
                auto as =
                    protein_splice::coding_signal(after_context, p.job, q, t, &oriented_cache);
                if (as.informative < 8 || as.syn[0] - std::max(as.syn[1], as.syn[2]) < 3 ||
                    as.identical < bs.identical || as.coherent <= bs.coherent) {
                    ++counts["rejected_coding_phase"];
                    continue;
                }
                if (!context->score)
                    context->score = protein_splice::relation_score(before_context, p.job, q, t,
                                                                    &oriented_cache);
                double coding_gain =
                    protein_splice::relation_score(after_context, p.job, q, t, &oriented_cache) -
                    *context->score;
                if (coding_gain < 20) {
                    ++counts["rejected_coding_score"];
                    continue;
                }
                // Coding evidence qualifies a proposal but has a different score scale.
                // All alternatives compete by the same DNA/structural objective; summing
                // protein units into DNA units can let an incidental ORF steal an exon.
                trace("coding_qualified dna_gain=" + std::to_string(gain) +
                      " coding_gain=" + std::to_string(coding_gain));
            }
            if (gain <= 0)
                continue;
            int qs = INT32_MAX, qe = -1, us = INT32_MAX, ue = -1;
            std::vector<Point> latent_changed;
            std::set_symmetric_difference(w.old.begin(), w.old.end(), scoring_next.begin(),
                                          scoring_next.end(), std::back_inserter(latent_changed));
            for (const auto* part : {&removed, &added, &latent_changed})
                for (auto p : *part) {
                    int u = w.reverse ? nt - 1 - p.t : p.t;
                    qs = std::min(qs, p.q);
                    qe = std::max(qe, p.q + 1);
                    us = std::min(us, u);
                    ue = std::max(ue, u + 1);
                }
            trace("eligible gain=" + std::to_string(gain) + " q=" + std::to_string(qs) + ":" +
                  std::to_string(qe) + " t=" + std::to_string(us) + ":" + std::to_string(ue));
            edits.push_back({removed, added, gain, raw.kind, qs, qe, us, ue,
                             difference(q, t, added) - difference(q, t, removed)});
        }
        if (edits.empty())
            continue;
        // Nodes contain only edits, not whole-locus alternative copies. Two nodes
        // can share unchanged anchors yet coexist if their changed footprints are
        // disjoint and ordered on both sequence axes.
        std::stable_sort(edits.begin(), edits.end(), [](const Edit& a, const Edit& b) {
            return std::tie(a.qe, a.qs, a.ue, a.us) < std::tie(b.qe, b.qs, b.ue, b.us);
        });
        std::vector<double> dp(edits.size());
        std::vector<int> previous(edits.size(), -1);
        int terminal = 0;
        for (int a = 0; a < int(edits.size()); ++a) {
            dp[a] = edits[a].gain;
            for (int b = 0; b < a; ++b) {
                ++counts["edit_graph_edges_tested"];
                if (edits[b].qe <= edits[a].qs && edits[b].ue <= edits[a].us &&
                    dp[b] + edits[a].gain > dp[a]) {
                    dp[a] = dp[b] + edits[a].gain;
                    previous[a] = b;
                }
            }
            if (dp[a] > dp[terminal])
                terminal = a;
        }
        std::vector<int> chain;
        for (int a = terminal; a >= 0; a = previous[a])
            chain.push_back(a);
        std::reverse(chain.begin(), chain.end());
        // Nucleotide substitutions are expected under evolution. They are reported
        // separately from incorrect homology and are never a selection budget.
        if (chain.empty())
            continue;
        std::set<Point> composed(w.old.begin(), w.old.end());
        for (int a : chain) {
            for (auto p : edits[a].removed)
                if (!composed.erase(p))
                    throw std::logic_error("Edit graph removed unavailable edge");
            composed.insert(edits[a].added.begin(), edits[a].added.end());
            best_gain += edits[a].gain;
            best_added += edits[a].added.size();
            best_removed += edits[a].removed.size();
        }
        best.assign(composed.begin(), composed.end());
        std::set<int> cq, ct;
        for (auto p : best) {
            if (!cq.insert(p.q).second || !ct.insert(p.t).second)
                throw std::logic_error("Composed locus violates capacity");
        }
        if (best.empty())
            continue;
        // Overlapping conflict components share immutable input. A later component
        // must still see that exact input; never overwrite an earlier accepted edit.
        bool stale = false;
        std::set<int> owned;
        for (auto p : w.old) {
            owned.insert(p.q);
            if (mapping[p.q] != p.t || reverse[p.q] != p.reverse)
                stale = true;
        }
        for (auto p : best) {
            if (workowner[p.t] >= 0 && !owned.count(workowner[p.t]))
                stale = true;
            if (mapping[p.q] >= 0 && !owned.count(p.q))
                stale = true;
        }
        if (stale) {
            ++counts["dependent_component_skipped"];
            result.audit.push_back({w.qs, w.qe, w.us, w.ue, w.reverse, "stale_component", best_kind,
                                    best_added, best_removed, best_gain});
            continue;
        }
        counts["accepted_edit_nodes"] += chain.size();
        for (int a : chain)
            ++counts["accepted_node_" + edits[a].kind];
        for (auto p : w.old) {
            mapping[p.q] = -1;
            workowner[p.t] = -1;
        }
        for (auto p : best) {
            mapping[p.q] = p.t;
            reverse[p.q] = p.reverse;
            workowner[p.t] = p.q;
        }
        ++counts["accepted"];
        ++counts["accepted_" + best_kind];
        counts["added"] += best_added;
        counts["removed"] += best_removed;
        result.audit.push_back({w.qs, w.qe, w.us, w.ue, w.reverse, "accepted", best_kind,
                                best_added, best_removed, best_gain});
    }
    std::vector<int> check(nt, -1);
    for (int x = 0; x < nq; ++x)
        if (mapping[x] >= 0) {
            if (check[mapping[x]] >= 0)
                throw std::logic_error("Locus graph violates target capacity");
            check[mapping[x]] = x;
            result.pairs.push_back({x, mapping[x], reverse[x]});
        }
    counts["nucleotide_differences_after"] = difference(q, t, result.pairs);
    return result;
}
}  // namespace locus_graph
