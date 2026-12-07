#pragma once
namespace standalone {
inline std::string protein_global(std::string_view q, std::string_view t) {
    // Spaced-witness intervals have at most 64 residues per axis. Keep the
    // exact diagonal > deletion > insertion tie order, with no per-row heap.
    // Callers still charge the identical logical DP budget before entering.
    if (q.size() <= 64 && t.size() <= 64) {
        if (q == t)
            return std::string(q.size(), '=');
        const int m = int(q.size()), n = int(t.size());
        std::array<std::array<int, 65>, 2> scores;
        int* previous = scores[0].data();
        int* next = scores[1].data();
        std::array<char, 65 * 65> trace;
        for (int j = 0; j <= n; ++j) {
            previous[j] = -4 * j;
            if (j)
                trace[j] = 'D';
        }
        for (int i = 1; i <= m; ++i) {
            next[0] = -4 * i;
            trace[i * 65] = 'I';
            for (int j = 1; j <= n; ++j) {
                char op = q[i - 1] == t[j - 1] ? '=' : 'X';
                int best = previous[j - 1] + (op == '=' ? 3 : -2);
                if (next[j - 1] - 4 > best) {
                    best = next[j - 1] - 4;
                    op = 'D';
                }
                if (previous[j] - 4 > best) {
                    best = previous[j] - 4;
                    op = 'I';
                }
                next[j] = best;
                trace[i * 65 + j] = op;
            }
            std::swap(previous, next);
        }
        std::array<char, 128> backwards;
        int i = m, j = n, k = 0;
        while (i || j) {
            char op = trace[i * 65 + j];
            backwards[k++] = op;
            i -= op != 'D';
            j -= op != 'I';
        }
        std::string out(k, char(0));
        for (int z = 0; z < k; ++z)
            out[z] = backwards[k - 1 - z];
        return out;
    }

    std::size_t m = q.size(), n = t.size();
    std::vector<i64> prev(n + 1), next(n + 1);
    std::vector<char> trace((m + 1) * (n + 1));
    for (std::size_t j = 0; j <= n; ++j) {
        prev[j] = -4 * i64(j);
        if (j)
            trace[j] = 'D';
    }
    for (std::size_t i = 1; i <= m; ++i) {
        next[0] = -4 * i64(i);
        trace[i * (n + 1)] = 'I';
        for (std::size_t j = 1; j <= n; ++j) {
            char op = q[i - 1] == t[j - 1] ? '=' : 'X';
            i64 best = prev[j - 1] + (op == '=' ? 3 : -2);
            if (next[j - 1] - 4 > best) {
                best = next[j - 1] - 4;
                op = 'D';
            }
            if (prev[j] - 4 > best) {
                best = prev[j] - 4;
                op = 'I';
            }
            next[j] = best;
            trace[i * (n + 1) + j] = op;
        }
        prev.swap(next);
    }
    std::string out;
    while (m || n) {
        char op = trace[m * (t.size() + 1) + n];
        out += op;
        m -= op != 'D';
        n -= op != 'I';
    }
    std::reverse(out.begin(), out.end());
    return out;
}
struct Core {
    std::string ops;
    bool barrier = false, missing = false;
};
inline Core sensitive_core(Codons& codons, const Proposal& p, Budget& work, bool near) {
    Core result;
    if (!near) {
        for (i64 offset = 0; offset < p.qe - p.qs; offset += 3) {
            Codon q{}, t{};
            bool qok = get(codons, 0, p.a, p.qs + offset, work, q),
                 tok = get(codons, 1, p.b, p.ts + offset, work, t);
            if (!qok || !tok || !q.amino || !t.amino || q.amino == '*' || t.amino == '*') {
                result.barrier = true;
                result.missing = !qok || !tok;
                return result;
            }
            result.ops += q.amino == t.amino ? '=' : 'X';
        }
        return result;
    }
    std::string values[2];
    for (int axis = 0; axis < 2; ++axis) {
        int strand = axis ? p.b : p.a;
        i64 lo = axis ? p.ts : p.qs, hi = axis ? p.te : p.qe;
        for (auto pos = lo; pos < hi; pos += 3) {
            Codon c{};
            if (!get(codons, axis, strand, pos, work, c))
                return {{}, true, true};
            if (!c.amino || c.amino == '*')
                return {{}, true, false};
            values[axis] += c.amino;
        }
    }
    const auto& q = values[0];
    const auto& t = values[1];
    std::vector<std::pair<i64, i64>> points;
    static const int shapes[2][4] = {{0, 1, 3, 6}, {0, 2, 4, 6}};
    for (auto h : {p.left, p.right})
        for (int offset : shapes[h.key >> 20])
            points.push_back({(h.q - p.qs) / 3 + offset, (h.t - p.ts) / 3 + offset});
    require(points.front() == std::pair<i64, i64>{0, 0} &&
                points.back() == std::pair<i64, i64>{i64(q.size()) - 1, i64(t.size()) - 1},
            "Witness endpoints must bound the core");
    i64 qi = 0, tj = 0;
    for (auto [i, j] : points) {
        require(i >= qi && j >= tj && i < i64(q.size()) && j < i64(t.size()),
                "Inconsistent witness order");
        if (!work.charge("protein_core_witness_checks"))
            return {{}, true, true};
        require(q[i] == t[j], "Spaced witness residue does not match translation");
        if (!work.charge("protein_core_dp_cells", (i - qi + 1) * (j - tj + 1)))
            return {{}, true, true};
        result.ops += protein_global(std::string_view(q).substr(qi, i - qi),
                                     std::string_view(t).substr(tj, j - tj));
        result.ops += '=';
        qi = i + 1;
        tj = j + 1;
    }
    return result;
}
struct Flank {
    i64 direction, admitted, grant, used;
    bool bound, touched, projection_failed;
};
struct SensitiveAudit {
    Proposal corridor;
    i64 grant, used = 0;
    std::string status;
    std::vector<Flank> flanks;
    std::optional<TerminalPath> path;
    lia_native::Evidence evidence;
};
struct SensitiveResult {
    std::map<std::string, i64> counts, breakdown;
    std::vector<TerminalPath> paths;
    std::vector<SensitiveAudit> audit;
    bool near, partial;
};
inline SensitiveResult sensitive_refine(const std::string& query, const std::string& target,
                                        const PairIndex& index, const Geometry& geometry, bool near,
                                        bool capture_audit = true) {
    // Frontend jobs run on separate threads and often use normalized copies.
    // The outer thread's FASTA memo cannot own these views. Reuse identical
    // evidence locally, while respecting an already matching outer scope.
    std::optional<lia_native::EvidenceMemo> local_evidence;
    if (!lia_native::EvidenceMemo::active || !lia_native::EvidenceMemo::active->owns(query, target))
        local_evidence.emplace(query, target);
    SensitiveResult result;
    result.near = near;
    auto& counts = result.counts;
    int x = 0;
    for (auto key : {"short_words", "long_words", "shared_words"})
        counts[key] = index.stats[x++];
    x = 0;
    for (auto key : {"frequency_excluded_pairs", "hit_pairs", "hit_budget_excluded_pairs",
                     "geometry_checks", "unvisited_geometry_groups", "raw_corridors",
                     "duplicate_corridors", "corridor_cap_excluded"})
        counts[key] = geometry.counts[x++];
    for (auto key : {"projected_candidates", "accepted_candidates", "rejected_candidates",
                     "barrier_rejected", "budget_incomplete", "duplicate_paths", "budget_unvisited",
                     "flanks_radius_budget_bound", "flanks_grant_touched",
                     "flanks_projection_budget_failed", "terminal_motif_nucleotide_reads"})
        counts[key] = 0;
    counts["proposed_corridors"] = geometry.proposals.size();
    Codons codons(query.data(), query.size(), target.data(), target.size());
    Budget work{20000000};
    lia_native::GammaCache gamma;
    using Identity = std::tuple<i64, i64, i64, i64, bool, std::string>;
    std::set<Identity> seen;
    for (std::size_t i = 0; i < geometry.proposals.size(); ++i) {
        if (work.used >= work.limit) {
            counts["budget_unvisited"] = geometry.proposals.size() - i;
            break;
        }
        const auto& p = geometry.proposals[i];
        Budget local{(work.limit - work.used) / i64(geometry.proposals.size() - i)};
        SensitiveAudit row{p, local.limit, 0, {}, {}, {}, {}};
        i64 qs = p.qs, qe = p.qe, ts = p.ts, te = p.te;
        auto core = sensitive_core(codons, p, local, near);
        if (core.barrier) {
            row.status = core.missing ? "core_budget_incomplete" : "translation_barrier";
            ++counts[core.missing ? "budget_incomplete" : "barrier_rejected"];
        } else {
            auto nt = project(codons, p.a, p.b, qs, ts, core.ops, local);
            if (!nt) {
                row.status = "projection_budget";
                ++counts["budget_incomplete"];
            } else {
                std::string pieces[2], protein[2];
                i64 score = 0;
                for (char c : core.ops)
                    score += c == '=' ? 3 : c == 'X' ? -2 : -4;
                for (int direction : {-1, 1}) {
                    Budget extension{(local.limit - local.used) / 3};
                    i64 admitted = std::min<i64>(256, std::max<i64>(0, extension.limit / 25));
                    Flank flank{direction, admitted, extension.limit, 0, admitted < 256,
                                false,     false};
                    counts["flanks_radius_budget_bound"] += flank.bound;
                    auto [extra, gain] =
                        fast::extend_fast(codons, p.a, p.b, direction == -1 ? qs : qe,
                                          direction == -1 ? ts : te, direction, extension);
                    flank.used = extension.used;
                    flank.touched = extension.used >= extension.limit;
                    counts["flanks_grant_touched"] += flank.touched;
                    local.add(extension);
                    i64 dq = 3 * std::count_if(extra.begin(), extra.end(),
                                               [](char c) { return c != 'D'; }),
                        dt = 3 * std::count_if(extra.begin(), extra.end(),
                                               [](char c) { return c != 'I'; });
                    if (direction == -1)
                        std::reverse(extra.begin(), extra.end());
                    auto projected = project(codons, p.a, p.b, direction == -1 ? qs - dq : qe,
                                             direction == -1 ? ts - dt : te, extra, local);
                    flank.projection_failed = !projected;
                    counts["flanks_projection_budget_failed"] += flank.projection_failed;
                    if (capture_audit)
                        row.flanks.push_back(flank);
                    if (projected) {
                        pieces[direction == 1] = *projected;
                        protein[direction == 1] = extra;
                        score += gain;
                        if (direction == -1) {
                            qs -= dq;
                            ts -= dt;
                        } else {
                            qe += dq;
                            te += dt;
                        }
                    }
                }
                auto operations = pieces[0] + *nt + pieces[1];
                if (p.a)
                    std::reverse(operations.begin(), operations.end());
                ProteinPath path{};
                std::ostringstream id;
                id << (near ? "near-aa-" : "sensitive-aa-") << std::setfill('0') << std::setw(5)
                   << i;
                path.id = id.str();
                path.qs = p.a ? i64(query.size()) - qe : qs;
                path.qe = p.a ? i64(query.size()) - qs : qe;
                path.ts = p.b ? i64(target.size()) - te : ts;
                path.te = p.b ? i64(target.size()) - ts : te;
                path.a = p.a;
                path.b = p.b;
                path.qf = p.qf;
                path.tf = p.tf;
                path.cigar = cigar(operations);
                path.protein_cigar = cigar(protein[0] + core.ops + protein[1]);
                path.score = score;
                path.sensitive = true;
                auto motif = terminal_motifs(query, target, {path});
                counts["terminal_motif_nucleotide_reads"] += motif.counts[4];
                auto candidate = std::move(motif.paths.front());
                const auto& c = candidate.path;
                Identity identity{c.qs, c.qe, c.ts, c.te, c.a != c.b, c.cigar};
                lia_native::Path score_path{c.qs, c.qe, c.ts, c.te, c.a != c.b, c.cigar};
                row.evidence = lia_native::score_evidence(query, target, score_path, gamma);
                if (capture_audit)
                    row.path = candidate;
                ++counts["projected_candidates"];
                if (!row.evidence.valid || row.evidence.weighted < std::log(100.)) {
                    row.status = "sequence_evidence_rejected";
                    ++counts["rejected_candidates"];
                } else if (!seen.insert(identity).second) {
                    row.status = "duplicate_path";
                    ++counts["duplicate_paths"];
                } else {
                    row.status = "accepted_candidate_not_orthology";
                    result.paths.push_back(std::move(candidate));
                    ++counts["accepted_candidates"];
                }
            }
        }
        row.used = local.used;
        if (capture_audit)
            result.audit.push_back(std::move(row));
        work.add(local);
    }
    counts["work_used"] = work.used;
    counts["work_limit"] = work.limit;
    result.breakdown = work.counts;
    result.partial = counts["geometry_checks"] >= 2000000;
    for (auto key :
         {"hit_budget_excluded_pairs", "unvisited_geometry_groups", "corridor_cap_excluded",
          "budget_unvisited", "budget_incomplete", "flanks_radius_budget_bound",
          "flanks_grant_touched", "flanks_projection_budget_failed"})
        result.partial = result.partial || counts[key];
    return result;
}
inline void sensitive_json(Json& j, const SensitiveResult& r) {
    j.object();
    j.string("schema_version", r.near ? "near-diagonal-AA-indexed-1" : "sensitive-AA-geometric-1");
    j.number("instrumentation_version", 2);
    j.string("work_scope", "max_total_work counts codon access, DP, projection only; motif reads "
                           "additional, index/sort/evidence/selection separate");
    j.key("parameters");
    j.object();
    j.number("max_occurrences", 128);
    j.number("max_hit_pairs", 1000000);
    j.number("max_geometry_checks", 2000000);
    j.number("max_corridors", 4096);
    j.number("max_witness_distance_aa", 64);
    j.number("max_total_work", 20000000);
    j.number("radius_codons", 256);
    j.number("band", 8);
    j.number("xdrop", 20);
    j.key("shapes");
    j.array();
    for (auto shape : {std::array<int, 4>{0, 1, 3, 6}, std::array<int, 4>{0, 2, 4, 6}}) {
        j.array();
        for (int p : shape)
            j.number(p);
        j.end();
    }
    j.end();
    j.number("span", 7);
    j.end();
    j.string("status", r.partial ? "partial_search" : "bounded_search_completed");
    j.key("counts");
    j.object();
    for (const auto& [k, v] : r.counts)
        j.number(k, v);
    j.key("work_breakdown");
    j.object();
    for (const auto& [k, v] : r.breakdown)
        j.number(k, v);
    j.end();
    j.end();
    j.key("alignments");
    j.array();
    for (const auto& p : r.paths)
        terminal_path_json(j, p);
    j.end();
    j.key("audit");
    j.array();
    for (const auto& a : r.audit) {
        j.object();
        j.key("corridor");
        proposal_json(j, a.corridor, r.near);
        j.number("grant", a.grant);
        j.number("work_used", a.used);
        j.string("status", a.status);
        j.key("flanks");
        j.array();
        for (auto f : a.flanks) {
            j.object();
            j.number("direction", f.direction);
            j.number("configured_radius_codons", 256);
            j.number("budget_admitted_radius_codons", f.admitted);
            j.number("budget_grant", f.grant);
            j.boolean("radius_budget_bound", f.bound);
            j.number("work_used", f.used);
            j.boolean("grant_touched", f.touched);
            j.boolean("grant_touch_is_not_proof_of_truncation", true);
            j.boolean("projection_budget_failed", f.projection_failed);
            j.end();
        }
        j.end();
        if (a.path) {
            j.key("path");
            terminal_path_json(j, *a.path);
            j.key("sequence_evidence");
            evidence_json(j, a.evidence);
        }
        j.end();
    }
    j.end();
    j.key("limitations");
    j.array();
    j.string(r.near ? "Displaced witnesses <=8 codons; all sampled residues verified; bounded "
                      "global span priority."
                    : "exact-diagonal-only witness grouping; indels between witnesses may prevent "
                      "proposal");
    j.string("conditional DNA evidence is not orthology or exact boundary certification");
    j.string("frequency cap and search limits may miss true homology; no exhaustive claim");
    j.string(
        "additional work is independent of original exact8 pipeline; not an equal-work comparison");
    j.end();
    j.end();
}
}  // namespace standalone
