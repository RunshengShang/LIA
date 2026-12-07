#pragma once
namespace standalone {
struct Motif {
    bool start;
    std::string query, target;
};
struct TerminalPath {
    ProteinPath path;
    std::string parent_cigar;
    std::vector<Motif> additions;
};
struct TerminalResult {
    std::vector<TerminalPath> paths;
    std::array<i64, 5> counts{};
};
struct Neighbor {
    std::string codon;
    i64 lo, hi;
};
inline std::optional<Neighbor> neighbor(const std::string& sequence, const ProteinPath& path,
                                        bool query, bool start) {
    const bool reverse = query ? path.a : path.b;
    const i64 begin = query ? path.qs : path.ts, end = query ? path.qe : path.te;
    i64 lo, hi;
    if (start != reverse) {
        lo = begin - 3;
        hi = begin;
    } else {
        lo = end;
        hi = end + 3;
    }
    if (lo < 0 || hi > i64(sequence.size()))
        return {};
    std::string codon = sequence.substr(lo, 3);
    for (char& c : codon)
        c = upper(c);
    if (reverse) {
        std::reverse(codon.begin(), codon.end());
        for (char& c : codon)
            if (base(c) >= 0)
                c = complement(c);
    }
    return Neighbor{codon, lo, hi};
}
inline TerminalResult terminal_motifs(const std::string& query, const std::string& target,
                                      const std::vector<ProteinPath>& paths) {
    TerminalResult result;
    auto& counts = result.counts;
    for (const auto& original : paths) {
        TerminalPath row{original, {}, {}};
        auto& p = row.path;
        for (bool start : {true, false}) {
            bool left = start != bool(p.a);
            auto first = p.cigar.find_first_not_of("0123456789");
            char terminal = left ? p.cigar.at(first) : p.cigar.back();
            if (terminal != '=' && terminal != 'X')
                continue;
            if (counts[4] + 6 > 6144) {
                ++counts[2];
                continue;
            }
            counts[4] += 6;
            auto q = neighbor(query, p, true, start), t = neighbor(target, p, false, start);
            if (!q || !t)
                continue;
            bool supported = start ? (q->codon == "ATG" && t->codon == "ATG")
                                   : (aa(q->codon[0], q->codon[1], q->codon[2]) == '*' &&
                                      aa(t->codon[0], t->codon[1], t->codon[2]) == '*');
            if (!supported)
                continue;
            std::string extra;
            for (int i = 0; i < 3; ++i)
                extra += q->codon[i] == t->codon[i] ? '=' : 'X';
            if (p.a)
                std::reverse(extra.begin(), extra.end());
            auto packed = cigar(extra);
            p.cigar = left ? join({packed, p.cigar}) : join({p.cigar, packed});
            p.qs = std::min(p.qs, q->lo);
            p.qe = std::max(p.qe, q->hi);
            p.ts = std::min(p.ts, t->lo);
            p.te = std::max(p.te, t->hi);
            row.additions.push_back({start, q->codon, t->codon});
            ++counts[start ? 0 : 1];
            if (!start)
                p.stops = false;
        }
        if (!row.additions.empty())
            row.parent_cigar = original.cigar;
        result.paths.push_back(std::move(row));
    }
    return result;
}
inline void terminal_path_json(Json& j, const TerminalPath& row) {
    bool modified = !row.additions.empty();
    j.object();
    protein_path_json(j, row.path, false, modified);
    if (modified) {
        j.string("parent_cigar", row.parent_cigar);
        j.key("terminal_motif_additions");
        j.array();
        for (const auto& a : row.additions) {
            j.object();
            j.string("side", a.start ? "start" : "stop");
            j.string("query_codon", a.query);
            j.string("target_codon", a.target);
            j.string("evidence", "adjacent_same_frame_motif_not_gene_boundary_truth");
            j.end();
        }
        j.end();
    }
    j.end();
}
inline void terminal_json(Json& j, const TerminalResult& result) {
    j.object();
    j.string("schema_version", "adjacent-terminal-motifs-1");
    j.key("parameters");
    j.object();
    j.number("max_nucleotide_reads", 6144);
    j.end();
    j.key("counts");
    j.object();
    int i = 0;
    for (auto key :
         {"start_atg_pairs_added", "terminal_stop_pairs_added", "candidate_sides_budget_skipped",
          "untyped_paths_unchanged", "nucleotide_reads_charged"})
        j.number(key, result.counts[i++]);
    j.number("input_paths", result.paths.size());
    j.end();
    j.key("alignments");
    j.array();
    for (const auto& row : result.paths)
        terminal_path_json(j, row);
    j.end();
    j.string("limitations", "No ORF/splice/homeobox certification; adjacent internal motifs and "
                            "paralogs can also match.");
    j.end();
}
}  // namespace standalone
