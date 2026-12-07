#pragma once
// Included inside protein_splice after its immutable sequence helpers.
// Only sequence-derived ORFs are shared. Anchor support is recomputed from
// the current matching on every call, with the original traversal/tie order.
struct OrfMemo {
    struct Entry {
        bool source_q, reverse;
        int start;
        std::string peptide;
    };
    const std::string& query;
    const std::string& target;
    std::string qr, tr;
    std::vector<Entry> entries;
    std::array<unsigned char, 64> code{};
    unsigned minimum_peptide = 30;
    bool ready = false, enabled = std::getenv("LIA_NO_ORF_CATALOG") == nullptr;
    std::size_t builds = 0, uses = 0;
    OrfMemo* previous;
    inline static thread_local OrfMemo* active = nullptr;
    OrfMemo(const std::string& q, const std::string& t) : query(q), target(t), previous(active) {
        active = this;
    }
    ~OrfMemo() {
        active = previous;
    }
    OrfMemo(const OrfMemo&) = delete;
    OrfMemo& operator=(const OrfMemo&) = delete;
    bool owns(const std::string& q, const std::string& t) const {
        return enabled && &q == &query && &t == &target;
    }
    void prepare() {
        if (ready && std::equal(code.begin(), code.end(), ns_tab_codon))
            return;
        ready = false;
        entries.clear();
        qr = competitive::revcomp(query);
        tr = competitive::revcomp(target);
        for (bool source_q : {true, false})
            for (bool reverse : {false, true}) {
                const auto& s = source_q ? (reverse ? qr : query) : (reverse ? tr : target);
                for (int frame = 0; frame < 3; ++frame) {
                    int start = frame;
                    std::string peptide;
                    auto finish = [&] {
                        if (peptide.size() >= minimum_peptide && entropy(peptide) >= 2.2)
                            entries.push_back({source_q, reverse, start, peptide});
                    };
                    for (int i = frame; i + 3 <= int(s.size()); i += 3) {
                        char x = aa(s, i);
                        if (x == '*' || x == 'X') {
                            finish();
                            peptide.clear();
                            start = i + 3;
                        } else
                            peptide += x;
                    }
                    finish();
                }
            }
        std::copy(ns_tab_codon, ns_tab_codon + 64, code.begin());
        ready = true;
        ++builds;
    }
};

inline std::vector<Job>
jobs_from_catalog(const std::string& q, const std::string& t, const std::vector<Point>& old,
                  const Config& cfg, Stats& st, OrfMemo& memo,
                  const std::array<std::vector<int>, 2>* free_prefix = nullptr) {
    memo.prepare();
    ++memo.uses;
    std::vector<int> qm(q.size(), -1), tm(t.size(), -1);
    for (std::size_t i = 0; i < old.size(); ++i) {
        qm[old[i].q] = i;
        tm[old[i].t] = i;
    }
    std::vector<Job> out;
    for (const auto& entry : memo.entries) {
        const bool source_q = entry.source_q, rev = entry.reverse;
        const int start = entry.start;
        const auto& peptide = entry.peptide;
        const int len = int(peptide.size());
        if (len < cfg.min_orf)
            continue;
        ++st.orfs;
        const auto& source = source_q ? q : t;
        const auto& target = source_q ? t : q;
        const auto& sm = source_q ? qm : tm;
        if (free_prefix) {
            const int lo = rev ? int(source.size()) - start - 3 * len : start;
            const auto& prefix = (*free_prefix)[source_q ? 0 : 1];
            if (prefix[lo + 3 * len] - prefix[lo] < 9)
                continue;
        }
        const auto& tr = source_q ? memo.tr : memo.qr;
        int best = 0, ba = 0, bg = 0;
        bool bt = false;
        int run = 0, run_a = 0, run_g = 0, prev_g = -10;
        bool prev_rev = false;
        int unrepresented = 0;
        for (int a = 0; a < len; ++a) {
            int gs[3];
            bool good = true, trev = false;
            for (int k = 0; k < 3; ++k) {
                int x = start + 3 * a + k;
                int ox = rev ? int(source.size()) - 1 - x : x;
                int ii = sm[ox];
                if (ii < 0) {
                    good = false;
                    break;
                }
                const auto& p = old[ii];
                bool r = p.reverse != rev;
                if (k && trev != r) {
                    good = false;
                    break;
                }
                trev = r;
                int gy = source_q ? p.t : p.q;
                gs[k] = r ? int(target.size()) - 1 - gy : gy;
            }
            if (good)
                good = gs[1] == gs[0] + 1 && gs[2] == gs[0] + 2 &&
                       score_aa(peptide[a], aa(trev ? tr : target, gs[0])) > 0;
            if (!good) {
                ++unrepresented;
                run = 0;
                continue;
            }
            if (!run || gs[0] != prev_g + 3 || trev != prev_rev) {
                run = 1;
                run_a = a;
                run_g = gs[0];
            } else
                ++run;
            prev_g = gs[0];
            prev_rev = trev;
            if (run > best) {
                best = run;
                ba = run_a;
                bg = run_g;
                bt = trev;
            }
        }
        if (best < cfg.min_anchor || unrepresented < 4)
            continue;
        ++st.anchored;
        if (ba < 6 && len - ba - best < 6)
            continue;
        out.push_back({source_q, rev, bt, start, start + 3 * len, ba, ba + best, bg, peptide,
                       unrepresented, best});
    }
    std::stable_sort(out.begin(), out.end(), [](const Job& a, const Job& b) {
        return std::make_tuple(-a.support, -a.potential, a.source_q, a.rev, a.start) <
               std::make_tuple(-b.support, -b.potential, b.source_q, b.rev, b.start);
    });
    return out;
}
