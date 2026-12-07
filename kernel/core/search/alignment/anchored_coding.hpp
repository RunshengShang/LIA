#pragma once
#include <alignment/coding_rescue.hpp>
#include <alignment/strict_coding.hpp>
#include <alignment/codon_profile.hpp>
#include <alignment/splice_cache.hpp>
namespace anchored_coding {
using competitive::Point;
inline bool enabled = true;
inline coding_rescue::Result refine(const std::string& q, const std::string& t,
                                    const std::vector<Point>& input) {
    if (q.size() > INT32_MAX || t.size() > INT32_MAX)
        throw std::invalid_argument("Splice refinement coordinate range");
    ns_make_tables(1);
    coding_rescue::Result out;
    auto& counts = out.counts;
    auto old = input;
    std::sort(old.begin(), old.end());
    std::set<Point> work(old.begin(), old.end());
    std::vector<int> qm(q.size(), -1), tm(t.size(), -1);
    std::vector<bool> rev(q.size());
    for (auto z : old) {
        if (z.q < 0 || z.t < 0 || z.q >= int(q.size()) || z.t >= int(t.size()) || qm[z.q] >= 0 ||
            tm[z.t] >= 0)
            throw std::invalid_argument("Splice refinement input capacity/bounds");
        qm[z.q] = z.t;
        tm[z.t] = z.q;
        rev[z.q] = z.reverse;
    }
    auto protected_pairs = protein_splice::exact_cores(q, t, old);
    protein_splice::Config cfg;
    protein_splice::Stats st;
    auto jobs = protein_splice::jobs(q, t, old, cfg, st);
    std::set<std::tuple<bool, bool, bool, int, int, int, int>> seen;
    long long cells = 0;
    codon_profile::Model model;
    splice_cache::Screening screening(q, t, old);
    for (auto& j : jobs) {
        if (screening.coding_signal(j).informative < 12 || screening.phase_margin(j) < 6)
            continue;
        const auto& source = j.source_q ? q : t;
        const auto& target = j.source_q ? t : q;
        const auto& genome = *screening.view(j).target;
        std::vector<int> mapped(j.peptide.size(), -1);
        for (int a = 0; a < int(j.peptide.size()); ++a) {
            int g[3];
            bool good = true;
            for (int k = 0; k < 3; ++k) {
                int x = j.start + 3 * a + k;
                if (j.rev)
                    x = int(source.size()) - 1 - x;
                int y = j.source_q ? qm[x] : tm[x];
                if (y < 0) {
                    good = false;
                    break;
                }
                bool r = j.source_q ? rev[x] : rev[y];
                if (r != (j.rev != j.trev)) {
                    good = false;
                    break;
                }
                g[k] = j.trev ? int(target.size()) - 1 - y : y;
            }
            if (good && g[1] == g[0] + 1 && g[2] == g[0] + 2 && std::abs(g[0] - j.ganchor) < 8192 &&
                protein_splice::score_aa(j.peptide[a], protein_splice::aa(genome, g[0])) > 0)
                mapped[a] = g[0];
        }
        struct Anchor {
            int a, b, g;
        };
        std::vector<Anchor> anchors;
        for (int a = 0; a < int(mapped.size());) {
            if (mapped[a] < 0) {
                ++a;
                continue;
            }
            int b = a + 1, ident = j.peptide[a] == protein_splice::aa(genome, mapped[a]);
            while (b < int(mapped.size()) && mapped[b] == mapped[b - 1] + 3) {
                ident += j.peptide[b] == protein_splice::aa(genome, mapped[b]);
                ++b;
            }
            if (b - a >= 6 && ident >= 4)
                anchors.push_back({a, b, mapped[a]});
            a = b;
        }
        counts["anchors"] += anchors.size();
        for (std::size_t k = 1; k < anchors.size(); ++k) {
            auto l = anchors[k - 1], r = anchors[k];
            if (r.a - l.b < 4 || r.a - l.b > 512)
                continue;
            int a0 = l.b - 6, a1 = r.a + 6, g0 = l.g + 3 * (a0 - l.a), g1 = r.g + 18;
            if (g1 - g0 < 36 || g1 - g0 > 8192)
                continue;
            if (!seen.insert(
                         {j.source_q, j.rev, j.trev, j.start + 3 * a0, j.start + 3 * a1, g0, g1})
                     .second)
                continue;
            long long cost = 2LL * (a1 - a0) * (g1 - g0);
            if (cells + cost > 64000000) {
                ++counts["budget_rejected"];
                continue;
            }
            cells += cost;
            ++counts["corridors"];
            const auto& oriented = *screening.view(j).source;
            auto encoded = model.encode(oriented, j.start + 3 * a0, j.start + 3 * a1);
            auto opt = model.options();
            opt.flag = NS_F_CIGAR;
            ns_rst_t result{};
            ns_global_gs16(nullptr, genome.data() + g0, g1 - g0, encoded.data(), encoded.size(),
                           &opt, &result);
            std::vector<std::pair<int, int>> introns;
            int gp = g0;
            bool canonical = true;
            for (int z = 0; z < result.n_cigar; ++z) {
                int op = result.cigar[z] & 15, n = result.cigar[z] >> 4;
                if (op == NS_CIGAR_N || op == NS_CIGAR_U || op == NS_CIGAR_V) {
                    int left = op == NS_CIGAR_N ? 0 : (op == NS_CIGAR_U ? 1 : 2),
                        right = op == NS_CIGAR_N ? 0 : 3 - left;
                    int lo = gp + left, hi = gp + n - right;
                    if (hi - lo < 20 || hi - lo > 4096 || genome.compare(lo, 2, "GT") ||
                        genome.compare(hi - 2, 2, "AG"))
                        canonical = false;
                    introns.push_back({lo, hi});
                    gp += n;
                } else if (op == NS_CIGAR_M || op == NS_CIGAR_D)
                    gp += 3 * n;
                else if (op != NS_CIGAR_I)
                    canonical = false;
            }
            if (introns.empty() || !canonical) {
                free(result.cigar);
                ++counts["no_canonical_intron"];
                continue;
            }
            if (std::getenv("LIA_R8_TRACE")) {
                std::cerr << "TRACE " << j.source_q << ' ' << j.rev << ' ' << j.trev << ' '
                          << j.start + 3 * a0 << ' ' << g0 << ' ';
                for (int z = 0; z < result.n_cigar; ++z)
                    std::cerr << (result.cigar[z] >> 4) << NS_CIGAR_STR[result.cigar[z] & 15];
                std::cerr << '\n';
            }
            protein_splice::Proposal proposal;
            proposal.job = j;
            proposal.job.start = j.start + 3 * a0;
            proposal.job.end = j.start + 3 * a1;
            protein_splice::decode(proposal, result, 0, g0, source.size(), target.size());
            free(result.cigar);
            if (proposal.frameshifts) {
                ++counts["frameshift_rejected"];
                continue;
            }
            std::sort(proposal.pairs.begin(), proposal.pairs.end());
            std::set<Point> next(proposal.pairs.begin(), proposal.pairs.end()), before;
            int lo = INT32_MAX, hi = -1, tl = INT32_MAX, th = -1;
            for (auto z : next) {
                lo = std::min(lo, z.q);
                hi = std::max(hi, z.q);
                tl = std::min(tl, z.t);
                th = std::max(th, z.t);
            }
            for (int x = lo; x <= hi; ++x)
                if (qm[x] >= 0)
                    before.insert({x, qm[x], rev[x]});
            for (int y = tl; y <= th; ++y)
                if (tm[y] >= 0)
                    before.insert({tm[y], y, rev[tm[y]]});
            bool good = true;
            for (auto z : before)
                if (protected_pairs.count(z) && !next.count(z))
                    good = false;
            if (!good) {
                ++counts["core_rejected"];
                continue;
            }
            // Both flanking six-codon anchors must remain exact coordinate constraints.
            int flank = 0;
            for (auto z : next) {
                int x = j.source_q ? z.q : z.t;
                if (j.rev)
                    x = int(source.size()) - 1 - x;
                if (x < proposal.job.start + 18 || x >= proposal.job.end - 18) {
                    if (qm[z.q] != z.t || rev[z.q] != z.reverse)
                        good = false;
                    ++flank;
                }
            }
            if (!good || flank != 36) {
                ++counts["flank_rejected"];
                continue;
            }
            std::set<int> uq, ut;
            for (auto z : next) {
                uq.insert(z.q);
                ut.insert(z.t);
            }
            for (auto z : before) {
                if (uq.count(z.q) || ut.count(z.t))
                    continue;
                auto it = next.lower_bound(z);
                if (it == next.begin() || it == next.end())
                    continue;
                auto a = *std::prev(it), b = *it;
                if (z.reverse == a.reverse && z.reverse == b.reverse &&
                    (z.reverse ? a.t > z.t && z.t > b.t : a.t < z.t && z.t < b.t)) {
                    next.insert(z);
                    uq.insert(z.q);
                    ut.insert(z.t);
                }
            }
            int intronic_old = 0, genomic_lost = 0, source_lost = 0;
            for (auto z : before) {
                int x = j.source_q ? z.t : z.q;
                if (j.trev)
                    x = int(target.size()) - 1 - x;
                bool in = false;
                for (auto [a, b] : introns)
                    in |= x >= a && x < b;
                if (in) {
                    ++intronic_old;
                    continue;
                }
                if (x >= g0 && x < g1)
                    genomic_lost += j.source_q ? !ut.count(z.t) : !uq.count(z.q);
                source_lost += j.source_q ? !uq.count(z.q) : !ut.count(z.t);
            }
            if (std::getenv("LIA_R8_TRACE"))
                std::cerr << "SPLICE old_intronic " << intronic_old << " lost_genomic "
                          << genomic_lost << " lost_source " << source_lost << '\n';
            if (!good || intronic_old < 20) {
                ++counts["old_exonic_coverage_rejected"];
                continue;
            }
            std::vector<Point> bv(before.begin(), before.end()), nv(next.begin(), next.end());
            auto bs = strict_coding::evaluate(bv, proposal.job, q, t),
                 ns = strict_coding::evaluate(nv, proposal.job, q, t);
            double gain = ns.score - bs.score;
            for (auto z : bs.supported) {
                int x = j.source_q ? z.t : z.q;
                if (j.trev)
                    x = int(target.size()) - 1 - x;
                bool in = false;
                for (auto [a, b] : introns)
                    in |= x >= a && x < b;
                if (!in && x >= g0 && x < g1 && (j.source_q ? !ut.count(z.t) : !uq.count(z.q)))
                    good = false;
            }
            if (!good) {
                ++counts["supported_codon_coverage_rejected"];
                continue;
            }
            if (std::getenv("LIA_R8_TRACE"))
                std::cerr << "CORRIDOR " << j.source_q << ' ' << lo << ' ' << hi << ' ' << tl << ' '
                          << th << " coherent " << bs.coherent << ' ' << ns.coherent
                          << " identical " << bs.identical << ' ' << ns.identical << " gain "
                          << gain << '\n';
            if (ns.coherent < bs.coherent + 12 || ns.identical < bs.identical || gain < 100) {
                ++counts["evidence_rejected"];
                continue;
            }
            for (auto z : before) {
                work.erase(z);
                qm[z.q] = -1;
                tm[z.t] = -1;
                if (!next.count(z))
                    ++counts["removed_pairs"];
            }
            for (auto z : next) {
                if (qm[z.q] >= 0 || tm[z.t] >= 0)
                    throw std::logic_error("Anchored coding capacity conflict");
                work.insert(z);
                qm[z.q] = z.t;
                tm[z.t] = z.q;
                rev[z.q] = z.reverse;
                protected_pairs.insert(z);
                if (!before.count(z))
                    ++counts["added_pairs"];
            }
            ++counts["accepted"];
        }
    }
    counts["cells"] = cells;
    out.pairs.assign(work.begin(), work.end());
    return out;
}
}  // namespace anchored_coding
