#pragma once
#include <engine/gapfill_seeds.hpp>
namespace lia_gapfill {
inline int integer(std::string_view s) {
    int n = -1;
    auto r = std::from_chars(s.data(), s.data() + s.size(), n);
    if (r.ec != std::errc{} || r.ptr != s.data() + s.size() || n < 0)
        throw std::invalid_argument("Invalid gap coordinate");
    return n;
}
// Each request supplies the two unmodified, forward FASTA substrings. Only
// complete local alignments get projected back onto the original assemblies.
inline int run(const char* output, unsigned threads) {
    if (!threads)
        throw std::invalid_argument("Gap filling requires a positive thread count");
    using namespace assembly_batch;
    lia_compact::enabled = true;
    lia_compact::paf_rows = true;
    lia_compact::general_mode = lia_compact::GeneralMode::plain;
    std::ios::sync_with_stdio(false);
    lia_compact::PairFile sink(output);
    std::string line;
    uint64_t requests = 0, qbp = 0, tbp = 0, windows = 0, unseeded = 0, maxq = 0, maxt = 0;
    lia_fill_budget::Counts work;
    lia_fill_budget::current = &work;
    while (std::getline(std::cin, line)) {
        std::array<std::string_view, 8> f;
        std::string_view rem = line;
        for (size_t i = 0; i < 7; ++i) {
            size_t n = rem.find('\t');
            if (n == rem.npos)
                throw std::runtime_error("Malformed gap request");
            f[i] = rem.substr(0, n);
            rem.remove_prefix(n + 1);
        }
        f[7] = rem;
        lia_paf::Projection projection{integer(f[1]), integer(f[4]), integer(f[2]), integer(f[5])};
        if (f[0].empty() || f[3].empty() || f[6].empty() || f[7].empty() ||
            rem.find('\t') != rem.npos || f[6].size() > size_t(projection.qlen) ||
            f[7].size() > size_t(projection.tlen) ||
            projection.qoff > projection.qlen - int64_t(f[6].size()) ||
            projection.toff > projection.tlen - int64_t(f[7].size()))
            throw std::runtime_error("Invalid FASTA slice");
        Axis q{std::string(f[0]), std::string(f[6])}, t{std::string(f[3]), std::string(f[7])};
        lia_paf::projection = &projection;
        ++requests;
        qbp += q.dna.size();
        tbp += t.dna.size();
        std::string rc = competitive::revcomp(t.dna);
        std::string qs = standalone::SeedMasks::seed_bases(std::string(f[6]));
        std::string ts = standalone::SeedMasks::seed_bases(std::string(f[7]));
        std::string tr = competitive::revcomp(ts);
        for (size_t i = 0; i < t.dna.size(); ++i)
            if (t.dna[i] == 'X')
                rc[t.dna.size() - 1 - i] = 'X';
        lia_compact::query_name = q.name;
        lia_compact::target_name = t.name;
        lia_compact::q_bases = q.dna;
        lia_compact::t_bases = t.dna;
        lia_compact::reverse_target = rc;
        if (std::max(q.dna.size(), t.dna.size()) <= 4096) {
            ++windows;
            maxq = std::max<uint64_t>(maxq, q.dna.size());
            maxt = std::max<uint64_t>(maxt, t.dna.size());
            std::vector<chr::Match> hits;
            chr::local_dna(q.dna, t.dna, 0, 0, false, hits, {qs, ts}, 9, true);
            chr::local_dna(q.dna, rc, 0, 0, true, hits, {qs, tr}, 9, true);
            if (hits.empty() && std::min(q.dna.size(), t.dna.size()) >= 7) {
                chr::local_dna(q.dna, t.dna, 0, 0, false, hits, {qs, ts}, 7, true);
                chr::local_dna(q.dna, rc, 0, 0, true, hits, {qs, tr}, 7, true);
            }
            auto paths = chr::select(hits, int(q.dna.size()), int(t.dna.size()));
            for (const auto& p : paths)
                lia_compact::direct->row(p.qs, p.qe, p.ts, p.te, p.reverse, p.cigar);
        } else {
            const auto keys = lia_fill_seeds::sample(qs);
            const auto before = windows;
            for (bool rev : {false, true}) {
                std::string_view orient = rev ? rc : t.dna, mask = rev ? tr : ts;
                lia_fill_seeds::windows(
                    keys, mask, int(q.dna.size()), [&](int a, int b, int c, int d) {
                        ++windows;
                        maxq = std::max<uint64_t>(maxq, b - a);
                        maxt = std::max<uint64_t>(maxt, d - c);
                        std::vector<chr::Match> hits;
                        chr::local_dna(
                            std::string_view(q.dna).substr(a, b - a), orient.substr(c, d - c), 0, 0,
                            false, hits,
                            {std::string_view(qs).substr(a, b - a), mask.substr(c, d - c)}, 9,
                            true);
                        const auto rows = chr::select(hits, b - a, d - c);
                        for (const auto& p : rows) {
                            int lo = c + p.ts, hi = c + p.te, nt = int(t.dna.size());
                            lia_compact::direct->row(a + p.qs, a + p.qe, rev ? nt - hi : lo,
                                                     rev ? nt - lo : hi, rev, p.cigar);
                        }
                    });
            }
            if (windows == before)
                ++unseeded;
        }
        lia_paf::projection = nullptr;
    }
    if (std::cin.bad())
        throw std::runtime_error("Interrupted gap stream");
    sink.close();
    lia_fill_budget::current = nullptr;
    std::cerr << "gapfill " << requests << ' ' << qbp << ' ' << tbp << ' ' << windows << ' ' << maxq
              << ' ' << maxt << ' ' << unseeded << ' ' << work.calls << ' ' << work.query_bp << ' '
              << work.target_bp << ' ' << work.extensions << ' ' << work.capped_calls << ' '
              << work.max_extensions << '\n';
    return 0;
}
}  // namespace lia_gapfill
