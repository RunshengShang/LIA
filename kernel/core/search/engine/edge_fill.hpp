#pragma once
#include <engine/edge_gaps.hpp>
namespace lia_edges {
inline int extend(const char* output) {
    std::ios::sync_with_stdio(false);
    std::ofstream out(output, std::ios::binary);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    Axes queries, targets;
    uint64_t requests = 0, occupied = 0, attempts = 0, dp = 0, emitted = 0, paired = 0,
             max_window = 0;
    std::string line, buffer, cg;
    while (std::getline(std::cin, line)) {
        std::string_view rest = line;
        std::array<std::string_view, 10> f;
        for (size_t i = 0; i < 9; ++i) {
            auto tab = rest.find('\t');
            if (tab == rest.npos)
                throw std::runtime_error("Invalid edge request");
            f[i] = rest.substr(0, tab);
            rest.remove_prefix(tab + 1);
        }
        f[9] = rest;
        const int qn = lia_gapfill::integer(f[1]), tn = lia_gapfill::integer(f[4]);
        int qo = lia_gapfill::integer(f[2]), to = lia_gapfill::integer(f[5]);
        if (f[0].empty() || f[3].empty() || f[8].empty() || f[9].empty() || f[8].size() > 4096 ||
            f[9].size() > 4096 || qo > qn - int(f[8].size()) || to > tn - int(f[9].size()) ||
            (f[6] != "+" && f[6] != "-") || (f[7] != "L" && f[7] != "R"))
            throw std::runtime_error("Invalid bounded edge window");
        bool rev = f[6] == "-", right = f[7] == "R", tright = right != rev;
        auto& qmask = get(queries, f[0], qn).mask;
        auto& tmask = get(targets, f[3], tn).mask;
        int nq = qmask.free_from(qo + (right ? 0 : int(f[8].size())), right, int(f[8].size()));
        int nt = tmask.free_from(to + (tright ? 0 : int(f[9].size())), tright, int(f[9].size()));
        ++requests;
        if (std::min(nq, nt) < 7) {
            ++occupied;
            continue;
        }
        if (!right)
            qo += int(f[8].size()) - nq;
        if (!tright)
            to += int(f[9].size()) - nt;
        std::string q = normalized(f[8].substr(right ? 0 : f[8].size() - nq, nq));
        std::string t = normalized(f[9].substr(tright ? 0 : f[9].size() - nt, nt));
        if (rev) {
            std::string rc = competitive::revcomp(t);
            for (int i = 0; i < nt; ++i)
                if (t[i] == 'X')
                    rc[nt - 1 - i] = 'X';
            t.swap(rc);
        }
        ++attempts;
        max_window = std::max<uint64_t>(max_window, std::max(nq, nt));
        int dq = 0, dt = 0, score = 0;
        std::vector<std::string> pieces;
        for (int step = 0; step < 6 && dq < nq && dt < nt; ++step) {
            int sq = std::min(768, nq - dq), st = std::min(768, nt - dt);
            auto a = std::string_view(q).substr(right ? dq : nq - dq - sq, sq);
            auto b = std::string_view(t).substr(right ? dt : nt - dt - st, st);
            ++dp;
            auto ext = standalone::chromosome::corridor_flank(a, b, !right);
            if (ext.score <= 0 || !ext.nq || !ext.nt)
                break;
            dq += ext.nq;
            dt += ext.nt;
            score += ext.score;
            pieces.push_back(std::move(ext.ops));
            if (ext.nq < sq && ext.nt < st)
                break;
        }
        if (score < 600 || std::min(dq, dt) < 12)
            continue;
        if (!right)
            std::reverse(pieces.begin(), pieces.end());
        int length = 0, m = 0;
        char prev = 0;
        std::string cigar;
        auto flush = [&] {
            if (length) {
                lia_paf::number(cigar, length);
                cigar += prev;
            }
        };
        for (const auto& piece : pieces)
            for (char op : piece) {
                if (op != 'I' && op != 'D')
                    op = 'M';
                if (prev != op) {
                    flush();
                    prev = op;
                    length = 0;
                }
                ++length;
                m += op == 'M';
            }
        flush();
        if (m < 12)
            continue;
        int qs = right ? 0 : nq - dq, ts = tright ? 0 : nt - dt;
        lia_paf::Projection projection{qn, tn, qo, to};
        lia_paf::projection = &projection;
        buffer.clear();
        lia_paf::row(buffer, cg, q, t, f[0], f[3], qs, qs + dq, ts, ts + dt, rev, cigar,
                     lia_compact::GeneralSink::paf_scores());
        lia_paf::projection = nullptr;
        out << buffer;
        ++emitted;
        paired += m;
        qmask.cover(qo + qs, qo + qs + dq);
        tmask.cover(to + ts, to + ts + dt);
    }
    if (std::cin.bad())
        throw std::runtime_error("Interrupted edge input");
    out.close();
    std::cerr << "edges " << requests << ' ' << occupied << ' ' << attempts << ' ' << dp << ' '
              << emitted << ' ' << paired << ' ' << max_window << '\n';
    return 0;
}
}  // namespace lia_edges
