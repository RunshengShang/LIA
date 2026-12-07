// Restore real GENERAL paired columns between two ordered anchors of a
// one-to-one path. Coordinates of surviving anchors are fixed on both axes.
#include "chains.hpp"
#include "stream_input.hpp"
#include "flank_windows.hpp"
#include "retain_native.hpp"
#include <chrono>
#include <iostream>
#include <limits>
using namespace projection;

namespace {
struct Anchor {
    int q, t, n, partner, rev;
};
struct Hit {
    int q, t, n;
    int64_t weight;
};
struct Gap {
    int q0, q1, t0, t1, rev, query, target;
    vector<Hit> hits;
};
using Group = std::pair<int, int>;
using Groups = std::map<Group, std::array<vector<int>, 2>>;

// Intersect a diagonal with a rectangle on two increasing, oriented axes.
void offer(Gap& g, int q, int t, int n, int weight) {
    int lo = std::max({0, g.q0 - q, g.t0 - t});
    int hi = std::min({n, g.q1 - q, g.t1 - t});
    if (lo < hi)
        g.hits.push_back({q + lo, t + lo, hi - lo, int64_t(hi - lo) * weight});
}

// Maximum-weight monotone chain of real paired runs, with independent query
// and target endpoints. Endpoint ties never allow reuse of a paired base.
vector<Hit> path(vector<Hit>& s) {
    std::sort(s.begin(), s.end(), [](const Hit& a, const Hit& b) {
        return std::tie(a.q, a.t, a.n, a.weight) < std::tie(b.q, b.t, b.n, b.weight);
    });
    size_t keep = 0;
    for (auto h : s) {
        if (keep && s[keep - 1].q == h.q && s[keep - 1].t == h.t && s[keep - 1].n == h.n)
            s[keep - 1].weight = h.weight;
        else
            s[keep++] = h;
    }
    s.resize(keep);
    vector<int> ends(keep), ys;
    std::iota(ends.begin(), ends.end(), 0);
    for (auto h : s)
        ys.push_back(h.t + h.n);
    std::sort(ys.begin(), ys.end());
    ys.erase(std::unique(ys.begin(), ys.end()), ys.end());
    std::sort(ends.begin(), ends.end(), [&](int a, int b) {
        return std::make_pair(s[a].q + s[a].n, a) < std::make_pair(s[b].q + s[b].n, b);
    });
    using Best = std::pair<int64_t, int>;
    vector<Best> tree(ys.size() + 1, Best(0, -1)), dp(keep);
    vector<int> prev(keep);
    size_t cursor = 0;
    Best last(0, -1);
    for (int i = 0; i < int(keep); ++i) {
        while (cursor < keep && s[ends[cursor]].q + s[ends[cursor]].n <= s[i].q) {
            int j = ends[cursor++];
            size_t p = 1 + (std::lower_bound(ys.begin(), ys.end(), s[j].t + s[j].n) - ys.begin());
            for (; p < tree.size(); p += p & -p)
                tree[p] = std::max(tree[p], dp[j]);
        }
        Best top(0, -1);
        size_t p = std::upper_bound(ys.begin(), ys.end(), s[i].t) - ys.begin();
        for (; p; p -= p & -p)
            top = std::max(top, tree[p]);
        dp[i] = {top.first + s[i].weight, i};
        prev[i] = top.second;
        last = std::max(last, dp[i]);
    }
    vector<Hit> out;
    for (int k = last.second; k >= 0; k = prev[k])
        out.push_back(s[k]);
    std::reverse(out.begin(), out.end());
    return out;
}

void run(const fs::path& edges, const fs::path& raw, const Fasta& query, const Fasta& target,
         const fs::path& dest, int max_gap, int min_score, int threads, const fs::path& complete,
         bool independent) {
    require(fs::create_directory(dest), "Rescue output directory exists");
    vector<vector<Anchor>> anchors(query.seq.size());
    vector<Free> tfree;
    for (const auto& seq : target.seq)
        tfree.emplace_back(seq.length);
    vector<Gap> gaps;
    Groups groups;
    std::ifstream input(edges);
    string line;
    require(bool(std::getline(input, line)) &&
                line == "reference\tstart\tend\ttarget\tstrand\toriented_start\toriented_"
                        "end\tnode\tprevious\tedge",
            "Invalid native edge header");
    const string header = line;
    int64_t original = 0;
    while (std::getline(input, line)) {
        auto f = fields<10>(line);
        int qi = query.ids.at(string(f[0])), ti = target.ids.at(string(f[3]));
        int q = num<int>(f[1]), e = num<int>(f[2]), t = num<int>(f[5]), u = num<int>(f[6]);
        int n = e - q, rev = f[4] == "-";
        require(n > 0 && u - t == n && q >= 0 && e <= query.seq[qi].length && t >= 0 &&
                    u <= target.seq[ti].length && (rev || f[4] == "+"),
                "Invalid native block");
        int ft = rev ? target.seq[ti].length - u : t, claimed = 0;
        tfree[ti].take(ft, ft + n, [&](int lo, int hi) { claimed += hi - lo; });
        require(claimed == n, "Target coordinates already occupied");
        auto& rows = anchors[qi];
        if (!rows.empty()) {
            auto a = rows.back();
            int q0 = a.q + a.n, t0 = a.t + a.n;
            require(q >= q0, "Query overlap");
            if (a.partner == ti && a.rev == rev && q > q0 && t > t0 && q - q0 <= max_gap &&
                t - t0 <= max_gap) {
                groups[{qi, ti}][rev].push_back(gaps.size());
                gaps.push_back({q0, q, t0, t, rev, qi, ti, {}});
            }
        }
        rows.push_back({q, t, n, ti, rev});
        original += n;
    }
    require(!input.bad(), "Input edge read failed");
    const auto internal = gaps.size();
    make_flank_windows(anchors, query, target, 5000, gaps, groups, false);
    for (auto& entry : groups)
        for (auto& ids : entry.second)
            std::sort(ids.begin(), ids.end(),
                      [&](int a, int b) { return gaps[a].q0 < gaps[b].q0; });
    auto pairs = manifest(raw, query, target);
    vector<size_t> tasks;
    for (size_t i = 0; i < pairs.size(); ++i)
        if (groups.count({pairs[i].q, pairs[i].t}))
            tasks.push_back(i);
    std::sort(tasks.begin(), tasks.end(),
              [&](size_t a, size_t b) { return pairs[a].bytes > pairs[b].bytes; });
    std::atomic<size_t> next{0};
    std::exception_ptr error;
    std::mutex lock;
    auto scan = [&] {
        try {
            for (;;) {
                size_t index = next++;
                if (index >= tasks.size())
                    break;
                const auto& p = pairs[tasks[index]];
                Mapping file(p.path);
                const auto& strand = groups.at({p.q, p.t});
                int length = target.seq[p.t].length;
                rawsynteny::stream_input(
                    file, query.seq[p.q], target.seq[p.t], 0, file.size, [&](const Block& b) {
                        if (!b.paired || b.score < int64_t(min_score) * b.paired)
                            return;
                        const auto& ids = strand[b.rev];
                        if (ids.empty())
                            return;
                        auto first =
                            std::lower_bound(ids.begin(), ids.end(), b.q,
                                             [&](int id, int q) { return gaps[id].q1 <= q; });
                        if (first == ids.end() || gaps[*first].q0 >= b.e)
                            return;
                        int row_t = b.rev ? length - b.u : b.t, row_u = b.rev ? length - b.t : b.u;
                        vector<int> touched;
                        for (auto it = first; it != ids.end() && gaps[*it].q0 < b.e; ++it) {
                            auto& g = gaps[*it];
                            if (size_t(*it) >= internal &&
                                (b.paired < 24 || b.score < std::max<int64_t>(200, 8LL * b.paired)))
                                continue;
                            if (g.t0 < row_u && row_t < g.t1)
                                touched.push_back(*it);
                        }
                        if (touched.empty())
                            return;
                        int q = b.rev ? b.e : b.q, t = b.t;
                        int weight = 1 + std::min<int64_t>(100, b.score / b.paired);
                        operations({file.data + b.off, b.len}, [&](int n, char op) {
                            if (op == 'm') {
                                int qs = b.rev ? q - n : q, ts = b.rev ? length - t - n : t;
                                for (int id : touched)
                                    offer(gaps[id], qs, ts, n, weight);
                            }
                            if (op != 'd')
                                q += b.rev ? -n : n;
                            if (op != 'i')
                                t += n;
                        });
                    });
            }
        } catch (...) {
            std::lock_guard<std::mutex> hold(lock);
            if (!error)
                error = std::current_exception();
        }
    };
    vector<std::thread> pool;
    for (int i = 1; i < threads; ++i)
        pool.emplace_back(scan);
    scan();
    for (auto& th : pool)
        th.join();
    if (error)
        std::rethrow_exception(error);
    int64_t added = 0, hits = 0;
    size_t filled = 0;
    // Process shorter rectangles first; ties follow the query/target order.
    vector<int> order(gaps.size());
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int a, int b) {
        auto key = [&](int i) {
            auto& g = gaps[i];
            return std::make_pair(int64_t(g.q1 - g.q0) + (g.t1 - g.t0), i);
        };
        if ((size_t(a) < internal) != (size_t(b) < internal))
            return size_t(a) < internal;
        return key(a) < key(b);
    });
    std::ofstream audit(dest / "recovered.tsv");
    audit.exceptions(std::ios::badbit | std::ios::failbit);
    audit << "query\tstart\tend\ttarget\tstrand\toriented_start\toriented_end\n";
    std::ofstream first(dest / "gap-recovered.tsv");
    first.exceptions(std::ios::badbit | std::ios::failbit);
    first << "query\tstart\tend\ttarget\tstrand\toriented_start\toriented_end\n";
    int64_t internal_bp = 0;
    for (int id : order) {
        auto& record = size_t(id) < internal ? first : audit;
        auto& g = gaps[id];
        if (g.hits.empty())
            continue;
        hits += g.hits.size();
        int64_t before = added;
        int tlen = target.seq[g.target].length;
        for (auto h : path(g.hits)) {
            int ft = g.rev ? tlen - h.t - h.n : h.t;
            tfree[g.target].take(ft, ft + h.n, [&](int lo, int hi) {
                int t = g.rev ? tlen - hi : lo, q = h.q + (t - h.t), n = hi - lo;
                anchors[g.query].push_back({q, t, n, g.target, g.rev});
                added += n;
                record << query.seq[g.query].name << '\t' << q << '\t' << q + n << '\t'
                       << target.seq[g.target].name << '\t' << (g.rev ? '-' : '+') << '\t' << t
                       << '\t' << t + n << '\n';
            });
        }
        filled += added > before;
        if (size_t(id) < internal)
            internal_bp += added - before;
    }
    first.close();
    const int64_t flank_bp = added - internal_bp;
    const auto native_bp =
        rawsynteny::retain_native(complete, anchors, tfree, query, target, audit, independent);
    added += native_bp;
    audit.close();
    SequenceReader qr(query), tr(target);
    string qb, tb;
    std::ofstream maf(dest / "primary.maf", std::ios::binary),
        out(dest / "primary-edges.tsv", std::ios::binary),
        chain(dest / "primary.chain", std::ios::binary);
    maf.exceptions(std::ios::badbit | std::ios::failbit);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    chain.exceptions(std::ios::badbit | std::ios::failbit);
    int64_t chain_id = 0;
    maf << "##maf version=1\n\n";
    out << header << '\n';
    for (size_t qi = 0; qi < anchors.size(); ++qi) {
        const auto& qs = query.seq[qi];
        auto& rows = anchors[qi];
        std::sort(rows.begin(), rows.end(), [](Anchor a, Anchor b) { return a.q < b.q; });
        size_t begin = 0;
        int64_t paired = 0;
        auto emit_chain = [&](size_t end) {
            auto first = rows[begin], last = rows[end - 1];
            const auto& ts = target.seq[first.partner];
            chain << "chain " << paired << ' ' << qs.name << ' ' << qs.length << " + " << first.q
                  << ' ' << last.q + last.n << ' ' << ts.name << ' ' << ts.length << ' '
                  << (first.rev ? '-' : '+') << ' ' << first.t << ' ' << last.t + last.n << ' '
                  << ++chain_id << '\n';
            for (size_t j = begin + 1; j < end; ++j) {
                auto a = rows[j - 1], b = rows[j];
                chain << a.n << '\t' << b.q - a.q - a.n << '\t' << b.t - a.t - a.n << '\n';
            }
            chain << last.n << "\n\n";
            paired = 0;
            begin = end;
        };
        for (size_t i = 0; i < rows.size(); ++i) {
            auto a = rows[i];
            const auto& ts = target.seq[a.partner];
            char sign = a.rev ? '-' : '+';
            const char* edge = "start";
            if (i) {
                auto b = rows[i - 1];
                require(b.q + b.n <= a.q, "Rescued query overlap");
                edge = b.partner != a.partner ? "intersequence"
                       : b.rev != a.rev       ? "inversion"
                       : b.t + b.n > a.t      ? "overlap_or_rearrangement"
                                              : "collinear";
            }
            if (i && edge[0] != 'c')
                emit_chain(i);
            paired += a.n;
            qr.read(qi, a.q, a.n, false, qb);
            tr.read(a.partner, a.rev ? ts.length - a.t - a.n : a.t, a.n, a.rev, tb);
            maf << "a\ns " << qs.name << ' ' << a.q << ' ' << a.n << " + " << qs.length << ' ' << qb
                << "\ns " << ts.name << ' ' << a.t << ' ' << a.n << ' ' << sign << ' ' << ts.length
                << ' ' << tb << "\n\n";
            out << qs.name << '\t' << a.q << '\t' << a.q + a.n << '\t' << ts.name << '\t' << sign
                << '\t' << a.t << '\t' << a.t + a.n << '\t' << i + 1 << '\t' << i << '\t' << edge
                << '\n';
        }
        if (!rows.empty())
            emit_chain(rows.size());
    }
    maf.close();
    out.close();
    chain.close();
    std::cout << "{\"input_bp\":" << original << ",\"paired_bp\":" << original + added
              << ",\"restored_bp\":" << added << ",\"two_anchor_bp\":" << internal_bp
              << ",\"flank_bp\":" << flank_bp << ",\"complete_bp\":" << native_bp
              << ",\"eligible_gaps\":" << gaps.size() << ",\"filled_gaps\":" << filled
              << ",\"candidate_runs\":" << hits << "}\n";
}
}  // namespace
int main(int argc, char** argv) try {
    require(argc == 11, "Usage: rescue INPUT_EDGES GENERAL_DIR QUERY_FASTA TARGET_FASTA OUTPUT "
                        "MAX_GAP MIN_SCORE_PER_BP THREADS COMPLETE INDEPENDENT");
    int gap = num<int>(argv[6]), score = num<int>(argv[7]), threads = num<int>(argv[8]);
    require(gap >= 0 && score >= 0 && threads >= 1 && threads <= 64, "Invalid rescue settings");
    Fasta query(argv[3]), target(argv[4]);
    run(argv[1], argv[2], query, target, argv[5], gap, score, threads, argv[9],
        num<int>(argv[10]) != 0);
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
