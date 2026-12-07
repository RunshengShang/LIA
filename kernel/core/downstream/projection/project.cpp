#include "chains.hpp"
#define LIA_NATIVE_PAIR_THREADS
#include "project_pair.hpp"
#include "support_by_block.hpp"
#include "distance.hpp"
#include <iostream>
#include <queue>
#include <chrono>
#ifndef _WIN32
#ifdef __GLIBC__
#include <malloc.h>
#endif
#endif

using namespace projection;
namespace {
using Clock = std::chrono::steady_clock;
using Bytes = uint64_t;
Bytes worker_budget() {
    const char* configured = std::getenv("LIA_PROJECTION_WORK_BUDGET_MIB");
    if (!configured)
        return 320ULL << 20;
    const auto mib = num<Bytes>(configured);
    require(mib >= 320 && mib <= 65536, "Invalid projection worker memory budget");
    return mib << 20;
}
// Big inputs run alone. Each task uses memory proportional to one sequence pair.
template <class F> void schedule(const vector<Bytes>& weights, int threads, F run) {
    const auto budget = worker_budget();
    vector<size_t> ids(weights.size());
    std::iota(ids.begin(), ids.end(), size_t(0));
    std::sort(ids.begin(), ids.end(), [&](size_t a, size_t b) { return weights[a] > weights[b]; });
    size_t next = 0;
    Bytes used = 0;
    std::mutex mutex;
    std::condition_variable cv;
    std::exception_ptr error;
    auto worker = [&] {
        while (true) {
            size_t index;
            Bytes reserve;
            {
                std::unique_lock<std::mutex> lock(mutex);
                cv.wait(lock, [&] {
                    return error || next == ids.size() ||
                           used + std::min(budget, weights[ids[next]]) <= budget;
                });
                if (error || next == ids.size())
                    return;
                index = ids[next++];
                reserve = std::min(budget, weights[index]);
                used += reserve;
            }
            try {
                run(index);
            } catch (...) {
                std::lock_guard<std::mutex> lock(mutex);
                if (!error)
                    error = std::current_exception();
            }
            {
                std::lock_guard<std::mutex> lock(mutex);
                used -= reserve;
            }
            cv.notify_all();
        }
    };
    vector<std::thread> pool;
    try {
        for (size_t j = 1; j < std::min(ids.size(), size_t(threads)); ++j)
            pool.emplace_back(worker);
    } catch (...) {
        {
            std::lock_guard<std::mutex> hold(mutex);
            if (!error)
                error = std::current_exception();
        }
        cv.notify_all();
        for (auto& th : pool)
            th.join();
        std::rethrow_exception(error);
    }
    worker();
    for (auto& th : pool)
        th.join();
    if (error)
        std::rethrow_exception(error);
}
struct Metrics {
    int64_t rows = 0, occurrences = 0, query = 0, target = 0, selected = 0, blocks = 0;
};

// Pair-local envelopes are written in descending priority. Merge sorted runs so
// chromosome-wide competition requires only one cursor per incident pair.
template <class T> class Source {
    fs::path path;
    std::ifstream file;
    bool reopen;
    std::streamoff offset = 0;
    vector<T> block;
    size_t used = 0, valid = 0;

  public:
    T f{};
    int partner;
    size_t id;
    Source(fs::path p, int ch, size_t index, bool limited)
        : path(std::move(p)), reopen(limited), partner(ch), id(index) {
        if (!reopen) {
            file.open(path, std::ios::binary);
            require(bool(file), "Missing intermediate");
        }
    }
    bool next() {
        if (!reopen) {
            if (file.read(reinterpret_cast<char*>(&f), sizeof(f)))
                return true;
            require(file.eof() && file.gcount() == 0, "Truncated intermediate");
            return false;
        }
        if (used == valid) {
            std::ifstream input(path, std::ios::binary);
            require(bool(input), "Missing intermediate");
            input.seekg(offset);
            if (block.empty())
                block.resize(128);
            input.read(reinterpret_cast<char*>(block.data()), block.size() * sizeof(T));
            auto n = input.gcount();
            require(!input.bad() && n % sizeof(T) == 0, "Truncated intermediate");
            if (!n)
                return false;
            offset += n;
            valid = size_t(n) / sizeof(T);
            used = 0;
        }
        f = block[used++];
        return true;
    }
};
size_t stream_limit(size_t jobs) {
    const auto limit = descriptor_limit();
    return std::min<size_t>(256, limit > 48 ? (limit - 48) / (2 * jobs) : 0);
}
void merge_axis(const fs::path& work, const vector<Pair>& pairs, const vector<size_t>& ids,
                bool on_q, const Fasta& other, int length, vector<Metrics>& stats, size_t limit) {
    const char input = on_q ? 'q' : 't', output = on_q ? 'Q' : 'T';
    vector<Source<Fragment>> src;
    src.reserve(ids.size());
    auto lower = [&](size_t i, size_t j) {
        const auto& a = src[i];
        const auto& b = src[j];
        auto key = [](const Fragment& f) { return std::tie(f.rank, f.score, f.paired); };
        return key(a.f) != key(b.f) ? key(a.f) < key(b.f)
                                    : other.seq[a.partner].name > other.seq[b.partner].name;
    };
    std::priority_queue<size_t, vector<size_t>, decltype(lower)> queue(lower);
    for (size_t id : ids) {
        src.emplace_back(temp(work, input, id), on_q ? pairs[id].t : pairs[id].q, id,
                         ids.size() > limit);
        if (src.back().next())
            queue.push(src.size() - 1);
    }
    Free free(length);
    vector<vector<Piece>> pieces(ids.size());
    while (!queue.empty() && !free.empty()) {
        size_t i = queue.top();
        queue.pop();
        const auto& f = src[i].f;
        free.take(f.start, f.start + f.n, [&](int lo, int hi) {
            int alt = partner_start(f.start, f.other, f.n, f.reverse, lo, hi);
            pieces[i].push_back(on_q ? Piece{lo, alt, hi - lo, f.reverse}
                                     : Piece{alt, lo, hi - lo, f.reverse});
            (on_q ? stats[src[i].id].query : stats[src[i].id].target) += hi - lo;
        });
        if (src[i].next())
            queue.push(i);
    }
    src.clear();
    for (size_t i = 0; i < ids.size(); ++i) {
        write_vec(temp(work, output, ids[i]), pieces[i]);
        fs::remove(temp(work, input, ids[i]));
    }
}
void compact(vector<Piece>& v) {
    std::sort(v.begin(), v.end(), [](Piece a, Piece b) {
        return std::make_tuple(a.reverse, diagonal(a), a.q) <
               std::make_tuple(b.reverse, diagonal(b), b.q);
    });
    size_t k = 0;
    for (Piece p : v) {
        if (k && v[k - 1].reverse == p.reverse && diagonal(v[k - 1]) == diagonal(p) &&
            v[k - 1].q + v[k - 1].n == p.q) {
            v[k - 1].t = std::min(v[k - 1].t, p.t);
            v[k - 1].n += p.n;
        } else
            v[k++] = p;
    }
    v.resize(k);
}
#include "complete.hpp"
void project(const string& mode, const fs::path& qpath, const fs::path& tpath, const fs::path& raw,
             const fs::path& dest, int threads) {
    auto start = Clock::now();
    auto sec = [&] { return std::chrono::duration<double>(Clock::now() - start).count(); };
    const bool qbest = mode != "query-to-many", tbest = mode != "target-to-many";
    require((qbest != tbest || mode == "one-to-one") && threads >= 1 && threads <= 64,
            "Invalid projection options");
    Fasta query(qpath), target(tpath);
    auto pairs = manifest(raw, query, target);
    const fs::path work = dest / "work";
    require(fs::create_directory(work), "Projection staging path exists");
    vector<vector<size_t>> byq(query.seq.size()), byt(target.seq.size());
    vector<Metrics> stats(pairs.size());
    vector<Bytes> weights;
    for (size_t id = 0; id < pairs.size(); ++id) {
        auto& p = pairs[id];
        byq[p.q].push_back(id);
        byt[p.t].push_back(id);
        weights.push_back(4 * p.bytes + (1 << 20));
    }
    double indexed = sec();
    rawsynteny::Catalog catalog(pairs, query, target, threads, !qbest, !tbest);

    std::ofstream note(dest / "weight-rule.tsv");
    note.exceptions(std::ios::failbit | std::ios::badbit);
    note << (catalog.active() == rawsynteny::WeightMode::sparse       ? "sparse-gap"
             : catalog.active() == rawsynteny::WeightMode::reciprocal ? "reciprocal-locus"
                                                                      : "original")
         << '\n';
    note.close();
    double voted = sec();
    vector<std::array<int64_t, 4>> classes(pairs.size());
    const rawsynteny::PairLayout layout(pairs, threads);
    schedule(weights, layout.outer, [&](size_t id) {
        const auto& p = pairs[id];
        rawsynteny::score_pair(id, p, query.seq[p.q], target.seq[p.t], catalog, work, qbest, tbest,
                               layout.slots(p.bytes), stats[id], classes[id]);
    });
    double chained = sec();
    std::array<int64_t, 4> totals{};
    for (const auto& c : classes)
        for (int k = 0; k < 4; ++k)
            totals[k] += c[k];
    std::ofstream evidence(dest / "raw-evidence.tsv");
    evidence.exceptions(std::ios::badbit | std::ios::failbit);
    int64_t query_bases = 0, target_bases = 0;
    for (const auto& seq : query.seq)
        query_bases += seq.length;
    for (const auto& seq : target.seq)
        target_bases += seq.length;
    evidence << "unsupported_rows\tone_axis_rows\treciprocal_neighborhood_rows\tskipped_residual_"
                "rows\tindex_seconds\tquery_bp\ttarget_bp\n"
             << totals[0] << '\t' << totals[1] << '\t' << totals[2] << '\t' << totals[3] << '\t'
             << (voted - indexed) << '\t' << query_bases << '\t' << target_bases << '\n';
    evidence.close();
    std::ofstream lengths(dest / "query.sizes");
    lengths.exceptions(std::ios::badbit | std::ios::failbit);
    for (const auto& record : query.seq)
        lengths << record.name << '\t' << record.length << '\n';
    lengths.close();
#ifdef __GLIBC__
    malloc_trim(0);
#endif
    for (bool on_q : {true, false}) {
        if (!(on_q ? qbest : tbest))
            continue;
        const auto& incident = on_q ? byq : byt;
        const auto& axis = on_q ? query : target;
        weights.clear();
        for (const auto& group : incident) {
            Bytes n = 8 << 20;
            for (size_t id : group)
                n += 3 * fs::file_size(temp(work, on_q ? 'q' : 't', id));
            weights.push_back(n);
        }
        const auto limit = stream_limit(std::min<size_t>(threads, incident.size()));
        schedule(weights, threads, [&](size_t i) {
            merge_axis(work, pairs, incident[i], on_q, on_q ? target : query, axis.seq[i].length,
                       stats, limit);
        });
    }
#ifdef __GLIBC__
    malloc_trim(0);
#endif
    double selected = sec();
    std::pair<int64_t, int64_t> strict{};
    if (qbest && tbest)
        strict = complete(work, pairs, query, target, threads);
    double completed = sec();
    SequenceReader qr(query), tr(target);
    string qb, tb;
    rawsynteny::MismatchSample sampled, supported;
    std::ofstream support_bytes(dest / "support.u8", std::ios::binary);
    support_bytes.exceptions(std::ios::badbit | std::ios::failbit);
    std::ofstream maf(dest / "primary.maf"), edges(dest / "primary-edges.tsv");
    maf.exceptions(std::ios::badbit | std::ios::failbit);
    edges.exceptions(std::ios::badbit | std::ios::failbit);
    maf << "##maf version=1\n\n";
    edges << "reference\tstart\tend\ttarget\tstrand\toriented_start\toriented_"
             "end\tnode\tprevious\tedge\n";
    for (size_t qi = 0; qi < byq.size(); ++qi) {
        const auto& qs = query.seq[qi];
        vector<Source<Piece>> cursors;
        cursors.reserve(byq[qi].size());
        auto key = [&](Piece p, int partner) {
            return std::tuple<int, int, string_view, int, int>{p.q, p.n, target.seq[partner].name,
                                                               p.reverse, p.t};
        };
        auto lower = [&](size_t a, size_t b) {
            return key(cursors[a].f, cursors[a].partner) > key(cursors[b].f, cursors[b].partner);
        };
        std::priority_queue<size_t, vector<size_t>, decltype(lower)> queue(lower);
        const bool reopen = byq[qi].size() > stream_limit(1);
        for (size_t id : byq[qi]) {
            vector<Piece> v;
            if (qbest && tbest) {
                v = read_vec<Piece>(temp(work, 'L', id));
                fs::remove(temp(work, 'L', id));
            } else
                v = read_vec<Piece>(temp(work, qbest ? 'Q' : 'T', id));
            compact(v);
            int partner = pairs[id].t;
            for (auto p : v)
                stats[id].selected += p.n;
            stats[id].blocks = v.size();
            std::sort(v.begin(), v.end(), [](Piece a, Piece b) {
                return std::tie(a.q, a.n, a.reverse, a.t) < std::tie(b.q, b.n, b.reverse, b.t);
            });
            auto path = temp(work, 'F', id);
            write_vec(path, v);
            cursors.emplace_back(path, partner, id, reopen);
            if (cursors.back().next())
                queue.push(cursors.size() - 1);
            if (qbest != tbest)
                fs::remove(temp(work, qbest ? 'Q' : 'T', id));
        }
        int last_id = -1, last_rev = 0, last_end = 0, last_qend = 0;
        size_t node = 0;
        while (!queue.empty()) {
            size_t idx = queue.top();
            queue.pop();
            auto& hit = cursors[idx];
            auto p = hit.f;
            const auto& ts = target.seq[hit.partner];
            const int support_class =
                rawsynteny::class_of_piece(catalog, hit.id, p.q, p.t, p.n, p.reverse);
            support_bytes.put(static_cast<char>(support_class));
            char sign = p.reverse ? '-' : '+';
            int oriented = p.reverse ? ts.length - p.t - p.n : p.t;
            qr.read(int(qi), p.q, p.n, false, qb);
            tr.read(hit.partner, p.t, p.n, p.reverse, tb);
            sampled.observe(qb, tb);
            if (support_class)
                supported.observe(qb, tb);
            maf << "a\ns " << qs.name << ' ' << p.q << ' ' << p.n << " + " << qs.length << ' ' << qb
                << "\ns " << ts.name << ' ' << oriented << ' ' << p.n << ' ' << sign << ' '
                << ts.length << ' ' << tb << "\n\n";
            const char* edge = node == 0                ? "start"
                               : last_id != hit.partner ? "intersequence"
                               : last_rev != p.reverse  ? "inversion"
                               : (last_end > oriented || last_qend > p.q)
                                   ? "overlap_or_rearrangement"
                                   : "collinear";
            edges << qs.name << '\t' << p.q << '\t' << p.q + p.n << '\t' << ts.name << '\t' << sign
                  << '\t' << oriented << '\t' << oriented + p.n << '\t' << node + 1 << '\t' << node
                  << '\t' << edge << '\n';
            ++node;
            last_id = hit.partner;
            last_rev = p.reverse;
            last_end = oriented + p.n;
            last_qend = p.q + p.n;
            if (hit.next())
                queue.push(idx);
        }
        cursors.clear();
        for (size_t id : byq[qi])
            fs::remove(temp(work, 'F', id));
    }
    support_bytes.close();
    maf.close();
    edges.close();
    std::ofstream dist(dest / "distance.tsv");
    dist.exceptions(std::ios::badbit | std::ios::failbit);
    dist << "all_sites\tall_mismatches\tsupported_sites\tsupported_mismatches\n"
         << sampled.informative << '\t' << sampled.mismatches << '\t' << supported.informative
         << '\t' << supported.mismatches << '\n';
    dist.close();
    require(fs::remove(work), "Unexpected files in projection workspace");
    Metrics sum;
    for (auto s : stats) {
        sum.rows += s.rows;
        sum.occurrences += s.occurrences;
        sum.query += s.query;
        sum.target += s.target;
        sum.selected += s.selected;
        sum.blocks += s.blocks;
    }
    std::ofstream report(dest / "projection.json");
    report.exceptions(std::ios::badbit | std::ios::failbit);
    report << "{\n  \"mode\": \"" << mode << "\", \"input_pairs\": " << pairs.size()
           << ", \"input_rows\": " << sum.rows
           << ", \"raw_matched_occurrences\": " << sum.occurrences
           << ", \"query_best_bp\": " << (qbest ? std::to_string(sum.query) : "null")
           << ", \"target_best_bp\": " << (tbest ? std::to_string(sum.target) : "null")
           << ", \"selected_paired_bp\": " << sum.selected << ", \"blocks\": " << sum.blocks
           << ", \"seconds\": {\"index\": " << indexed << ", \"chain\": " << chained - indexed
           << ", \"global_selection\": " << selected - chained
           << ", \"residual_selection\": " << completed - selected
           << ", \"emit\": " << sec() - completed << "}, \"reciprocal_first_bp\": " << strict.first
           << ", \"additional_disjoint_bp\": " << strict.second << "\n}\n";
    report.close();
}
}  // namespace
int main(int argc, char** argv) try {
#ifdef _WIN32
    _setmaxstdio(2048);
#else
#ifdef __GLIBC__
    mallopt(M_ARENA_MAX, 4);
#endif
#endif
    require(argc == 7, "Expected MODE QUERY TARGET RAW STAGE THREADS");
    project(argv[1], fs::u8path(argv[2]), fs::u8path(argv[3]), fs::u8path(argv[4]),
            fs::u8path(argv[5]), num<int>(argv[6]));
    return 0;
} catch (const std::exception& e) {
    std::cerr << "lia-chain: " << e.what() << '\n';
    return 1;
}
