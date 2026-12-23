#include <engine/corridor_extension.hpp>
#pragma once
// Independently supported local alignments can flank sequence where neither
// assembly has an unmasked seed. Search only within their diagonal neighbourhood.
template <class F> inline void gap_words(std::string_view seq, int stride, F emit) {
    uint32_t word = 0;
    int valid = 0;
    for (int i = 0; i < int(seq.size()); ++i) {
        int z = base(seq[i]);
        if (z < 0) {
            valid = 0;
            word = 0;
            continue;
        }
        word = (word << 2) | unsigned(z);
        ++valid;
        if (valid < 13 || (i - 12) % stride)
            continue;
        // Nine exact symbols separated across a 13-base span.
        unsigned key = (word & 15u) | ((word >> 2) & 240u) | ((word >> 4) & 768u) |
                       ((word >> 6) & 3072u) | ((word >> 8) & 258048u);
        emit(i - 12, key);
    }
}
struct SupportedBand {
    int diagonal;
    bool reverse;
    std::vector<std::pair<int, int>> intervals;
};
inline void search_band_gap(int left, int right, int diagonal, bool reverse, const std::string& q,
                            const std::string& oriented, size_t baseline, RelationPaths& extra,
                            const std::vector<std::pair<int, int>>& holes) {
    if (right - left < 15)
        return;
    if (native_alignment::band_counts)
        ++native_alignment::band_counts->windows[reverse];
    const int flank = 192;
    int qa = std::max(0, left - flank), qb = std::min(int(q.size()), right + flank);
    int ta = std::max(0, left + diagonal - 1408 - flank),
        tb = std::min(int(oriented.size()), right + diagonal + 1408 + flank);
    if (qa >= qb || ta >= tb)
        return;
    auto a = std::string_view(q).substr(qa, qb - qa),
         b = std::string_view(oriented).substr(ta, tb - ta);
    static LIA_THREAD_OBJECT(head, std::vector<int>(262144));
    static LIA_THREAD_OBJECT(freq, std::vector<unsigned char>(262144));
    std::vector<unsigned> touched;
    std::vector<int> next(right - left + 32, -1);
    std::vector<unsigned char> needed(right - left + 32);
    for (auto [a, b] : holes)
        std::fill(needed.begin() + a - left, needed.begin() + b - left, 1);
    const int first = std::max(qa, left - 8), end = std::min(qb, right + 8);
    gap_words(std::string_view(q).substr(first, end - first), 2, [&](int x, unsigned word) {
        int mid = first + x + 6 - left;
        if (mid < 0 || mid >= right - left || !needed[mid])
            return;
        auto& f = freq[word];
        if (!f) {
            head[word] = -1;
            touched.push_back(word);
        }
        if (f < 12 && ++f <= 10) {
            next[x] = head[word];
            head[word] = x;
        }
    });
    struct Seed {
        int x, y, n, score;
    };
    std::vector<Seed> seeds;
    std::vector<int> last(a.size() + b.size() + 1, -1);
    gap_words(b, 1, [&](int y, unsigned word) {
        if (!freq[word] || freq[word] > 10)
            return;
        for (int pos = head[word]; pos >= 0; pos = next[pos]) {
            int x = first + pos - qa;
            if (std::abs((y + ta) - (x + qa) - diagonal) > 1408)
                continue;
            auto& used = last[a.size() + y - x];
            if (y + 13 <= used)
                continue;
            auto hit = ungapped(a, b, x, y, 13, false);
            if (hit.score < 30)
                continue;
            used = hit.t + hit.length;
            if (hit.q + qa >= right || hit.q + qa + hit.length <= left)
                continue;
            unsigned letters = 0;
            for (int k = 0; k < hit.length; ++k) {
                int z = base(a[hit.q + k]);
                if (z >= 0) {
                    letters |= 1u << z;
                    if (__builtin_popcount(letters) >= 3)
                        break;
                }
            }
            if (__builtin_popcount(letters) >= 3)
                seeds.push_back({hit.q, hit.t, hit.length, hit.score});
        }
    });
    for (auto word : touched)
        freq[word] = 0;
    if (native_alignment::band_counts)
        native_alignment::band_counts->proposals[reverse] += seeds.size();
    if (seeds.empty())
        return;
    std::sort(seeds.begin(), seeds.end(), [](auto u, auto v) { return u.score > v.score; });
    std::vector<int> paired(a.size(), -1);
    for (const auto& h : seeds) {
        int mid = h.n / 2;
        if (paired[h.x + mid] == h.y + mid)
            continue;
        auto l = corridor_flank(a.substr(0, h.x), b.substr(0, h.y), true);
        auto r = corridor_flank(a.substr(h.x + h.n), b.substr(h.y + h.n), false);
        int score = l.score + r.score;
        for (int i = 0; i < h.n; ++i)
            score += competitive::substitution(a[h.x + i], b[h.y + i]);
        if (score < 3400)
            continue;
        int x = h.x - l.nq, y = h.y - l.nt;
        int qs = x + qa, ts = y + ta;
        std::string encoded;
        char previous = 0;
        int length = 0;
        auto emit = [&](char op, int n) {
            if (op != 'I' && op != 'D') {
                op = 'M';
                std::iota(paired.begin() + x, paired.begin() + x + n, y);
            }
            if (op != previous && length) {
                encoded += std::to_string(length);
                encoded += previous;
                length = 0;
            }
            previous = op;
            length += n;
            if (op != 'D')
                x += n;
            if (op != 'I')
                y += n;
        };
        auto flank_ops = [&](const std::string& v) {
            for (size_t i = 0; i < v.size();) {
                size_t j = i + 1;
                while (j < v.size() && v[j] == v[i])
                    ++j;
                emit(v[i], int(j - i));
                i = j;
            }
        };
        flank_ops(l.ops);
        emit('M', h.n);
        flank_ops(r.ops);
        if (length) {
            encoded += std::to_string(length);
            encoded += previous;
        }
        int qe = x + qa, te = y + ta, nt = oriented.size();
        extra.push_back({qs, qe, reverse ? nt - te : ts, reverse ? nt - ts : te, reverse,
                         std::move(encoded), "context-" + std::to_string(extra.size() - baseline)});
    }
}
// Independent supported-band windows share no alignment decisions. The
// paired-seed suppression inside each window still runs in its original order.
class BandWork {
    struct Window {
        int diagonal;
        bool reverse;
        std::vector<std::pair<int, int>> holes;
        RelationPaths output;
        native_alignment::BandCounts counts;
    };
    RelationPaths& paths;
    const std::string &q, &t, &rc;
    size_t baseline;
    unsigned limit;
    std::vector<Window> windows;
    size_t serial = 0, parallel = 0;
    unsigned high_water = 1;
    void direct_window(const Window& w) {
        search_band_gap(w.holes.front().first, w.holes.back().second, w.diagonal, w.reverse, q,
                        w.reverse ? rc : t, baseline, paths, w.holes);
        ++serial;
    }
    void process() {
        size_t at = 0;
        while (at < windows.size()) {
            unsigned wanted = std::min<size_t>(limit - 1, windows.size() - at - 1);
            lia_parallel::Lease lease(wanted);
            if (!lease.extra) {
                direct_window(windows[at++]);
                continue;
            }
            // Bound uncommitted output. Recheck the global budget between waves.
            unsigned workers = lease.extra + 1;
            size_t end = std::min(windows.size(), at + 2 * workers);
            high_water = std::max(high_water, workers);
            parallel += end - at;
            std::atomic<size_t> next{at};
            bool count = native_alignment::band_counts != nullptr;
            auto work = [&] {
                for (;;) {
                    size_t i = next.fetch_add(1);
                    if (i >= end)
                        break;
                    auto& w = windows[i];
                    native_alignment::CountBands collect(count ? &w.counts : nullptr);
                    search_band_gap(w.holes.front().first, w.holes.back().second, w.diagonal,
                                    w.reverse, q, w.reverse ? rc : t, 0, w.output, w.holes);
                }
            };
            jobs(std::vector<std::function<void()>>(workers, work), workers);
            for (; at < end; ++at) {
                auto& w = windows[at];
                if (auto* counts = native_alignment::band_counts) {
                    for (unsigned s = 0; s < 2; ++s) {
                        counts->windows[s] += w.counts.windows[s];
                        counts->proposals[s] += w.counts.proposals[s];
                    }
                }
                for (auto& row : w.output) {
                    row.id = "context-" + std::to_string(paths.size() - baseline);
                    paths.push_back(std::move(row));
                }
                RelationPaths{}.swap(w.output);
            }
        }
        windows.clear();
    }

  public:
    BandWork(RelationPaths& p, const std::string& query, const std::string& target,
             const std::string& reverse, unsigned threads)
        : paths(p), q(query), t(target), rc(reverse), baseline(p.size()),
          limit(std::min(12u, threads)) {
        if (const char* value = std::getenv("LIA_ELASTIC_BAND");
            value && std::string_view(value) == "0")
            limit = 1;
        unsigned requested = 4;
        if (const char* value = std::getenv("LIA_BAND_WORKERS")) {
            std::string_view v(value);
            auto parsed = std::from_chars(v.data(), v.data() + v.size(), requested);
            if (parsed.ec != std::errc{} || parsed.ptr != v.data() + v.size() || requested < 1 ||
                requested > 12)
                throw std::invalid_argument("LIA_BAND_WORKERS must be 1..12");
        }
        limit = std::min(limit, requested);
        windows.reserve(2 * limit);
    }
    void submit(int diagonal, bool reverse, const std::vector<std::pair<int, int>>& holes) {
        windows.push_back({diagonal, reverse, holes, {}, {}});
        if (windows.size() >= 2 * limit)
            process();
    }
    void finish() {
        process();
        if (const char* dir = std::getenv("LIA_ELASTIC_STATS"); dir && lia_compact::direct) {
            const auto& p = lia_compact::general_path;
            auto id =
                p.parent_path().filename().string() + "-" + p.filename().string() + ".band.tsv";
            std::ofstream out(std::filesystem::path(dir) / id);
            out.exceptions(std::ios::badbit | std::ios::failbit);
            out << "peak_workers\tserial_windows\tparallel_windows\n"
                << high_water << '\t' << serial << '\t' << parallel << '\n';
        }
    }
};

inline void supported_band_search(RelationPaths& paths, const std::string& q, const std::string& t,
                                  const std::string& rc, unsigned threads = 1) {
    std::map<std::pair<int, bool>, std::vector<std::pair<int, int>>> bands;
    for (const auto& p : paths) {
        int n = p.qe - p.qs, m = p.te - p.ts;
        if (std::min(n, m) < 40 || std::abs(m - n) > std::max(128, n / 2))
            continue;
        int y = p.reverse ? int(t.size()) - p.te : p.ts;
        int diag = y - p.qs;
        int bin = diag >= 0 ? diag / 2048 : -((-diag + 2047) / 2048);
        bands[{bin, p.reverse}].emplace_back(p.qs, p.qe);
    }
    BandWork work(paths, q, t, rc, threads);
    for (auto& entry : bands) {
        auto [bin, rev] = entry.first;
        int diag = 2048 * bin + 1024;
        auto& spans = entry.second;
        std::sort(spans.begin(), spans.end());
        std::vector<std::pair<int, int>> merged;
        for (auto [a, b] : spans) {
            if (!merged.empty() && a <= merged.back().second + 12)
                merged.back().second = std::max(merged.back().second, b);
            else
                merged.emplace_back(a, b);
        }
        std::vector<std::pair<int, int>> pending;
        auto flush = [&] {
            if (pending.empty())
                return;
            work.submit(diag, rev, pending);
            pending.clear();
        };
        auto search = [&](int a, int b) {
            if (b - a < 15)
                return;
            for (int x = a; x < b; x += 3072) {
                int end = std::min(b, x + 3072);
                if (!pending.empty() && end - pending.front().first > 3072)
                    flush();
                pending.emplace_back(x, end);
            }
        };
        for (size_t i = 0; i < merged.size(); ++i) {
            auto [a, b] = merged[i];
            bool linked = (i && a - merged[i - 1].second <= 12000) ||
                          (i + 1 < merged.size() && merged[i + 1].first - b <= 12000);
            int reach = linked ? 6144 : 960;
            if (!i || a - merged[i - 1].second > 20000)
                search(std::max(0, a - reach), a);
            if (i + 1 == merged.size() || merged[i + 1].first - b > 20000)
                search(b, std::min(int(q.size()), b + reach));
            else
                search(b, merged[i + 1].first);
        }
        flush();
    }
    work.finish();
}
