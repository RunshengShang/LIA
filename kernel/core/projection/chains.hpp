#pragma once
#include "input.hpp"
namespace projection {
// Best chain containing each row. Consecutive rows must be non-overlapping
// on both oriented axes. A link costs 100 plus both unaligned spans in bp.
inline void chain(vector<Block>& rows, vector<int> ids, int qlen, int tlen) {
    if (ids.empty())
        return;
    vector<int> ends = ids, ys;
    ys.reserve(ids.size());
    vector<int64_t> dp(rows.size());
    for (bool back : {false, true}) {
        auto box = [&](int i) {
            const auto& b = rows[i];
            int a = b.rev ? tlen - b.u : b.t, e = b.rev ? tlen - b.t : b.u;
            return back ? std::array<int, 4>{qlen - b.e, qlen - b.q, tlen - e, tlen - a}
                        : std::array<int, 4>{b.q, b.e, a, e};
        };
        std::sort(ids.begin(), ids.end(), [&](int i, int j) { return box(i)[0] < box(j)[0]; });
        std::sort(ends.begin(), ends.end(), [&](int i, int j) { return box(i)[1] < box(j)[1]; });
        ys.clear();
        for (int i : ids)
            ys.push_back(box(i)[3]);
        std::sort(ys.begin(), ys.end());
        ys.erase(std::unique(ys.begin(), ys.end()), ys.end());
        vector<int64_t> tree(ys.size() + 1, INT64_MIN / 4);
        size_t cursor = 0;
        for (int i : ids) {
            auto r = box(i);
            while (cursor < ends.size() && box(ends[cursor])[1] <= r[0]) {
                int j = ends[cursor++];
                auto prev = box(j);
                auto value = dp[j] + prev[1] + prev[3];
                size_t pos =
                    1 + size_t(std::lower_bound(ys.begin(), ys.end(), prev[3]) - ys.begin());
                for (; pos < tree.size(); pos += pos & -pos)
                    tree[pos] = std::max(tree[pos], value);
            }
            size_t pos = size_t(std::upper_bound(ys.begin(), ys.end(), r[2]) - ys.begin());
            int64_t best = INT64_MIN / 4;
            for (; pos; pos -= pos & -pos)
                best = std::max(best, tree[pos]);
            dp[i] = rows[i].score + std::max<int64_t>(0, best - r[0] - r[2] - 100);
            if (back)
                rows[i].rank += dp[i] - rows[i].score;
            else
                rows[i].rank = dp[i];
        }
    }
}
struct Score {
    int64_t chain, raw;
    int paired;
};
inline auto numeric(const Score& s) {
    return std::tie(s.chain, s.raw, s.paired);
}
inline Score priority(const Block& b) {
    return {b.rank, b.score, b.paired};
}
// axisStart and otherStart are always forward, leftmost coordinates.
struct Fragment {
    int64_t rank, score;
    int paired, start, other, n;
    int reverse;
};
struct Piece {
    int q, t, n, reverse;
};
template <class T> void write_vec(const fs::path& p, const vector<T>& v) {
    std::ofstream f(p, std::ios::binary);
    f.exceptions(std::ios::badbit | std::ios::failbit);
    if (!v.empty())
        f.write(reinterpret_cast<const char*>(v.data()), v.size() * sizeof(T));
    f.close();
}
template <class T> vector<T> read_vec(const fs::path& p) {
    auto bytes = fs::file_size(p);
    require(bytes % sizeof(T) == 0, "Invalid projection workspace");
    vector<T> data(bytes / sizeof(T));
    std::ifstream f(p, std::ios::binary);
    if (bytes)
        require(bool(f.read(reinterpret_cast<char*>(data.data()), bytes)),
                "Truncated projection workspace");
    return data;
}
struct Free {
    std::map<int, int> spans;
    explicit Free(int length) {
        spans.emplace(0, length);
    }
    template <class F> void take(int a, int b, F accept) {
        auto it = spans.upper_bound(a);
        if (it != spans.begin() && std::prev(it)->second > a)
            --it;
        while (it != spans.end() && it->first < b) {
            int lo = it->first, hi = it->second;
            auto next = spans.erase(it);
            if (lo < a)
                spans.emplace_hint(next, lo, a);
            if (hi > b)
                spans.emplace_hint(next, b, hi);
            accept(std::max(a, lo), std::min(b, hi));
            it = next;
        }
    }
};
inline vector<std::pair<char, int>> tie_cigar(const Block& b, const Mapping& file, bool on_q) {
    vector<std::pair<char, int>> ops;
    operations({file.data + b.off, b.len}, [&](int n, char c) {
        if (!on_q && c != 'm')
            c = c == 'i' ? 'd' : 'i';
        if (!ops.empty() && ops.back().first == c)
            ops.back().second += n;
        else
            ops.emplace_back(c, n);
    });
    if (on_q && b.rev)
        std::reverse(ops.begin(), ops.end());
    return ops;
}
inline int partner_start(int start, int other, int n, bool rev, int lo, int hi) {
    return rev ? other + (n - (hi - start)) : other + (lo - start);
}
inline fs::path temp(const fs::path& dir, char stage, size_t id) {
    return dir / (std::to_string(static_cast<unsigned char>(stage)) + "-" + std::to_string(id));
}
inline void local(const vector<Block>& rows, const Mapping& file, const fs::path& path, bool on_q,
                  int length) {
    vector<size_t> order(rows.size());
    std::iota(order.begin(), order.end(), size_t(0));
    auto geometry = [&](const Block& b) {
        return on_q ? std::make_tuple(b.t, b.u, b.rev, b.q, b.e)
                    : std::make_tuple(b.q, b.e, b.rev, b.t, b.u);
    };
    std::sort(order.begin(), order.end(), [&](size_t i, size_t j) {
        const Block& a = rows[i];
        const Block& b = rows[j];
        auto x = priority(a), y = priority(b);
        if (numeric(x) != numeric(y))
            return numeric(x) > numeric(y);
        if (geometry(a) != geometry(b))
            return geometry(a) < geometry(b);
        if (a.len == b.len && !memcmp(file.data + a.off, file.data + b.off, a.len))
            return false;
        return tie_cigar(a, file, on_q) < tie_cigar(b, file, on_q);
    });
    Free free(length);
    std::ofstream out(path, std::ios::binary);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    for (size_t id : order) {
        const auto& b = rows[id];
        int lo = on_q ? b.q : b.t, hi = on_q ? b.e : b.u;
        auto next = free.spans.lower_bound(hi);
        if (next == free.spans.begin() || std::prev(next)->second <= lo)
            continue;
        int q = b.rev ? b.e : b.q, t = b.t;
        operations({file.data + b.off, b.len}, [&](int n, char op) {
            if (op == 'm') {
                int x = b.rev ? q - n : q;
                int a = on_q ? x : t, other = on_q ? t : x;
                free.take(a, a + n, [&](int l, int h) {
                    Fragment f{
                        b.rank, b.score,   b.paired, l, partner_start(a, other, n, b.rev, l, h),
                        h - l,  int(b.rev)};
                    out.write(reinterpret_cast<const char*>(&f), sizeof(f));
                });
            }
            if (op != 'd')
                q += b.rev ? -n : n;
            if (op != 'i')
                t += n;
        });
    }
    out.close();
}
inline int64_t diagonal(const Piece& p) {
    return p.reverse ? int64_t(p.q) + p.t + p.n - 1 : int64_t(p.q) - p.t;
}
inline vector<Piece> intersect(vector<Piece> a, vector<Piece> b) {
    auto key = [](const Piece& p) { return std::make_tuple(p.reverse, diagonal(p)); };
    auto sort = [&](vector<Piece>& v) {
        std::sort(v.begin(), v.end(), [&](const Piece& p, const Piece& r) {
            return key(p) != key(r) ? key(p) < key(r) : p.q < r.q;
        });
    };
    sort(a);
    sort(b);
    vector<Piece> out;
    size_t i = 0, j = 0;
    while (i < a.size() && j < b.size()) {
        auto p = a[i], r = b[j];
        if (key(p) < key(r)) {
            ++i;
            continue;
        }
        if (key(r) < key(p)) {
            ++j;
            continue;
        }
        int l = std::max(p.q, r.q), h = std::min(p.q + p.n, r.q + r.n);
        if (l < h)
            out.push_back({l, partner_start(p.q, p.t, p.n, p.reverse, l, h), h - l, p.reverse});
        if (p.q + p.n <= r.q + r.n)
            ++i;
        if (r.q + r.n <= p.q + p.n)
            ++j;
    }
    return out;
}
}  // namespace projection
