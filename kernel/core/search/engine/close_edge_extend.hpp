#pragma once
#include <engine/band_coverage.hpp>

namespace lia_decay {
inline int mode() {
    const char* v = std::getenv("LIA_DECAY_EDGES");
    if (!v || std::string_view(v) == "0")
        return 0;
    if (std::string_view(v) == "1")
        return 1;
    if (std::string_view(v) == "2")
        return 2;
    if (std::string_view(v) == "3")
        return 3;
    if (std::string_view(v) == "4")
        return 4;
    throw std::invalid_argument("Expected endpoint policy 0 through 4");
}
inline bool enabled() {
    return mode() != 0;
}
inline bool replaces_bands() {
    int value = mode();
    return value == 1 || value == 2;
}
constexpr int tile = 4096, step = 96, maximum = 1024;
struct Axis {
    int length;
    BandCoverageAxis paired;
    std::vector<int> spent;
    explicit Axis(int n) : length(n), paired(n), spent((size_t(n) + tile - 1) / tile) {
    }
    int room(int edge, bool right, int limit) const {
        return std::min(limit, right ? length - edge : edge);
    }
    int scan(int edge, bool right, int limit, bool occupied) const {
        int done = 0;
        while (done < limit) {
            int pos = right ? edge + done : edge - 1 - done, off = pos % 64;
            int n = std::min(limit - done, right ? 64 - off : off + 1);
            uint64_t bits = paired.bits[size_t(pos) / 64];
            if (occupied)
                bits = ~bits;
            if (right) {
                bits >>= off;
                if (bits)
                    return done + std::min(n, __builtin_ctzll(bits));
            } else {
                bits <<= (63 - off);
                if (bits)
                    return done + std::min(n, __builtin_clzll(bits));
            }
            done += n;
        }
        return done;
    }
    int free_run(int edge, bool right, int limit) const {
        return scan(edge, right, limit, false);
    }
    int allowance(int edge, bool right, int limit) const {
        int n = 0;
        while (n < limit) {
            int pos = right ? edge + n : edge - 1 - n, bin = pos / tile;
            int hi = int(std::min<int64_t>(length, (int64_t(bin) + 1) * tile));
            int width = hi - bin * tile;
            int length_to_border = right ? hi - pos : pos - bin * tile + 1;
            int take = std::min({limit - n, length_to_border, width - spent[bin]});
            n += take;
            if (take < length_to_border)
                break;
        }
        return n;
    }
    void charge(int a, int b) {
        while (a < b) {
            int bin = a / tile, n = std::min(b - a, tile - a % tile);
            spent[bin] += n;
            a += n;
        }
    }
};
struct Counts {
    uint64_t ends = 0, calls = 0, accepted = 0, paired = 0, qcost = 0, tcost = 0;
    uint64_t island_probes = 0, island_extensions = 0, island_rows = 0, skipped_paired = 0;
    uint64_t clipped_seeds = 0, attached_islands = 0;
};
inline bool clear_base(const SeedViews& masks, bool q, bool rev, int i) {
    const auto* packed = q ? masks.packed_q : masks.packed_t;
    if (packed) {
        if (rev)
            i = packed->length - 1 - i;
        return !(packed->invalid[size_t(i) / 64] & (uint64_t(1) << (i % 64)));
    }
    char c = (q ? masks.q : (rev ? masks.tr : masks.t))[i];
    return c == 'A' || c == 'C' || c == 'G' || c == 'T';
}
struct CigarText {
    std::string text;
    char op = 0;
    int n = 0;
    void flush() {
        if (n) {
            text += std::to_string(n);
            text += op;
            n = 0;
        }
    }
    void add(char c, int length) {
        if (c != op) {
            flush();
            op = c;
        }
        n += length;
    }
};
template <class Path>
void grow(Path& row, bool right, const std::string& q, const std::string& oriented,
          const SeedViews& masks, Axis& qm, Axis& tm, int support, Counts& count) {
    bool rev = row.reverse, tright = right != rev;
    int x = right ? row.qe : row.qs;
    int target = tright ? row.te : row.ts;
    int y = rev ? tm.length - target : target;
    int dx = 0, dy = 0, credit = std::min(192, 16 + support / 4);
    std::vector<std::string> pieces;
    ++count.ends;
    while (credit >= 12 && std::max(dx, dy) < maximum) {
        const int limit = std::min({step, credit, maximum - std::max(dx, dy)});
        int nq = qm.allowance(x, right, qm.room(x, right, limit));
        int nt = tm.allowance(target, tright, tm.room(target, tright, limit));
        const int fq = qm.free_run(x, right, nq), ft = tm.free_run(target, tright, nt);
        // One complete axis of this probe must be new. A copy can legitimately
        // reuse a locus on the other assembly.
        if (fq >= ft)
            nq = fq;
        else
            nt = ft;
        if (std::min(nq, nt) < 12)
            break;
        const int qa = right ? x : x - nq, ta = right ? y : y - nt,
                  physical = tright ? target : target - nt;
        qm.charge(qa, qa + nq);
        tm.charge(physical, physical + nt);
        ++count.calls;
        count.qcost += nq;
        count.tcost += nt;
        auto ext = corridor_flank(std::string_view(q).substr(qa, nq),
                                  std::string_view(oriented).substr(ta, nt), !right);
        if (ext.score < 600 || std::min(ext.nq, ext.nt) < 12)
            break;
        const int sx = right ? x : x - ext.nq, sy = right ? y : y - ext.nt;
        int u = sx, v = sy, m = 0, ident = 0, unmasked = 0;
        for (char op : ext.ops) {
            if (op != 'I' && op != 'D') {
                ++m;
                char c = q[u];
                if (c == oriented[v] && (c == 'A' || c == 'C' || c == 'G' || c == 'T')) {
                    ++ident;
                    unmasked +=
                        clear_base(masks, true, false, u) && clear_base(masks, false, rev, v);
                }
            }
            if (op != 'D')
                ++u;
            if (op != 'I')
                ++v;
        }
        if (m < 12 || 100 * ident < (65 + std::min(15, std::max(dx, dy) / 64)) * m)
            break;
        u = sx;
        v = sy;
        int run = 0;
        auto mark = [&] {
            if (!run)
                return;
            qm.paired.mark(u - run, u);
            if (rev)
                tm.paired.mark(tm.length - v, tm.length - v + run);
            else
                tm.paired.mark(v - run, v);
            run = 0;
        };
        for (char op : ext.ops) {
            if (op == 'I' || op == 'D')
                mark();
            else
                ++run;
            if (op != 'D')
                ++u;
            if (op != 'I')
                ++v;
        }
        mark();
        pieces.push_back(std::move(ext.ops));
        dx += ext.nq;
        dy += ext.nt;
        count.paired += m;
        x += right ? ext.nq : -ext.nq;
        y += right ? ext.nt : -ext.nt;
        target += tright ? ext.nt : -ext.nt;
        credit = 3 * credit / 4 - 24 + std::min(64, unmasked / 2);
        if (ext.nq < nq && ext.nt < nt)
            break;
    }
    if (!dx)
        return;
    ++count.accepted;
    CigarText merged;
    auto tip = [&](const std::string& ops) {
        for (char op : ops)
            merged.add(op == 'I' || op == 'D' ? op : 'M', 1);
    };
    if (!right)
        for (auto it = pieces.rbegin(); it != pieces.rend(); ++it)
            tip(*it);
    lia_encoded::each(row.cigar, [&](int n, char op) { merged.add(op, n); });
    if (right)
        for (const auto& part : pieces)
            tip(part);
    merged.flush();
    row.cigar = merged.text;
    if (right)
        row.qe += dx;
    else
        row.qs -= dx;
    if (tright)
        row.te += dy;
    else
        row.ts -= dy;
}
#include <engine/edge_islands.hpp>
template <class Paths>
void extend(Paths& paths, const std::string& q, const std::string& t, const std::string& rc,
            const SeedViews& masks) {
    if (paths.empty())
        return;
    Axis qm(int(q.size())), tm(int(t.size()));
    Counts count;
    for (const auto& row : paths) {
        int x = row.qs, y = row.reverse ? tm.length - row.te : row.ts;
        lia_encoded::each(row.cigar, [&](int n, char op) {
            if (op != 'D' && op != 'I') {
                qm.paired.mark(x, x + n);
                if (row.reverse)
                    tm.paired.mark(tm.length - y - n, tm.length - y);
                else
                    tm.paired.mark(y, y + n);
            }
            if (op != 'D')
                x += n;
            if (op != 'I')
                y += n;
        });
    }
    // Long anchors are offered their own edges first. A successful row may
    // grow across an upper threshold but can never be visited in a later bin.
    for (auto bounds : {std::pair<int, int>{512, std::numeric_limits<int>::max()},
                        {128, 512},
                        {48, 128},
                        {12, 48}}) {
        for (auto& row : paths) {
            const int span = std::min(int(row.qe - row.qs), int(row.te - row.ts));
            if (span < bounds.first || span >= bounds.second)
                continue;
            const std::string& strand = row.reverse ? rc : t;
            grow(row, false, q, strand, masks, qm, tm, span, count);
            grow(row, true, q, strand, masks, qm, tm, span, count);
        }
    }
    if (mode() == 2 || mode() == 4)
        islands(paths, q, t, rc, masks, qm, tm, count);
    if (count.qcost > q.size() || count.tcost > t.size())
        throw std::logic_error("Exceeded outward search budget");
    if (std::getenv("LIA_EDGE_COUNTS"))
        std::cerr << "edge_decay ends=" << count.ends << " calls=" << count.calls
                  << " extended_ends=" << count.accepted << " new_M=" << count.paired
                  << " query_visits=" << count.qcost << " target_visits=" << count.tcost
                  << " added_rows=" << count.island_rows << " island_probes=" << count.island_probes
                  << " island_extensions=" << count.island_extensions
                  << " skipped_paired=" << count.skipped_paired
                  << " clipped_seeds=" << count.clipped_seeds
                  << " attached_islands=" << count.attached_islands << '\n';
}
}  // namespace lia_decay
