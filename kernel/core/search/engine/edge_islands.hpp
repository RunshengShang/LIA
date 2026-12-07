#pragma once
// Included inside lia_decay. A disconnected island receives its own coordinates.
// Occupied sequence between the parent and the island is never aligned.
struct IslandSeed {
    int x = 0, y = 0, length = 0, score = 0;
};
inline unsigned focused_gapfill() {
    const char* v = std::getenv("LIA_FOCUSED_GAPFILL");
    if (!v)
        return 0;
    if (v[0] >= '0' && v[0] <= '3' && v[1] == 0)
        return unsigned(v[0] - '0');
    throw std::invalid_argument("Unknown gap-fill policy");
}
// A seed can be wholly new even if extending it crosses a previously
// reported tract. Keep the supported portion containing the original seed.
inline IslandSeed novel_seed(IslandSeed hit, int x, int y, std::string_view q, std::string_view t,
                             Axis& qm, Axis& tm, int qa, int ta, bool rev) {
    const int qstart = qa + x, tstart = ta + y, nt = tm.length;
    const int left = x - hit.x, right = hit.length - left - 13;
    if (left < 0 || right < 0)
        return {};
    IslandSeed best;
    auto offer = [&](int lo, int hi) {
        int n = lo + 13 + hi;
        if (n < 16)
            return;
        int score = 0;
        for (int k = -lo; k < 13 + hi; ++k)
            score += sub(q[x + k], t[y + k]);
        if (score > best.score)
            best = {x - lo, y - lo, n, score};
    };
    if (qm.free_run(qstart, true, 13) == 13)
        offer(qm.free_run(qstart, false, left), qm.free_run(qstart + 13, true, right));
    const int edge = rev ? nt - tstart : tstart;
    if (tm.free_run(edge, !rev, 13) == 13)
        offer(tm.free_run(edge, rev, left), tm.free_run(edge + (rev ? -13 : 13), !rev, right));
    return best;
}
template <class Path>
bool attach_island(Path& parent, const Path& found, bool right, const std::string& q,
                   const std::string& strand, Axis& qm, Axis& tm, Counts& count) {
    const auto& a = right ? parent : found;
    const auto& b = right ? found : parent;
    const bool rev = parent.reverse;
    int x = a.qe, y = rev ? tm.length - a.ts : a.te;
    int dx = int(b.qs) - x, dy = (rev ? tm.length - int(b.te) : int(b.ts)) - y;
    if (std::min(dx, dy) < 0 || std::max(dx, dy) > 64 || std::abs(dx - dy) > 12)
        return false;
    std::string bridge_ops;
    if (dx || dy) {
        if (!dx || !dy)
            return false;
        int phys = rev ? tm.length - y - dy : y;
        if (qm.free_run(x, true, dx) != dx && tm.free_run(phys, true, dy) != dy)
            return false;
        if (qm.allowance(x, true, dx) != dx || tm.allowance(phys, true, dy) != dy)
            return false;
        qm.charge(x, x + dx);
        tm.charge(phys, phys + dy);
        count.qcost += dx;
        count.tcost += dy;
        auto qs = std::string_view(q).substr(x, dx), ts = std::string_view(strand).substr(y, dy);
        auto forward = corridor_flank(qs, ts, false);
        if (forward.score <= 0 || forward.nq != dx || forward.nt != dy)
            return false;
        auto backward = corridor_flank(qs, ts, true);
        if (backward.nq != dx || backward.nt != dy || backward.ops != forward.ops)
            return false;
        bridge_ops = std::move(forward.ops);
        int i = 0, j = 0, same = 0, paired = 0;
        for (char op : bridge_ops) {
            if (op != 'I' && op != 'D') {
                ++paired;
                same += base(qs[i]) >= 0 && qs[i] == ts[j];
            }
            if (op != 'D')
                ++i;
            if (op != 'I')
                ++j;
        }
        if (!paired || 3 * same < 2 * paired)
            return false;
    }
    CigarText combined;
    lia_encoded::each(a.cigar, [&](int n, char op) { combined.add(op, n); });
    for (char op : bridge_ops) {
        if (op != 'I' && op != 'D') {
            op = 'M';
            qm.paired.mark(x, x + 1);
            int pos = rev ? tm.length - 1 - y : y;
            tm.paired.mark(pos, pos + 1);
            ++count.paired;
        }
        combined.add(op, 1);
        if (op != 'D')
            ++x;
        if (op != 'I')
            ++y;
    }
    lia_encoded::each(b.cigar, [&](int n, char op) { combined.add(op, n); });
    combined.flush();
    const int qs = a.qs, qe = b.qe, ts = rev ? int(b.ts) : int(a.ts),
              te = rev ? int(a.te) : int(b.te);
    parent.qs = qs;
    parent.qe = qe;
    parent.ts = ts;
    parent.te = te;
    parent.cigar = combined.text;
    ++count.attached_islands;
    return true;
}
template <class Paths>
bool island(Paths& extra, std::string_view q, std::string_view t, const SeedViews& masks, Axis& qm,
            Axis& tm, int qa, int ta, bool rev, int distance, Counts& count, unsigned policy) {
    using Word = std::pair<unsigned, int>;
    std::array<Word, 192> words;
    int nw = 0;
    gap_words(q, 2, [&](int x, unsigned word) { words[nw++] = {word, x}; });
    std::sort(words.begin(), words.begin() + nw);
    struct Pick {
        int x, y, drift;
    };
    std::array<Pick, 4> picks{};
    int used = 0;
    gap_words(t, 1, [&](int y, unsigned word) {
        auto at = std::lower_bound(words.begin(), words.begin() + nw, Word{word, -1});
        if (at == words.begin() + nw || at->first != word ||
            (at + 1 != words.begin() + nw && (at + 1)->first == word))
            return;
        int x = at->second, px = qa + x, py = ta + y, phys = rev ? tm.length - py - 13 : py;
        if (qm.free_run(px, true, 13) < 13 && tm.free_run(phys, true, 13) < 13)
            return;
        if (distance > 256 &&
            (!clear_base(masks, true, false, px + 6) || !clear_base(masks, false, rev, py + 6)))
            return;
        int drift = std::abs(x - y);
        for (int i = 0; i < used; ++i)
            if (picks[i].x - picks[i].y == x - y)
                return;
        Pick candidate{x, y, drift};
        if (used < 4) {
            picks[used++] = candidate;
            return;
        }
        auto worst = std::max_element(picks.begin(), picks.end(),
                                      [](auto a, auto b) { return a.drift < b.drift; });
        if (drift < worst->drift)
            *worst = candidate;
    });
    IslandSeed best;
    std::array<IslandSeed, 4> hits;
    for (int i = 0; i < used; ++i) {
        auto hit = ungapped(q, t, picks[i].x, picks[i].y, 13, false);
        hits[i] = {hit.q, hit.t, hit.length, hit.score};
        if (hit.score > best.score)
            best = hits[i];
    }
    int ax = qa + best.x, ay = ta + best.y, phys = rev ? tm.length - ay - best.length : ay;
    // Clip on one wholly free axis before running either affine extension.
    bool qfree = qm.free_run(ax, true, best.length) == best.length;
    bool tfree = tm.free_run(phys, true, best.length) == best.length;
    if (best.score < 30 || best.length < 16 || (!qfree && !tfree)) {
        if (!(policy & 1))
            return false;
        IslandSeed rescue;
        for (int i = 0; i < used; ++i) {
            auto candidate = novel_seed(hits[i], picks[i].x, picks[i].y, q, t, qm, tm, qa, ta, rev);
            if (candidate.score > rescue.score)
                rescue = candidate;
        }
        if (rescue.score < 30 || rescue.length < 16)
            return false;
        best = rescue;
        ax = qa + best.x;
        ay = ta + best.y;
        phys = rev ? tm.length - ay - best.length : ay;
        qfree = qm.free_run(ax, true, best.length) == best.length;
        ++count.clipped_seeds;
    }
    int lq = best.x, lt = best.y, rq = int(q.size()) - best.x - best.length,
        rt = int(t.size()) - best.y - best.length;
    if (qfree) {
        lq = qm.free_run(ax, false, lq);
        rq = qm.free_run(ax + best.length, true, rq);
    } else {
        lt = tm.free_run(rev ? phys + best.length : phys, rev, lt);
        rt = tm.free_run(rev ? phys : phys + best.length, !rev, rt);
    }
    ++count.island_extensions;
    auto left = corridor_flank(q.substr(best.x - lq, lq), t.substr(best.y - lt, lt), true);
    auto right = corridor_flank(q.substr(best.x + best.length, rq),
                                t.substr(best.y + best.length, rt), false);
    int score = left.score + right.score;
    for (int i = 0; i < best.length; ++i)
        score += competitive::substitution(q[best.x + i], t[best.y + i]);
    if (score < 3000 + distance / 2)
        return false;
    int u = ax - left.nq, v = ay - left.nt, qs = u, ts = v;
    CigarText cg;
    auto run = [&](char op, int n) {
        if (op != 'I' && op != 'D') {
            op = 'M';
            qm.paired.mark(u, u + n);
            if (rev)
                tm.paired.mark(tm.length - v - n, tm.length - v);
            else
                tm.paired.mark(v, v + n);
            count.paired += n;
        }
        cg.add(op, n);
        if (op != 'D')
            u += n;
        if (op != 'I')
            v += n;
    };
    for (char op : left.ops)
        run(op, 1);
    run('M', best.length);
    for (char op : right.ops)
        run(op, 1);
    cg.flush();
    extra.push_back({qs, u, rev ? tm.length - v : ts, rev ? tm.length - ts : v, rev, cg.text, ""});
    ++count.island_rows;
    return true;
}
template <class Paths>
void islands(Paths& paths, const std::string& q, const std::string& t, const std::string& rc,
             const SeedViews& masks, Axis& qm, Axis& tm, Counts& count) {
    Paths extra;
    const unsigned policy = focused_gapfill();
    for (auto bounds :
         {std::pair<int, int>{512, std::numeric_limits<int>::max()}, {128, 512}, {48, 128}}) {
        for (auto& row : paths) {
            int span = std::min(int(row.qe - row.qs), int(row.te - row.ts));
            if (span < bounds.first || span >= bounds.second)
                continue;
            const bool rev = row.reverse;
            const auto& strand = rev ? rc : t;
            for (bool right : {false, true}) {
                bool tright = right != rev;
                int x = right ? row.qe : row.qs, ty = tright ? row.te : row.ts;
                int reach = std::min({2048, 128 + 4 * std::min(span, 480), qm.room(x, right, 2048),
                                      tm.room(ty, tright, 2048)});
                int dist = 0;
                for (int probe = 0; probe < 3 && dist + 32 <= reach; ++probe) {
                    int xx = x + (right ? dist : -dist), tt = ty + (tright ? dist : -dist);
                    int jump = std::min(qm.scan(xx, right, reach - dist, true),
                                        tm.scan(tt, tright, reach - dist, true));
                    dist += jump;
                    count.skipped_paired += jump;
                    if (dist + 32 > reach)
                        break;
                    xx = x + (right ? dist : -dist);
                    tt = ty + (tright ? dist : -dist);
                    int width = std::min(reach - dist, 192);
                    int nq = qm.allowance(xx, right, width), nt = tm.allowance(tt, tright, width);
                    if (std::min(nq, nt) < 32)
                        break;
                    int qo = right ? xx : xx - nq, physical = tright ? tt : tt - nt,
                        yo = rev ? tm.length - physical - nt : physical;
                    qm.charge(qo, qo + nq);
                    tm.charge(physical, physical + nt);
                    ++count.island_probes;
                    count.qcost += nq;
                    count.tcost += nt;
                    if (island(extra, std::string_view(q).substr(qo, nq),
                               std::string_view(strand).substr(yo, nt), masks, qm, tm, qo, yo, rev,
                               dist, count, policy)) {
                        if ((policy & 2) &&
                            attach_island(row, extra.back(), right, q, strand, qm, tm, count)) {
                            extra.pop_back();
                            --count.island_rows;
                        }
                        break;
                    }
                    dist += width;
                }
            }
        }
    }
    for (auto& row : extra)
        paths.push_back(std::move(row));
}
