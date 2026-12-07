// Complete the reciprocal-best anchors using only unclaimed, original paired columns.
// Each list is external-sorted in bounded chunks; coordinate ties use an unordered
// pair of loci so exchanging the FASTAs gives the inverse projection.
struct Residual {
    int64_t rank, score;
    int paired, id;
    Piece p;
};
struct Remaining {
    const vector<Pair>& pairs;
    vector<int> qname, tname;
    vector<Free> qfree, tfree;
    int64_t initial = 0, added = 0;
    Remaining(const vector<Pair>& ps, const Fasta& q, const Fasta& t) : pairs(ps) {
        std::map<string, int> names;
        for (auto& s : q.seq)
            names.emplace(s.name, 0);
        for (auto& s : t.seq)
            names.emplace(s.name, 0);
        int code = 0;
        for (auto& entry : names)
            entry.second = code++;
        for (auto& s : q.seq) {
            qname.push_back(names.at(s.name));
            qfree.emplace_back(s.length);
        }
        for (auto& s : t.seq) {
            tname.push_back(names.at(s.name));
            tfree.emplace_back(s.length);
        }
    }
    auto key(const Residual& r) const {
        const auto& pair = pairs[r.id];
        auto a = std::make_pair(qname[pair.q], r.p.q), b = std::make_pair(tname[pair.t], r.p.t);
        if (b < a)
            std::swap(a, b);
        return std::make_tuple(-r.rank, -r.score, -r.paired, -r.p.n, a, b, r.p.reverse);
    }
    static bool possible(const Free& f, int lo, int hi) {
        auto next = f.spans.lower_bound(hi);
        return next != f.spans.begin() && std::prev(next)->second > lo;
    }
    template <class F> static void visit(const Free& f, int lo, int hi, F action) {
        auto it = f.spans.upper_bound(lo);
        if (it != f.spans.begin() && std::prev(it)->second > lo)
            --it;
        for (; it != f.spans.end() && it->first < hi; ++it)
            action(std::max(lo, it->first), std::min(hi, it->second));
    }
    template <class F> void available(size_t id, Piece p, F action) const {
        const auto& pair = pairs[id];
        const auto& q = qfree[pair.q];
        const auto& t = tfree[pair.t];
        if (!possible(t, p.t, p.t + p.n))
            return;
        visit(q, p.q, p.q + p.n, [&](int qlo, int qhi) {
            int tlo = partner_start(p.q, p.t, p.n, p.reverse, qlo, qhi);
            visit(t, tlo, tlo + (qhi - qlo), [&](int lo, int hi) {
                action(
                    Piece{partner_start(p.t, p.q, p.n, p.reverse, lo, hi), lo, hi - lo, p.reverse});
            });
        });
    }
    void occupy(size_t id, Piece p) {
        int qn = 0, tn = 0;
        auto& pair = pairs[id];
        qfree[pair.q].take(p.q, p.q + p.n, [&](int a, int b) { qn += b - a; });
        tfree[pair.t].take(p.t, p.t + p.n, [&](int a, int b) { tn += b - a; });
        require(qn == p.n && tn == p.n, "Strict assignment reuses an endpoint");
    }
};
inline std::pair<int64_t, int64_t> complete(const fs::path& work, const vector<Pair>& pairs,
                                            const Fasta& query, const Fasta& target, int threads) {
    Remaining avail(pairs, query, target);
    vector<Bytes> weights;
    vector<vector<fs::path>> paths(pairs.size());
    for (size_t id = 0; id < pairs.size(); ++id) {
        auto qp = temp(work, 'Q', id), tp = temp(work, 'T', id);
        auto locked = intersect(read_vec<Piece>(qp), read_vec<Piece>(tp));
        compact(locked);
        for (auto p : locked) {
            avail.occupy(id, p);
            avail.initial += p.n;
        }
        write_vec(temp(work, 'L', id), locked);
        fs::remove(qp);
        fs::remove(tp);
        weights.push_back(3 * pairs[id].bytes + (8 << 20));
    }
    const size_t chunk = 65536;
    schedule(weights, threads, [&](size_t id) {
        auto& pair = pairs[id];
        Mapping file(pair.path);
        auto rp = temp(work, 'r', id);
        auto rank = read_vec<int64_t>(rp);
        fs::remove(rp);
        size_t row = 0;
        vector<Residual> pending;
        pending.reserve(chunk);
        auto spill = [&] {
            if (pending.empty())
                return;
            std::sort(pending.begin(), pending.end(), [&](const Residual& a, const Residual& b) {
                return avail.key(a) < avail.key(b);
            });
            auto path =
                work / ("run-" + std::to_string(id) + "-" + std::to_string(paths[id].size()));
            write_vec(path, pending);
            paths[id].push_back(std::move(path));
            pending.clear();
        };
        parse(file, query.seq[pair.q], target.seq[pair.t], [&](Block b) {
            if (!b.paired)
                return;
            require(row < rank.size(), "Missing chain score");
            b.rank = rank[row++];
            if (!avail.possible(avail.qfree[pair.q], b.q, b.e) ||
                !avail.possible(avail.tfree[pair.t], b.t, b.u))
                return;
            int q = b.rev ? b.e : b.q, t = b.t;
            operations({file.data + b.off, b.len}, [&](int k, char op) {
                if (op == 'm')
                    avail.available(id, {b.rev ? q - k : q, t, k, b.rev}, [&](Piece p) {
                        pending.push_back({b.rank, b.score, b.paired, int(id), p});
                        if (pending.size() == chunk)
                            spill();
                    });
                if (op != 'd')
                    q += b.rev ? -k : k;
                if (op != 'i')
                    t += k;
            });
        });
        require(row == rank.size(), "Stale chain score");
        spill();
    });
    size_t total = 0;
    for (auto& group : paths)
        total += group.size();
    vector<Source<Residual>> src;
    src.reserve(total);
    auto later = [&](size_t a, size_t b) { return avail.key(src[a].f) > avail.key(src[b].f); };
    std::priority_queue<size_t, vector<size_t>, decltype(later)> queue(later);
    for (auto& group : paths)
        for (auto& path : group) {
            src.emplace_back(path, 0, 0, total > stream_limit(1));
            if (src.back().next())
                queue.push(src.size() - 1);
        }
    vector<vector<Piece>> buffers(pairs.size());
    vector<Piece> clips;
    auto flush = [&](size_t id) {
        auto& b = buffers[id];
        if (b.empty())
            return;
        std::ofstream out(temp(work, 'L', id), std::ios::binary | std::ios::app);
        out.exceptions(std::ios::badbit | std::ios::failbit);
        out.write(reinterpret_cast<const char*>(b.data()), b.size() * sizeof(Piece));
        out.close();
        b.clear();
    };
    auto accept = [&](size_t id, Piece p) {
        clips.clear();
        avail.available(id, p, [&](Piece s) { clips.push_back(s); });
        for (auto s : clips) {
            avail.occupy(id, s);
            avail.added += s.n;
            buffers[id].push_back(s);
            if (buffers[id].size() == 512)
                flush(id);
        }
    };
    auto pop = [&]() {
        size_t i = queue.top();
        queue.pop();
        auto r = src[i].f;
        if (src[i].next())
            queue.push(i);
        return r;
    };
    while (!queue.empty()) {
        auto a = pop();
        auto k = avail.key(a);
        Residual b{};
        bool mirror = false;
        while (!queue.empty() && avail.key(src[queue.top()].f) == k) {
            auto r = pop();
            if (r.id != a.id || r.p.q != a.p.q || r.p.t != a.p.t) {
                b = r;
                mirror = true;
            }
        }
        if (!mirror) {
            accept(a.id, a.p);
            continue;
        }
        if (a.id != b.id || a.p.q + a.p.n <= a.p.t || a.p.t + a.p.n <= a.p.q) {
            accept(a.id, a.p);
            accept(b.id, b.p);
            continue;
        }
        // Self-comparison: overlapping mirror spans have exactly equal rank.
        // Visit unordered single-base pairs in ascending endpoint order. A pair
        // and its transpose use disjoint endpoints when the two positions differ.
        int low = 0, high = a.p.n - 1;
        auto coords = [&](int i) {
            return std::make_pair(a.p.q + i, a.p.t + (a.p.reverse ? a.p.n - 1 - i : i));
        };
        while (low <= high) {
            auto l = coords(low), h = coords(high);
            auto canonical = [](std::pair<int, int> v) {
                if (v.second < v.first)
                    std::swap(v.first, v.second);
                return v;
            };
            int i = canonical(l) <= canonical(h) ? low++ : high--;
            auto xy = coords(i);
            accept(a.id, {xy.first, xy.second, 1, a.p.reverse});
            accept(b.id, {xy.second, xy.first, 1, b.p.reverse});
        }
    }
    src.clear();
    for (size_t id = 0; id < pairs.size(); ++id) {
        flush(id);
        for (const auto& p : paths[id])
            fs::remove(p);
    }
    return {avail.initial, avail.added};
}
