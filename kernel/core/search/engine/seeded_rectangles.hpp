// Select supported subwindows of an unexplained gap before local DP.
inline std::vector<Region> seeded_rectangles(const std::vector<Region>& proposals,
                                             const std::string& q, const std::string& t) {
    constexpr int word = 7, alphabet = 1 << (2 * word);
    auto words = [](const std::string& dna) {
        std::vector<int> keys(dna.size(), -1);
        int key = 0, valid = 0;
        for (int i = 0; i < int(dna.size()); ++i) {
            int base = -1;
            switch (dna[i]) {
            case 'A':
                base = 0;
                break;
            case 'C':
                base = 1;
                break;
            case 'G':
                base = 2;
                break;
            case 'T':
                base = 3;
                break;
            }
            if (base < 0) {
                key = 0;
                valid = 0;
                continue;
            }
            key = ((key << 2) | base) & (alphabet - 1);
            if (++valid < word)
                continue;
            unsigned letters = 0;
            for (int j = 0; j < word; ++j)
                letters |= 1u << ((key >> (2 * j)) & 3);
            if (__builtin_popcount(letters) >= 3)
                keys[i - word + 1] = key;
        }
        return keys;
    };
    const auto query = words(q), forward = words(t), reverse = words(dna::reverse_complement(t));
    std::vector<int> head(alphabet, -1), count(alphabet), touched;
    struct Cluster {
        int first_q, last_q, first_t, last_t, votes;
    };
    std::vector<Region> result;
    std::set<decltype(region_key(Region{}))> seen;
    auto emit = [&](Region r) {
        if (seen.insert(region_key(r)).second)
            result.push_back(r);
    };
    for (const auto& r : proposals) {
        if (area(r) <= 12000) {
            emit(r);
            continue;
        }
        const auto& target = r.reverse ? reverse : forward;
        std::vector<int> next(r.qe - r.qs, -1);
        for (int x = r.qs; x + word <= r.qe; ++x) {
            const int k = query[x];
            if (k < 0)
                continue;
            if (!count[k])
                touched.push_back(k);
            next[x - r.qs] = head[k];
            head[k] = x;
            ++count[k];
        }
        std::map<std::pair<int, int>, Cluster> groups;
        for (int y = r.ts; y + word <= r.te; ++y) {
            const int k = target[y];
            if (k < 0 || count[k] > 6)
                continue;
            for (int x = head[k]; x >= 0; x = next[x - r.qs]) {
                int u = x - int(r.qs), v = y - int(r.ts);
                auto key = std::make_pair(u / 128, (v - u + int(r.qe - r.qs)) / 24);
                auto it = groups.try_emplace(key, Cluster{x, x, y, y, 1});
                if (it.second)
                    continue;
                auto& c = it.first->second;
                if (x >= c.last_q + word && y >= c.last_t + word) {
                    c.last_q = x;
                    c.last_t = y;
                    ++c.votes;
                }
            }
        }
        for (int k : touched) {
            count[k] = 0;
            head[k] = -1;
        }
        touched.clear();
        std::vector<Cluster> supported;
        for (const auto& item : groups)
            if (item.second.votes >= 2)
                supported.push_back(item.second);
        std::stable_sort(supported.begin(), supported.end(),
                         [](const auto& a, const auto& b) { return a.votes > b.votes; });
        for (std::size_t i = 0; i < std::min<std::size_t>(supported.size(), 8); ++i) {
            auto c = supported[i];
            emit({std::max<i64>(r.qs, c.first_q - 64), std::min<i64>(r.qe, c.last_q + word + 64),
                  std::max<i64>(r.ts, c.first_t - 80), std::min<i64>(r.te, c.last_t + word + 80),
                  r.reverse});
        }
    }
    return result;
}
