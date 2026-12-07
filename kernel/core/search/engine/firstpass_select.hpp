#pragma once

// Included inside standalone::chromosome, after Match is defined. A selection
// consumes its input candidates. All three callers discard these traces.
template <class Visit> inline void visit_firstpass_hits(std::vector<Match>& hits, Visit visit) {
    auto descending = [](const Match& a, const Match& b) { return a.merit > b.merit; };
    auto consume = [&](Match& hit) {
        visit(hit);
        std::string{}.swap(hit.ops);
    };
    if (hits.size() < 256 || hits.size() > UINT32_MAX) {
        std::stable_sort(hits.begin(), hits.end(), descending);
        for (auto& hit : hits)
            consume(hit);
        return;
    }

    int low = hits.front().merit, high = low, previous = low;
    bool ordered = true;
    for (const auto& hit : hits) {
        ordered &= previous >= hit.merit;
        previous = hit.merit;
        low = std::min(low, hit.merit);
        high = std::max(high, hit.merit);
    }
    if (ordered) {
        for (auto& hit : hits)
            consume(hit);
        return;
    }

    const uint64_t range = uint64_t(int64_t(high) - low) + 1;
    std::vector<uint32_t> order(hits.size());
    if (range <= hits.size() && range <= 65536) {
        // Prefix offsets in descending score order. Inserting candidates in
        // encounter order preserves every tie in the original stable sort.
        auto rank = [high](int merit) { return size_t(int64_t(high) - merit); };
        std::vector<uint32_t> next(static_cast<size_t>(range), 0);
        for (const auto& hit : hits)
            ++next[rank(hit.merit)];
        uint32_t offset = 0;
        for (auto& count : next) {
            const uint32_t size = count;
            count = offset;
            offset += size;
        }
        for (size_t i = 0; i < hits.size(); ++i)
            order[next[rank(hits[i].merit)]++] = static_cast<uint32_t>(i);
    } else {
        for (size_t i = 0; i < hits.size(); ++i)
            order[i] = static_cast<uint32_t>(i);
        std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
            if (hits[a].merit != hits[b].merit)
                return hits[a].merit > hits[b].merit;
            return a < b;
        });
    }
    for (uint32_t i : order)
        consume(hits[i]);
}
