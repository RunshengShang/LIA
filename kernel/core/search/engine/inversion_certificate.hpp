#pragma once
namespace coordinate_validation {
// Verify a simple inversion independently of the exon graph. A proposal has
// two collinear flanks, a reverse middle, and at most one net gap. All three
// joins must have a unique best placement, otherwise use the regular pipeline.
inline standalone::RelationPaths split_inversion(const std::string& q, const std::string& t) {
    int n = q.size(), m = t.size();
    int k = int(std::ceil(std::log(2. * n * m) / std::log(4.)));
    int limit = std::min(n, m);
    if (limit < 8 * k || q.compare(0, k, t, 0, k) || q.compare(n - k, k, t, m - k, k))
        return {};
    int left = k, right = k;
    while (left < limit && q[left] == t[left])
        ++left;
    while (right < limit - left && q[n - right - 1] == t[m - right - 1])
        ++right;
    int mid = limit - left - right;
    if (mid < 6 * k || left < 2 * k || right < 2 * k)
        return {};
    auto match = [&](int x, int y) {
        char z = q[x];
        return (z == 'A' || z == 'C' || z == 'G' || z == 'T') && z == competitive::complement(t[y]);
    };
    // Search for the anti-diagonal with support inside both breakpoints.
    int best = -1, votes = 0, shift = 0;
    for (int s = -k; s <= k; ++s) {
        int count = 0;
        for (int j = k; j < 3 * k; ++j) {
            count += match(left + j, m - right - 1 - j + s);
            count += match(n - right - 1 - j, left + j + s);
        }
        if (count > best) {
            best = count;
            votes = 1;
            shift = s;
        } else if (count == best)
            ++votes;
    }
    if (votes != 1 || best < 3 * k)
        return {};
    const int sum = left + n - right + shift;
    int lo = std::max(left - k, sum - (n - right + k)), hi = std::min(left, sum - (n - right));
    if (lo > hi)
        return {};
    // Move both cuts together. Fixed outer bases match exactly, so minimize
    // the number of mismatches contributed by the two changing reverse edges.
    int cost = 0, mincost = 0, cut = lo;
    votes = 1;
    for (int x = lo; x < hi; ++x) {
        int y = sum - x - 1;
        cost -= !match(x, y + (m - n));
        cost -= !match(y, x);
        if (cost < mincost) {
            mincost = cost;
            cut = x + 1;
            votes = 1;
        } else if (cost == mincost)
            ++votes;
    }
    // Equal-scoring extension through exact microhomology is unidentifiable.
    if (votes != 1)
        return {};
    int l = cut, r = sum - cut, end = r + (m - n);
    int qlen = r - l, tlen = end - l, gap = std::abs(qlen - tlen), nbase = std::min(qlen, tlen);
    if (nbase < 4 * k || gap > nbase / 8)
        return {};
    int qskip = std::max(0, qlen - tlen), tskip = std::max(0, tlen - qlen);
    int mism = 0;
    for (int i = 0; i < nbase; ++i)
        mism += !match(l + i + qskip, end - 1 - i - tskip);
    int bestm = mism, split = 0;
    votes = 1;
    if (gap) {
        for (int i = 0; i < nbase; ++i) {
            mism +=
                int(!match(l + i, end - 1 - i)) - int(!match(l + i + qskip, end - 1 - i - tskip));
            if (mism < bestm) {
                bestm = mism;
                split = i + 1;
                votes = 1;
            } else if (mism == bestm)
                ++votes;
        }
        if (votes != 1 || split < k || nbase - split < k)
            return {};
    }
    // The structural shortcut is restricted to near-identical homologs.
    if (20LL * bestm > nbase)
        return {};
    // Require identity throughout the reverse interior, including any local
    // sequence that a single-gap model would otherwise incorrectly bridge.
    for (int begin = 0; begin < nbase; begin += 2 * k) {
        int len = std::min(2 * k, nbase - begin), bad = 0;
        for (int i = begin; i < begin + len; ++i) {
            bool after = gap && i >= split;
            bad += !match(l + i + (after ? qskip : 0), end - 1 - i - (after ? tskip : 0));
        }
        if (bad > std::max(2, len / 4))
            return {};
    }
    auto cigar = [&](int len) { return std::to_string(len) + "M"; };
    auto inner =
        gap ? cigar(split) + std::to_string(gap) + (qskip ? "I" : "D") + cigar(nbase - split)
            : cigar(nbase);
    return {{0, l, 0, l, false, cigar(l), "left-flank"},
            {l, r, l, end, true, inner, "inverted"},
            {r, n, end, m, false, cigar(n - r), "right-flank"}};
}
}  // namespace coordinate_validation
