#pragma once
// Independent nucleotide evidence for a proposed translated placement and
// joint breakpoint placement between two flanks of an inverted segment.
namespace coordinate_validation {
using Point = competitive::Point;
using Paths = standalone::RelationPaths;

struct Anchor {
    int first, last, diagonal;
    bool reverse;
};

inline void refine(const std::string& q, const std::string& t, Paths& paths) {
    if (paths.empty())
        return;
    bool plus = false, minus = false;
    for (const auto& p : paths) {
        plus |= !p.reverse;
        minus |= p.reverse;
    }
    auto points = standalone::competitive_points(paths);
    // competitive_points already guarantees query-coordinate order.
    // Composition-adjusted match probability under unrelated sequences.
    double qc[256] = {}, tc[256] = {};
    for (unsigned char c : q)
        ++qc[c];
    for (unsigned char c : t)
        ++tc[c];
    double chance[2] = {};
    for (unsigned char c : std::string("ACGT")) {
        chance[0] += qc[c] * tc[c];
        chance[1] += qc[c] * tc[(unsigned char)competitive::complement(c)];
    }
    const double search = 2. * q.size() * t.size();
    double hit[2][3], miss[2][3];
    for (int s = 0; s < 2; ++s) {
        const double null = std::clamp(chance[s] / (double(q.size()) * t.size()), 0.01, 0.99);
        int k = 0;
        for (double f : {0.4, 0.65, 0.87}) {
            const double homolog = null + (1 - null) * f;
            hit[s][k] = std::log(homolog / null);
            miss[s][k] = std::log((1 - homolog) / (1 - null));
            ++k;
        }
    }
    auto equal = [&](int x, int y, bool rev) {
        char c = q[x];
        return (c == 'A' || c == 'C' || c == 'G' || c == 'T') &&
               c == (rev ? competitive::complement(t[y]) : t[y]);
    };
    const double evidence = std::log(3. * search);
    const int word = std::max(4, int(std::ceil(std::log(search) / std::log(4.))));
    std::vector<Anchor> anchors;
    bool supported = false;
    double odds[3] = {};
    int exact = 0, previous = -2, previous_target = -2;
    bool prev_rev = false;
    for (const auto& p : points) {
        bool continuous = p.q == previous + 1 && p.reverse == prev_rev &&
                          p.t == previous_target + (p.reverse ? -1 : 1);
        if (!continuous) {
            exact = 0;
            std::fill(odds, odds + 3, 0.);
        }
        bool same = equal(p.q, p.t, p.reverse);
        if (!supported) {
            for (int k = 0; k < 3; ++k) {
                odds[k] = std::max(0., odds[k] + (same ? hit[p.reverse][k] : miss[p.reverse][k]));
                supported |= odds[k] >= evidence;
            }
            if (supported && !(plus && minus))
                return;
        }
        exact = same ? exact + 1 : 0;
        if (plus && minus && exact >= word) {
            int mid = p.q - word / 2;
            int diag = p.reverse ? p.t + p.q : p.t - p.q;
            if (!anchors.empty() && exact > word)
                anchors.back().last = mid;
            else
                anchors.push_back({mid, mid, diag, p.reverse});
        }
        previous = p.q;
        previous_target = p.t;
        prev_rev = p.reverse;
    }
    if (!supported) {
        paths.clear();
        return;
    }
    if (anchors.size() < 3)
        return;
    // Validate a two-break inversion against both outer flanks. Coordinates
    // are oriented so the outside flanks run forward, including on the minus strand.
    bool outer = anchors.front().reverse;
    std::vector<size_t> transitions;
    for (size_t i = 1; i < anchors.size(); ++i)
        if (anchors[i].reverse != anchors[i - 1].reverse)
            transitions.push_back(i);
    if (transitions.size() != 2 || anchors.back().reverse != outer)
        return;
    size_t left = transitions[0], right = transitions[1];
    auto& a = anchors[left - 1];
    auto& b = anchors[left];
    auto& c = anchors[right - 1];
    auto& d = anchors[right];
    auto diag = [&](const Anchor& u) {
        return outer ? int(t.size()) - 1 - u.diagonal : u.diagonal;
    };
    int sum = diag(b) + 1 - diag(d);
    if (sum != diag(c) + 1 - diag(a))
        return;
    int low = std::max(a.last + 1, sum - d.first), high = std::min(b.first, sum - c.last - 1);
    if (low > high)
        return;
    std::vector<int> pos(q.size(), -1);
    std::vector<bool> rev(q.size());
    for (const auto& p : points) {
        if (pos[p.q] >= 0)
            return;
        pos[p.q] = p.t;
        rev[p.q] = p.reverse;
    }
    auto at = [&](const Anchor& u, int x) { return u.reverse ? u.diagonal - x : u.diagonal + x; };
    auto val = [&](const Anchor& u, int x) {
        int y = at(u, x);
        return y < 0 || y >= int(t.size()) ? -1000000 : (equal(x, y, u.reverse) ? 2 : -3);
    };
    auto now = [&](int x) { return pos[x] < 0 ? 0 : (equal(x, pos[x], rev[x]) ? 2 : -3); };
    bool changed = false;
    auto assign = [&](const Anchor& u, int x) {
        pos[x] = at(u, x);
        rev[x] = u.reverse;
        changed = true;
    };
    // Bridges bracketed by independent exact words on the same diagonal may
    // displace a spurious opposite-strand block inside the inversion.
    for (size_t i = 1; i < anchors.size(); ++i) {
        const auto& u = anchors[i - 1];
        const auto& v = anchors[i];
        if (u.reverse != v.reverse || u.diagonal != v.diagonal)
            continue;
        int gain = 0;
        for (int x = u.last + 1; x < v.first; ++x)
            gain += val(u, x) - now(x);
        if (gain > 0)
            for (int x = u.last + 1; x < v.first; ++x)
                assign(u, x);
    }
    int z = low, best = low, score = 0, bestscore = 0;
    for (; z < high; ++z) {
        score += val(a, z) - val(b, z) + val(d, sum - z - 1) - val(c, sum - z - 1);
        if (score > bestscore) {
            bestscore = score;
            best = z + 1;
        }
    }
    int gain = 0;
    for (int x = a.last + 1; x < b.first; ++x)
        gain += val(x < best ? a : b, x) - now(x);
    for (int x = c.last + 1; x < d.first; ++x)
        gain += val(x < sum - best ? c : d, x) - now(x);
    if (gain > 0) {
        for (int x = a.last + 1; x < b.first; ++x)
            assign(x < best ? a : b, x);
        for (int x = c.last + 1; x < d.first; ++x)
            assign(x < sum - best ? c : d, x);
    }
    if (!changed)
        return;
    std::vector<bool> used(t.size());
    std::vector<Point> result;
    result.reserve(points.size());
    for (int x = 0; x < int(q.size()); ++x)
        if (pos[x] >= 0) {
            if (pos[x] >= int(t.size()) || used[pos[x]])
                return;
            used[pos[x]] = true;
            result.push_back({x, pos[x], rev[x]});
        }
    paths = standalone::compact_output(standalone::competitive_paths(result));
}
}  // namespace coordinate_validation
