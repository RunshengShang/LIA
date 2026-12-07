#pragma once

// Applied after selection, with one output row for each first-pass row.
namespace fixed_row_ends {
inline int mode() {
    const char* value = std::getenv("LIA_FIXED_ROW_ENDS");
    if (!value || std::string_view(value) == "0")
        return 0;
    if (std::string_view(value) == "1")
        return 1;
    if (std::string_view(value) == "2")
        return 2;
    throw std::invalid_argument("Invalid fixed-row endpoint mode");
}

// A bounded ungapped extension can follow a trusted endpoint through a short
// mismatch, including when space runs out before an affine probe would start.
template <class Path>
int extend_tip(Path& row, bool right, const std::string& q, const std::string& strand,
               const SeedViews& masks, lia_decay::Axis& query, lia_decay::Axis& target) {
    const bool reverse = row.reverse;
    const int x = right ? row.qe : row.qs;
    const int y =
        reverse ? target.length - int(right ? row.ts : row.te) : int(right ? row.te : row.ts);
    int terminal = 0;
    bool first = true;
    lia_encoded::each(row.cigar, [&](int n, char op) {
        if (first || right)
            terminal = op == 'I' || op == 'D' ? 0 : n;
        first = false;
    });
    if (terminal < 6)
        return 0;
    int seed_matches = 0;
    for (int i = 0; i < 6; ++i) {
        int offset = right ? -1 - i : i;
        seed_matches += base(q[x + offset]) >= 0 && q[x + offset] == strand[y + offset];
    }
    if (seed_matches < 5)
        return 0;
    const int limit = std::min({96, right ? query.length - x : x, right ? target.length - y : y});
    int score = 0, peak = 0, accepted = 0, matches = 0, clear = 0, letters = 0, best_score = 0;
    for (int i = 0; i < limit; ++i) {
        int offset = right ? i : -1 - i;
        int qpos = x + offset, tpos = y + offset,
            physical = reverse ? target.length - 1 - tpos : tpos;
        if (query.paired.full(qpos, qpos + 1) && target.paired.full(physical, physical + 1))
            break;
        int a = base(q[qpos]), b = base(strand[tpos]);
        if (a < 0 || b < 0)
            break;
        const bool same = a == b;
        score += same ? 2 : -3;
        peak = std::max(peak, score);
        if (score < 0 || peak - score > 6)
            break;
        if (!same)
            continue;
        ++matches;
        letters |= 1 << a;
        clear += lia_decay::clear_base(masks, true, false, qpos) &&
                 lia_decay::clear_base(masks, false, reverse, tpos);
        int span = i + 1;
        if (matches >= 5 && 4 * matches >= 3 * span && clear >= 2 && (letters & (letters - 1)) &&
            score >= best_score) {
            accepted = span;
            best_score = score;
        }
    }
    if (!accepted)
        return 0;
    int lo = right ? x : x - accepted;
    int to = right ? y : y - accepted;
    query.paired.mark(lo, lo + accepted);
    int physical = reverse ? target.length - to - accepted : to;
    target.paired.mark(physical, physical + accepted);
    lia_decay::CigarText text;
    if (!right)
        text.add('M', accepted);
    lia_encoded::each(row.cigar, [&](int n, char op) { text.add(op, n); });
    if (right)
        text.add('M', accepted);
    text.flush();
    row.cigar = text.text;
    if (right)
        row.qe += accepted;
    else
        row.qs -= accepted;
    if (right != reverse)
        row.te += accepted;
    else
        row.ts -= accepted;
    return accepted;
}

template <class Paths>
void extend(Paths& paths, const std::string& q, const std::string& t, const std::string& rc,
            const SeedViews& masks, int policy) {
    if (paths.empty())
        return;
    lia_decay::Axis query(int(q.size())), target(int(t.size()));
    for (const auto& row : paths) {
        int x = row.qs, y = row.reverse ? target.length - row.te : row.ts;
        lia_encoded::each(row.cigar, [&](int n, char op) {
            if (op != 'D' && op != 'I') {
                query.paired.mark(x, x + n);
                int physical = row.reverse ? target.length - y - n : y;
                target.paired.mark(physical, physical + n);
            }
            if (op != 'D')
                x += n;
            if (op != 'I')
                y += n;
        });
    }
    lia_decay::Counts stats;
    // Keep the row order. Longer anchors get first access to unpaired bases.
    for (auto bounds : {std::pair<int, int>{512, std::numeric_limits<int>::max()},
                        {128, 512},
                        {48, 128},
                        {12, 48}}) {
        for (auto& row : paths) {
            int span = std::min(int(row.qe - row.qs), int(row.te - row.ts));
            if (span < bounds.first || span >= bounds.second)
                continue;
            const auto& strand = row.reverse ? rc : t;
            lia_decay::grow(row, false, q, strand, masks, query, target, span, stats);
            lia_decay::grow(row, true, q, strand, masks, query, target, span, stats);
        }
    }
    uint64_t tips = 0, tip_columns = 0;
    if (policy == 2)
        for (auto& row : paths) {
            const auto& strand = row.reverse ? rc : t;
            for (bool right : {false, true}) {
                int added = extend_tip(row, right, q, strand, masks, query, target);
                tips += added != 0;
                tip_columns += added;
            }
        }
    if (std::getenv("LIA_EDGE_COUNTS"))
        std::cerr << "fixed_row_ends rows=" << paths.size() << " affine_ends=" << stats.accepted
                  << " affine_M=" << stats.paired << " tip_ends=" << tips
                  << " tip_M=" << tip_columns << '\n';
}
}  // namespace fixed_row_ends
