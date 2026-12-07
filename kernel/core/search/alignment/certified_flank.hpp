// Inside lia_hoxd_extension. The caller has verified fixed-origin extension,
// nonnegative gap costs, zero paired prior and no X-drop.
inline bool certify_diagonal(std::string_view q, std::string_view t, const Config& cfg,
                             Alignment& out) {
    if (q.size() != t.size())
        return false;
    const int n = int(q.size()), cost = cfg.gap_open + cfg.gap_extend;
    if (int64_t(n + 1) * (2 * cfg.band + 1) > cfg.cell_budget)
        return false;
    int deficit = 0, score = 0, best = 0, end = 0;
    for (int i = 0; i < n; ++i) {
        int a = competitive::base(q[i]), b = competitive::base(t[i]);
        if (a < 0 || b < 0)
            return false;
        int reward = substitutions[5 * a + b];
        deficit += substitutions[5 * a + a] - reward;
        // Every path containing a gap scores at most the sum of perfect
        // query-base rewards minus one gap opening and its first extension.
        // Strict inequality preserves every tie decision in the native DP.
        if (deficit >= cost)
            return false;
        score += reward;
        if (score > best) {
            best = score;
            end = i + 1;
        }
    }
    out.score = best;
    out.nq = end;
    out.nt = end;
    out.completed = true;
    out.ops.resize(end);
    for (int i = 0; i < end; ++i)
        out.ops[i] = q[i] == t[i] ? '=' : 'X';
    // Keep the original logical band-cell budget, including column zero.
    const int band = std::min(n, cfg.band);
    out.cells = int64_t(n) * (2 * band + 1) - int64_t(band) * band;
    return true;
}
