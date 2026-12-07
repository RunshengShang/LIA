// A reciprocal raw neighborhood protects even a short exon with no adjacent
// selected run. Every unprotected run still participates in local corroboration.
struct Run {
    int begin, end;
    std::int64_t paired;
    bool seed;
    bool one_axis;
};
#include "corroborate.hpp"

void refine_selection(const std::vector<Block>& input, continuity::Assignment& selected,
                      int orphan_bp = 0) {
    std::vector<Block> blocks;
    std::vector<size_t> original;
    for (size_t i = 0; i < input.size(); ++i) {
        if (selected.path[i] < 0)
            continue;
        original.push_back(i);
        blocks.push_back(input[i]);
    }
    std::vector<Run> runs;
    for (int begin = 0, size = static_cast<int>(blocks.size()); begin < size;) {
        Run run{begin, begin, 0, false, false};
        while (run.end < size) {
            const auto& b = blocks[run.end];
            if (run.end > begin) {
                const auto& a = blocks[run.end - 1];
                const int tgap = b.t - (a.t + a.length);
                if (a.target != b.target || a.reverse != b.reverse || tgap < 0 || tgap > 10000 ||
                    b.q - (a.q + a.length) > 10000)
                    break;
            }
            run.seed |= b.support == 2;
            run.one_axis |= b.support > 0;
            run.paired += b.length;
            ++run.end;
        }
        runs.push_back(run);
        begin = run.end;
    }
    const auto keep = corroborated_runs(blocks, runs);
    for (size_t r = 0; r < runs.size(); ++r) {
        if (keep[r])
            continue;
        for (int i = runs[r].begin; i < runs[r].end; ++i)
            selected.path[original[i]] = -1;
    }
}
