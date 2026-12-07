#pragma once
namespace standalone {
// In compositionally biased loci, long gapped similarities can arise in
// independent DNA. Estimate the chance evidence of the actual matched words
// from both sequences. Leave weak locations in the graph as alternative calls.
inline void separate_composition_background(const std::string& q, const std::string& t,
                                            RelationPaths& paths, RelationPaths& uncertain) {
    auto background = [](const std::string& seq) {
        std::array<double, 4> freq = {1, 1, 1, 1};
        double n = 4;
        for (char ch : seq) {
            int b = competitive::base(ch);
            if (b >= 0) {
                ++freq[b];
                ++n;
            }
        }
        for (auto& f : freq)
            f /= n;
        return freq;
    };
    auto skew = [](const std::array<double, 4>& f) {
        double s = 0;
        for (double p : f)
            s += p * p;
        return s;
    };
    if (paths.empty())
        return;
    auto fq = background(q);
    if (skew(fq) < .30)
        return;
    auto ft = background(t);
    if (skew(ft) < .30)
        return;
    auto pairs = competitive_points(paths);
    std::array<std::array<double, 4>, 2> bits;
    for (int rev = 0; rev < 2; ++rev)
        for (int b = 0; b < 4; ++b)
            bits[rev][b] = -std::log2(std::max(fq[b], ft[rev ? 3 - b : b]));
    const double minimum = std::log2(100. * q.size() * t.size());
    std::vector<bool> keep(pairs.size());
    int supported = 0, first = 0, last_match = -1;
    double evidence = 0;
    unsigned mask = 0;
    auto finish = [&](int end) {
        if (evidence >= minimum && __builtin_popcount(mask) >= 3) {
            for (int j = first; j < end; ++j)
                keep[j] = true;
            supported += end - first;
        }
        first = end;
        evidence = 0;
        mask = 0;
    };
    for (int i = 0; i < int(pairs.size()); ++i) {
        auto p = pairs[i];
        int b = competitive::base(q[p.q]);
        int ob = competitive::base(t[p.t]);
        bool match = b >= 0 && ob >= 0 && b == (p.reverse ? 3 - ob : ob);
        bool next = match && last_match == i - 1 && i > 0 && pairs[i - 1].reverse == p.reverse &&
                    pairs[i - 1].q == p.q - 1 && pairs[i - 1].t == p.t - (p.reverse ? -1 : 1);
        if (!next)
            finish(i);
        if (match) {
            if (!next)
                first = i;
            evidence += bits[p.reverse][b];
            mask |= 1u << b;
            last_match = i;
        }
    }
    finish(int(pairs.size()));
    if (!supported || 5LL * supported >= int(std::min(q.size(), t.size())))
        return;
    int previous = -1;
    for (int i = 0; i < int(pairs.size()); ++i) {
        if (!keep[i])
            continue;
        if (previous >= 0 && previous + 1 < i) {
            auto a = pairs[previous], b = pairs[i];
            int dq = b.q - a.q, dt = (b.t - a.t) * (a.reverse ? -1 : 1);
            if (a.reverse == b.reverse && dq <= 192 && dt > 0 && dt <= 192 &&
                std::abs(dq - dt) <= 24) {
                int prev_t = a.t;
                bool monotone = true;
                for (int j = previous + 1; j <= i; ++j) {
                    const auto p = pairs[j];
                    if (p.reverse != a.reverse || (p.t - prev_t) * (a.reverse ? -1 : 1) <= 0) {
                        monotone = false;
                        break;
                    }
                    prev_t = p.t;
                }
                if (monotone)
                    std::fill(keep.begin() + previous + 1, keep.begin() + i, true);
            }
        }
        previous = i;
    }
    // An exact word is sufficient, not necessary, evidence for a block.
    // Evaluate substitutions and short gaps along each existing path. The
    // background probability is conditional on its strand and target bases.
    // Protect whole blocks to avoid chopping indel-bearing homologous tails.
    std::vector<unsigned char> protect(q.size());
    for (std::size_t i = 0; i < pairs.size(); ++i)
        if (keep[i])
            protect[pairs[i].q] = 1;
    for (const auto& path : paths) {
        bool anchored = false;
        double running = 0, best = 0;
        dna::runs(path, [&](i64 x, i64 u, i64 len, char op) {
            if (op == 'I' || op == 'D') {
                running = std::max(0., running - 5. - len);
                return;
            }
            if (op != 'M' && op != '=' && op != 'X')
                return;
            for (i64 k = 0; k < len; ++k) {
                int y = int(path.reverse ? -u - 1 - k : u + k), z = competitive::base(t[y]);
                int a = competitive::base(q[x + k]);
                anchored |= protect[x + k] != 0;
                if (a < 0 || z < 0) {
                    running = 0;
                    continue;
                }
                bool match = a == (path.reverse ? 3 - z : z);
                double inc = match ? std::log2(.35 + .65 / ft[z]) : std::log2(.35);
                running = std::max(0., running + inc);
                best = std::max(best, running);
            }
        });
        if (anchored ||
            best >= std::log2(1. + std::max(path.qe - path.qs, path.te - path.ts)) + 4.) {
            dna::runs(path, [&](i64 x, i64, i64 n, char op) {
                if (op == 'M' || op == '=' || op == 'X')
                    std::fill(protect.begin() + x, protect.begin() + x + n, 1);
            });
        }
    }
    for (std::size_t i = 0; i < pairs.size(); ++i)
        keep[i] = protect[pairs[i].q];
    std::vector<competitive::Point> retained, weak;
    for (std::size_t i = 0; i < pairs.size(); ++i)
        (keep[i] ? retained : weak).push_back(pairs[i]);
    if (weak.empty())
        return;
    paths = compact_output(competitive_paths(retained));
    auto other = compact_output(competitive_paths(weak));
    for (auto& p : other) {
        p.id = "composition-alternative-" + std::to_string(uncertain.size());
        uncertain.push_back(std::move(p));
    }
}
}  // namespace standalone
