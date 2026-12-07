#pragma once
// Sequence-only reciprocal exon graph. Both genomes contribute independent
// stop-to-stop translations. All positions in this file are zero based.
namespace standalone::exon_graph {
using Orf = protein_splice::OrfMemo::Entry;
using Trace = domain_refine::Trace;
using Point = competitive::Point;
struct Seed {
    int orf, offset;
};
struct Vote {
    int q = 0, t = 0, i = 0, j = 0, best = 0, agree = 0;
};
struct Node {
    int q, t, qs, qe, ts, te, score, identical, syn;
    std::vector<Point> pairs;
};
struct Model {
    std::vector<Node> nodes;
    std::vector<Point> pairs;
    int edges = 0, bridged = 0;
};

inline int key(const std::string& s, int i) {
    unsigned a = static_cast<unsigned char>(s[i]), b = s[i + 1], c = s[i + 3], d = s[i + 5];
    if (a == b && b == c || b == c && c == d)
        return -1;
    return ((int(a - 'A') * 26 + b - 'A') * 26 + c - 'A') * 26 + d - 'A';
}
inline int axis(int x, int length, bool reversed) {
    return reversed ? length - 1 - x : x;
}
inline int neighborhood(const std::string& a, const std::string& b, int x, int y) {
    int score = 0;
    for (int k = 0; k < 6; ++k)
        score += protein_splice::score_aa(a[x + k], b[y + k]);
    for (int dir : {-1, 1}) {
        int run = 0, best = 0;
        for (int k = 0; k < 18; ++k) {
            int offset = dir < 0 ? -1 - k : 6 + k, i = x + offset, j = y + offset;
            if (i < 0 || j < 0 || i >= int(a.size()) || j >= int(b.size()))
                break;
            run += protein_splice::score_aa(a[i], b[j]);
            best = std::max(best, run);
            if (run + 11 < best)
                break;
        }
        score += best;
    }
    return score;
}
inline std::vector<Node> candidates(const std::vector<Orf>& catalog, const std::string& q,
                                    const std::string& t) {
    std::unordered_map<int, std::vector<Seed>> query;
    std::unordered_map<int, int> target_counts;
    for (int o = 0; o < int(catalog.size()); ++o) {
        const auto& z = catalog[o];
        for (int i = 0; i + 5 < int(z.peptide.size()); ++i) {
            int k = key(z.peptide, i);
            if (k < 0)
                continue;
            if (!z.source_q) {
                ++target_counts[k];
                continue;
            }
            auto& bucket = query[k];
            if (bucket.size() < 9)
                bucket.push_back({o, i});
        }
    }
    std::map<std::pair<int, int>, Vote> votes;
    for (int o = 0; o < int(catalog.size()); ++o) {
        const auto& b = catalog[o];
        if (b.source_q)
            continue;
        for (int j = 0; j + 5 < int(b.peptide.size()); ++j) {
            int k = key(b.peptide, j);
            auto hits = query.find(k);
            if (hits == query.end() || hits->second.size() > 8 || target_counts[k] > 8)
                continue;
            for (auto h : hits->second) {
                const auto& a = catalog[h.orf];
                int score = neighborhood(a.peptide, b.peptide, h.offset, j);
                if (score < 27)
                    continue;
                auto& v = votes[{h.orf, o}];
                if (std::abs((v.i - v.j) - (h.offset - j)) <= 5 && std::abs(v.i - h.offset) >= 6)
                    ++v.agree;
                if (score > v.best) {
                    v.q = h.orf;
                    v.t = o;
                    v.i = h.offset;
                    v.j = j;
                    v.best = score;
                }
            }
        }
    }
    std::vector<Vote> ranked;
    for (const auto& it : votes)
        if (it.second.best >= 42 || it.second.agree)
            ranked.push_back(it.second);
    auto merit = [](const Vote& v) { return v.best + std::min(v.agree, 12) * 3; };
    std::stable_sort(ranked.begin(), ranked.end(),
                     [&](auto a, auto b) { return merit(a) > merit(b); });
    int budget = 3200000;
    std::vector<Node> nodes;
    for (const auto& v : ranked) {
        const auto& a = catalog[v.q];
        const auto& b = catalog[v.t];
        int qi = std::max(0, v.i - 125), ti = std::max(0, v.j - 125);
        int m = std::min(int(a.peptide.size()), v.i + 145) - qi,
            n = std::min(int(b.peptide.size()), v.j + 145) - ti;
        if (m * n > budget)
            continue;
        budget -= m * n;
        auto trace = domain_refine::local(std::string_view(a.peptide).substr(qi, m),
                                          std::string_view(b.peptide).substr(ti, n));
        if (trace.score < 49 || trace.codons.size() < 13)
            continue;
        Node node{v.q, v.t, 0, 0, 0, 0, trace.score, 0, 0, {}};
        unsigned letters = 0;
        for (auto [i, j] : trace.codons) {
            int x = a.start + 3 * (qi + i), y = b.start + 3 * (ti + j);
            bool same = a.peptide[qi + i] == b.peptide[ti + j], syn = false;
            if (same) {
                ++node.identical;
                letters |= 1u << (a.peptide[qi + i] - 'A');
            }
            for (int k = 0; k < 3; ++k) {
                int px = axis(x + k, q.size(), a.reverse), py = axis(y + k, t.size(), b.reverse);
                bool rev = a.reverse != b.reverse;
                syn |= q[px] != (rev ? competitive::complement(t[py]) : t[py]);
                node.pairs.push_back({px, py, rev});
            }
            node.syn += same && syn;
        }
        if (node.identical < 7 || __builtin_popcount(letters) < 4 || !node.syn)
            continue;
        auto l = trace.codons.front(), r = trace.codons.back();
        node.qs = a.start + 3 * (qi + l.first);
        node.qe = a.start + 3 * (qi + r.first + 1);
        node.ts = b.start + 3 * (ti + l.second);
        node.te = b.start + 3 * (ti + r.second + 1);
        nodes.push_back(std::move(node));
        if (nodes.size() == 220)
            break;
    }
    return nodes;
}
inline bool compatible(const Node& a, const Node& b, const std::vector<Orf>& orfs) {
    if (orfs[a.q].reverse != orfs[b.q].reverse || orfs[a.t].reverse != orfs[b.t].reverse)
        return false;
    int x = b.qs - a.qe, y = b.ts - a.te;
    return x >= 0 && y >= 0 && std::max(x, y) <= 175000;
}
// The two one-genome chain objectives penalize unsupported intronic distance
// on their own axis. Each node competes against every alternative mapping
// of its ORF in both directions.
inline std::vector<int> reciprocal(const std::vector<Node>& nodes, const std::vector<Orf>& orfs) {
    std::vector<int> order(nodes.size());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(),
                     [&](int a, int b) { return nodes[a].qs < nodes[b].qs; });
    auto scan = [&](bool query) {
        std::vector<int> left(nodes.size()), right(nodes.size()), best(orfs.size());
        auto weight = [&](int i) {
            return std::min(65, nodes[i].score / 3) + std::min(14, nodes[i].syn);
        };
        for (int dir : {1, -1}) {
            auto& score = dir > 0 ? left : right;
            for (int r = 0; r < int(order.size()); ++r) {
                int i = order[dir > 0 ? r : order.size() - 1 - r];
                for (int s = 0; s < r; ++s) {
                    int j = order[dir > 0 ? s : order.size() - 1 - s];
                    const auto& a = nodes[dir > 0 ? j : i];
                    const auto& b = nodes[dir > 0 ? i : j];
                    if (!compatible(a, b, orfs))
                        continue;
                    int gap = query ? b.qs - a.qe : b.ts - a.te;
                    int other = query ? b.ts - a.te : b.qs - a.qe;
                    int link = 19 - int(std::log2(2 + gap)) -
                               int(std::abs(std::log2((80. + gap) / (80. + other))));
                    score[i] = std::max(score[i], std::min(60, score[j] + weight(j)) / 2 + link);
                }
            }
        }
        std::vector<int> rank(nodes.size());
        for (int i : order) {
            rank[i] = nodes[i].score + left[i] + right[i];
            auto& r = best[query ? nodes[i].q : nodes[i].t];
            r = std::max(r, rank[i]);
        }
        for (int i : order)
            rank[i] -= best[query ? nodes[i].q : nodes[i].t];
        return rank;
    };
    auto q = scan(true), t = scan(false);
    std::vector<int> kept;
    for (int i : order)
        if (q[i] == 0 && t[i] == 0 && (nodes[i].score >= 72 || nodes[i].syn >= 3))
            kept.push_back(i);
    return kept;
}
struct Junction {
    std::string peptide;
    std::vector<int> bases;
    int motif;
};
inline std::vector<Junction> junctions(const std::string& dna, int first, int last) {
    std::vector<Junction> out;
    if (last < first || last - first > 100000)
        return out;
    struct Choice {
        int donor, acceptor, motif;
    };
    std::vector<Choice> choices;
    if ((last - first) % 3 == 0 && last - first <= 240)
        choices.push_back({last, last, 1});
    for (int d = first; d + 1 < last && d <= first + 105; ++d) {
        if (dna[d] != 'G' || dna[d + 1] != 'T')
            continue;
        for (int a = std::max(d + 30, last - 105); a <= last; ++a) {
            if (dna[a - 2] != 'A' || dna[a - 1] != 'G' || (d - first + last - a) % 3)
                continue;
            int motif = 2 + (d > 0 && dna[d - 1] == 'G') +
                        (d + 2 < a && (dna[d + 2] == 'A' || dna[d + 2] == 'G')) +
                        (d + 4 < a && dna[d + 4] == 'G');
            for (int k = 3; k <= 10 && a - k > d + 2; ++k)
                motif += dna[a - k] == 'C' || dna[a - k] == 'T';
            choices.push_back({d, a, motif});
        }
    }
    std::stable_sort(choices.begin(), choices.end(), [&](auto a, auto b) {
        auto rank = [&](auto z) {
            return 4 * z.motif - (z.donor - first + last - z.acceptor) / 21;
        };
        return rank(a) > rank(b);
    });
    for (auto c : choices) {
        Junction j{{}, {}, c.motif};
        std::string exon;
        for (int x = first; x < c.donor; ++x) {
            exon += dna[x];
            j.bases.push_back(x);
        }
        for (int x = c.acceptor; x < last; ++x) {
            exon += dna[x];
            j.bases.push_back(x);
        }
        if (exon.empty()) {
            out.push_back(std::move(j));
        } else {
            for (int k = 0; k + 2 < int(exon.size()); k += 3)
                j.peptide += protein_splice::aa(exon, k);
            if (j.peptide.find_first_of("X*") == std::string::npos)
                out.push_back(std::move(j));
        }
        if (out.size() == 9)
            break;
    }
    return out;
}
inline std::vector<Point> bridge(const Node& a, const Node& b, const std::vector<Orf>& entries,
                                 protein_splice::OrfMemo& memo) {
    const auto& qo = entries[a.q];
    const auto& to = entries[a.t];
    const auto& q = qo.reverse ? memo.qr : memo.query;
    const auto& t = to.reverse ? memo.tr : memo.target;
    auto left = junctions(q, a.qe, b.qs), right = junctions(t, a.te, b.ts);
    int best = 0;
    std::vector<Point> result;
    for (const auto& l : left)
        for (const auto& r : right) {
            int m = l.peptide.size(), n = r.peptide.size();
            if (std::min(m, n) < 3 || std::abs(m - n) > 20)
                continue;
            int w = n + 1;
            std::vector<int> row(w), prev(w);
            std::vector<unsigned char> trace((m + 1) * w);
            for (int j = 1; j <= n; ++j)
                prev[j] = -5 * j;
            for (int i = 1; i <= m; ++i) {
                row[0] = -5 * i;
                for (int j = 1; j <= n; ++j) {
                    int diag =
                        prev[j - 1] + protein_splice::score_aa(l.peptide[i - 1], r.peptide[j - 1]);
                    row[j] = std::max({diag, prev[j] - 5, row[j - 1] - 5});
                    trace[i * w + j] = row[j] == diag ? 1 : row[j] == prev[j] - 5 ? 2 : 3;
                }
                prev.swap(row);
            }
            int score = prev[n] + std::min(l.motif, r.motif);
            if (prev[n] < 10 || score <= best)
                continue;
            int i = m, j = n, same = 0, positive = 0;
            std::vector<Point> p;
            while (i && j) {
                int op = trace[i * w + j];
                if (op == 2) {
                    --i;
                    continue;
                }
                if (op == 3) {
                    --j;
                    continue;
                }
                --i;
                --j;
                same += l.peptide[i] == r.peptide[j];
                positive += protein_splice::score_aa(l.peptide[i], r.peptide[j]) > 0;
                for (int k = 0; k < 3; ++k)
                    p.push_back({axis(l.bases[3 * i + k], q.size(), qo.reverse),
                                 axis(r.bases[3 * j + k], t.size(), to.reverse),
                                 qo.reverse != to.reverse});
            }
            if (same >= 3 && 6 * positive >= int(p.size())) {
                best = score;
                result = std::move(p);
            }
        }
    return result;
}
inline Model predict(const std::string& q, const std::string& t) {
    Model out;
    auto* memo = protein_splice::OrfMemo::active;
    if (!memo || !memo->owns(q, t))
        return out;
    ns_make_tables(1);
    memo->prepare();
    const auto& orfs = memo->entries;
    auto nodes = candidates(orfs, q, t);
    auto kept = reciprocal(nodes, orfs);
    std::vector<int> downstream(nodes.size(), -1), upstream(nodes.size(), -1);
    for (int i : kept)
        for (int j : kept) {
            if (i == j || !compatible(nodes[i], nodes[j], orfs))
                continue;
            auto distance = [&](int x, int y) {
                return nodes[y].qs - nodes[x].qe + nodes[y].ts - nodes[x].te;
            };
            if (downstream[i] < 0 || distance(i, j) < distance(i, downstream[i]))
                downstream[i] = j;
            if (upstream[j] < 0 || distance(i, j) < distance(upstream[j], j))
                upstream[j] = i;
        }
    std::vector<Point> junction_pairs;
    for (int i : kept) {
        int j = downstream[i];
        if (j < 0 || upstream[j] != i)
            continue;
        ++out.edges;
        auto p = bridge(nodes[i], nodes[j], orfs, *memo);
        junction_pairs.insert(junction_pairs.end(), p.begin(), p.end());
    }
    std::stable_sort(kept.begin(), kept.end(),
                     [&](int i, int j) { return nodes[i].score > nodes[j].score; });
    std::vector<bool> uq(q.size()), ut(t.size());
    auto add = [&](const std::vector<Point>& ps) {
        for (auto p : ps)
            if (!uq[p.q] && !ut[p.t]) {
                uq[p.q] = ut[p.t] = true;
                out.pairs.push_back(p);
            }
    };
    for (int i : kept) {
        add(nodes[i].pairs);
        out.nodes.push_back(std::move(nodes[i]));
    }
    auto before = out.pairs.size();
    add(junction_pairs);
    out.bridged = out.pairs.size() - before;
    return out;
}
#include <engine/regional_peptides.hpp>
inline std::vector<Node> regional_candidates(const std::vector<Orf>& catalog, const std::string& q,
                                             const std::string& t, SeedWindow seed,
                                             const OpenRegion* open = nullptr) {
    auto ranked = window_votes(catalog, seed, open);
    int budget = 3200000;
    std::vector<Node> nodes;
    for (const auto& v : ranked) {
        const auto& a = catalog[v.q];
        const auto& b = catalog[v.t];
        int qi = std::max(0, v.i - 125), ti = std::max(0, v.j - 125);
        int m = std::min(int(a.peptide.size()), v.i + 145) - qi,
            n = std::min(int(b.peptide.size()), v.j + 145) - ti;
        if (m * n > budget)
            continue;
        budget -= m * n;
        auto trace = domain_refine::local(std::string_view(a.peptide).substr(qi, m),
                                          std::string_view(b.peptide).substr(ti, n));
        if (trace.score < 49 || trace.codons.size() < 13)
            continue;
        Node node{v.q, v.t, 0, 0, 0, 0, trace.score, 0, 0, {}};
        unsigned letters = 0;
        for (auto [i, j] : trace.codons) {
            int x = a.start + 3 * (qi + i), y = b.start + 3 * (ti + j);
            bool same = a.peptide[qi + i] == b.peptide[ti + j], syn = false;
            if (same) {
                ++node.identical;
                letters |= 1u << (a.peptide[qi + i] - 'A');
            }
            for (int k = 0; k < 3; ++k) {
                int px = axis(x + k, q.size(), a.reverse), py = axis(y + k, t.size(), b.reverse);
                bool rev = a.reverse != b.reverse;
                syn |= q[px] != (rev ? competitive::complement(t[py]) : t[py]);
                node.pairs.push_back({px, py, rev});
            }
            node.syn += same && syn;
        }
        if (node.identical < 7 || __builtin_popcount(letters) < 4 || !node.syn)
            continue;
        auto l = trace.codons.front(), r = trace.codons.back();
        node.qs = a.start + 3 * (qi + l.first);
        node.qe = a.start + 3 * (qi + r.first + 1);
        node.ts = b.start + 3 * (ti + l.second);
        node.te = b.start + 3 * (ti + r.second + 1);
        nodes.push_back(std::move(node));
        if (nodes.size() == 220)
            break;
    }
    return nodes;
}
inline Model regional_model(const std::string& q, const std::string& t, SeedWindow seed) {
    Model out;
    auto* memo = protein_splice::OrfMemo::active;
    if (!memo || !memo->owns(q, t))
        return out;
    ns_make_tables(1);
    memo->prepare();
    const auto& orfs = memo->entries;
    auto nodes = regional_candidates(orfs, q, t, seed);
    auto kept = reciprocal(nodes, orfs);
    for (int i : kept)
        out.nodes.push_back(std::move(nodes[i]));
    return out;
}
}  // namespace standalone::exon_graph
