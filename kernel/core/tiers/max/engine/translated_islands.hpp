#pragma once
// Both strands compete for the same physical bases. The seed index stores
// coordinates in the translated orientation, as do the extension routines.
#include <engine/firstpass_query_reverse.hpp>
struct Translation {
    firstpass_qrc::Letters letter;
    std::string_view seed;
    const SeedRuns* runs;
    Translation(const std::string& dna, std::string_view mask, const SeedRuns* spans,
                bool lazy_qrc = false)
        : letter(dna, lazy_qrc), seed(mask), runs(spans) {
    }
    template <class F> void sample(F emit) const {
        if (letter.reverse)
            sample_oriented<true>(emit);
        else
            sample_oriented<false>(emit);
    }
    template <bool Reverse, class F> void sample_oriented(F& emit) const {
        peptide_sampling::Batch<F> batch(emit);
        constexpr uint64_t mask = (uint64_t(1) << 35) - 1;
        for (int frame = 0; frame < 3; ++frame) {
            auto sample_range = [&](int start, int end) {
                uint64_t key = 0;
                int valid = 0;
                for (int i = start + (frame - start % 3 + 3) % 3; i + 2 < end; i += 3) {
                    unsigned aa = runs ? letter.clear_at<Reverse>(i) : letter[i];
                    if (aa == 26) {
                        key = 0;
                        valid = 0;
                        continue;
                    }
                    key = ((key << 5) | aa) & mask;
                    if (++valid < 7)
                        continue;
                    // Identical words in either genome make the same sampling
                    // decision regardless of coordinate, reading frame or strand.

                    if (runs || seed.substr(i - 18, 21).find('N') == std::string_view::npos)
                        batch.push(key, i - 18);
                }
            };
            if (runs) {
                for (auto [lo, hi] : runs->spans)
                    sample_range(lo, hi);
            } else
                sample_range(0, int(letter.size()));
        }
        batch.flush();
    }
};

struct PeptideSeed {
    uint32_t hash, coordinate;
};
#include <engine/max_peptide_index.hpp>

struct QueryPeptides {
    std::array<Translation, 2> strands;
    PeptideIndex index;
    QueryPeptides(const std::string& q, const std::string& qr, const SeedViews& masks,
                  const RunViews* runs, bool lazy_qrc = false)
        : strands{Translation(q, masks.q, runs ? &(*runs)[0] : nullptr),
                  Translation(lazy_qrc ? q : qr, masks.qr, runs ? &(*runs)[1] : nullptr, lazy_qrc)},
          index(strands) {
    }
};
// Store ordinals into the original, frame-ordered target stream. A sorted
// list of matching ordinals reproduces precisely the scalar probe order.
struct PeptideDirectory {
    std::vector<uint32_t> offsets, ordinals;
    unsigned shift = 0;
    void prepare(const std::vector<PeptideSeed>& words) {
        if (words.size() < 4096 || words.size() > (2u << 20) || !offsets.empty())
            return;
        unsigned bits = 10;
        while (bits < 18 && (size_t(1) << bits) * 4 < words.size())
            ++bits;
        shift = 32 - bits;
        offsets.resize((size_t(1) << bits) + 1);
        for (auto w : words)
            ++offsets[(w.hash >> shift) + 1];
        std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
        ordinals.resize(words.size());
        for (uint32_t i = 0; i < words.size(); ++i)
            ordinals[--offsets[(words[i].hash >> shift) + 1]] = i;
        std::move(offsets.begin() + 1, offsets.end(), offsets.begin());
        offsets.back() = uint32_t(words.size());
    }
    template <class F>
    bool visit(const std::vector<PeptideSeed>& words, const PeptideIndex& query, size_t scan_count,
               F emit) const {
        if (offsets.empty() || query.size() > scan_count / 24)
            return false;
        std::vector<uint32_t> hits;
        size_t limit = std::min<size_t>(65536, scan_count / 12);
        bool fits = query.each_key([&](uint32_t hash) {
            unsigned b = hash >> shift;
            for (uint32_t i = offsets[b]; i < offsets[b + 1]; ++i) {
                uint32_t pos = ordinals[i];
                if (words[pos].hash != hash)
                    continue;
                if (hits.size() >= limit)
                    return false;
                hits.push_back(pos);
            }
            return true;
        });
        if (!fits)
            return false;
        std::sort(hits.begin(), hits.end());
        for (uint32_t i : hits)
            emit(words[i].hash, int(words[i].coordinate));
        return true;
    }
};

struct TargetSamples : std::array<std::optional<std::vector<PeptideSeed>>, 2> {
    std::array<PeptideDirectory, 2> directory;
};
inline int translated_islands(const std::string& q, const std::string& t, const std::string& rc,
                              std::vector<Match>& hits, std::array<RelationPaths, 2>& additions,
                              const std::string& qr, const SeedViews& masks, const RunViews* runs,
                              std::optional<QueryPeptides>* cached_query = nullptr,
                              TargetSamples* cached_target = nullptr, unsigned threads = 1,
                              bool lazy_qrc = false) {
    ns_make_tables(1);
    std::optional<QueryPeptides> local_query;
    auto& storage = cached_query ? *cached_query : local_query;
    if (!storage)
        storage.emplace(q, qr, masks, runs, lazy_qrc);
    const auto& query = storage->strands;
    const auto& index = storage->index;
    if (index.empty())
        return 0;
    std::array<std::array<int, 26>, 26> scores{};
    for (int a = 0; a < 26; ++a)
        for (int b = 0; b < 26; ++b)
            scores[a][b] = protein_splice::score_aa(char('A' + a), char('A' + b));
    std::vector<Match> reverse_hits;
    size_t before = hits.size();
    lia_parallel::strands(threads, [&](bool tr) {
        const auto& tdna = tr ? rc : t;
        auto search = [&](const auto& target) {
            // Track end coordinates per translated diagonal and frame. Frames are
            // visited in separate sweeps, so include the target frame in the key.
            std::unordered_map<uint64_t, int> extended;
            // A short borderline extension needs an independent, earlier, full-strength
            // peptide hit in the same oriented neighbourhood. Store the end of each hit.
            std::array<std::unordered_set<uint64_t>, 2> context;
            std::set<std::tuple<int, int, int, bool>> offered;
            auto cell = [](int xbin, int dbin) {
                return (uint64_t(uint32_t(xbin)) << 32) | uint32_t(dbin);
            };
            auto planes = [](int x, int y) {
                return std::make_pair(x / 2048, int((int64_t(x) - y + INT64_C(2147483648)) / 256));
            };
            auto consume = [&](uint32_t hash, int y) {
                index.matches(hash, [&](uint32_t coord) {
                    bool rev = coord & 1;
                    int x = int(coord >> 1);
                    const auto& a = query[rev].letter;
                    const auto& b = target.letter;
                    uint64_t diagonal =
                        (uint64_t(uint32_t(x - y)) << 3) | (unsigned(y % 3) << 1) | rev;
                    auto seen = extended.find(diagonal);
                    if (seen != extended.end() && seen->second >= y + 21)
                        return;
                    // Hash collisions only add a verification, never an alignment.
                    for (int k = 0; k < 21; k += 3)
                        if ((k != 9 || peptide_sampling::require_center()) && a[x + k] != b[y + k])
                            return;
                    auto flank = [&](int i, int j, int step) {
                        int best = 0, run = 0, length = 0;
                        for (int n = 1; i >= 0 && i < int(a.size()) && j >= 0 && j < int(b.size());
                             i += step, j += step, ++n) {
                            auto qa = a[i], tb = b[j];
                            if (qa >= 26 || tb >= 26)
                                break;
                            run += scores[qa][tb];
                            if (run > best) {
                                best = run;
                                length = n;
                            }
                            if (run < best - 17)
                                break;
                        }
                        return std::make_pair(best, length);
                    };
                    auto left = flank(x - 3, y - 3, -3), right = flank(x + 21, y + 21, 3);
                    int start = x - 3 * left.second, target_start = y - 3 * left.second;
                    int n = left.second + 7 + right.second, score = left.first + right.first;
                    for (int k = 0; k < 21; k += 3)
                        score += scores[a[x + k]][b[y + k]];
                    if (n < 12 || score < 60)
                        return;
                    const bool marginal = n < 13 || score < 65;
                    bool supported = false;
                    if (marginal) {
                        auto [xb, db] = planes(start, target_start);
                        for (int dx = -1; dx <= 1 && !supported; ++dx)
                            for (int dd = -1; dd <= 1 && !supported; ++dd)
                                supported = context[rev].count(cell(xb + dx, db + dd)) != 0;
                    }
                    unsigned letters = 0;
                    int same = 0, syn = 0;
                    const firstpass_qrc::Codons qdna{a.dna, a.reverse};
                    for (int k = 0; k < 3 * n; k += 3) {
                        int i = start + k, j = target_start + k;
                        auto qa = a[i];
                        if (qa != b[j])
                            continue;
                        letters |= 1u << qa;
                        ++same;
                        syn += !qdna.same(i, tdna, j);
                    }
                    const int distinct = __builtin_popcount(letters);
                    if (same < 9 || distinct < 5 || syn < 2)
                        return;
                    if (marginal && (same < 10 || distinct < 6 || syn < 3))
                        return;
                    if (marginal && !supported &&
                        (same < 11 || distinct < 7 || syn < 4 || score < 62 ||
                         5LL * same < 4LL * n))
                        return;
                    if (!marginal) {
                        auto [xb, db] = planes(start + 3 * n, target_start + 3 * n);
                        context[rev].insert(cell(xb, db));
                        extended[diagonal] = target_start + 3 * n;
                    }
                    // A shared terminal codon is allowed to differ synonymously.
                    int i = start + 3 * n, j = target_start + 3 * n;
                    if (i + 3 <= int(q.size()) && j + 3 <= int(t.size()) && qdna.aa(i) == '*' &&
                        protein_splice::aa(tdna, j) == '*')
                        ++n;
                    int len = 3 * n;
                    if (marginal) {
                        int qs = rev ? int(q.size()) - start - len : start;
                        int ts = tr ? int(t.size()) - target_start - len : target_start;
                        if (offered.emplace(qs, ts, len, rev != tr).second)
                            additions[tr].push_back({qs, qs + len, ts, ts + len, rev != tr,
                                                     std::to_string(len) + "M", "peptide"});
                        return;
                    }
                    (tr ? reverse_hits : hits)
                        .push_back({rev ? int(q.size()) - start - len : start,
                                    rev ? int(t.size()) - target_start - len : target_start,
                                    rev != tr, 100 + score + 2 * same, std::string(len, 'M'),
                                    true});
                });
            };
            std::array<PeptideSeed, 64> probes;
            unsigned used = 0;
            bool pipeline = index.pipeline_probes();
            auto flush = [&] {
                for (unsigned i = 0; i < used; ++i)
                    index.prefetch_seeds(probes[i].hash);
                for (unsigned i = 0; i < used; ++i)
                    consume(probes[i].hash, int(probes[i].coordinate));
                used = 0;
            };
            auto probe = [&](uint32_t hash, int y) {
                if (!index.possible(hash))
                    return;
                if (!pipeline) {
                    consume(hash, y);
                    return;
                }
                index.prefetch_offset(hash);
                probes[used++] = {hash, uint32_t(y)};
                if (used == probes.size())
                    flush();
            };
            const auto* subset = runs ? stream_for(tdna) : nullptr;
            if (cached_target && runs && (*cached_target)[tr]) {
                auto& words = *(*cached_target)[tr];
                size_t scan_size = subset ? subset->aa.size() : words.size();
                if (index.size() <= scan_size / 24) {
                    auto& directory = cached_target->directory[tr];
                    directory.prepare(words);
                    if (directory.visit(words, index, scan_size, consume))
                        return;
                }
            }
            if (const auto* stream = subset) {
                for (const auto& w : stream->aa)
                    probe(w.key, w.y);
            } else if (cached_target && runs) {
                auto& words = (*cached_target)[tr];
                if (!words) {
                    words.emplace();
                    target.sample([&](uint32_t hash, int y) {
                        words->push_back({hash, uint32_t(y)});
                        probe(hash, y);
                    });
                } else
                    for (const auto& word : *words)
                        probe(word.hash, int(word.coordinate));
            } else
                target.sample(probe);
            if (used)
                flush();
        };
        if (runs)
            search(TargetCodons(tdna, (*runs)[2 + tr]));
        else
            search(Translation(tdna, tr ? masks.tr : masks.t, nullptr));
    });
    hits.insert(hits.end(), std::make_move_iterator(reverse_hits.begin()),
                std::make_move_iterator(reverse_hits.end()));
    return hits.size() - before;
}
