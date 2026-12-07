// Change LIA GENERAL candidate geometry into DNA PSL for Kent axtChain.
// LIA's query/reference is always UCSC's forward target. LIA's target is
// UCSC's query and carries the strand. This is NOT the LIA projection,
// chain scoring, reciprocal-best filtering, nor a reconstruction of raw scores.
//
// UCSC conventions checked against src/lib/psl.c (pslFromAlign,
// pslComputeInsertCounts) and src/hg/mouseStuff/axtChain/axtChain.c
// (readPslBlocks, addPslBlocks) plus src/lib/fa.c (faReadMixedNext).
// https://github.com/ucscGenomeBrowser/kent/blob/master/src/lib/psl.c
// https://github.com/ucscGenomeBrowser/kent/blob/master/src/lib/fa.c
// https://github.com/ucscGenomeBrowser/kent/blob/master/src/hg/mouseStuff/axtChain/axtChain.c
// PSL retains the paired columns and internal gap lengths; order of consecutive
// opposite-side gaps, terminal unpaired columns, and GENERAL row scores are
// not representable in PSL and remain only in the original GENERAL files.
#include "input.hpp"
#include <iostream>
#include <locale>

namespace {
using namespace projection;

struct FastaSpan {
    Fasta fasta;
    Mapping raw;
    explicit FastaSpan(const fs::path& p) : fasta(p), raw(p) {
        // Kent faReadMixedNext(..., TRUE, ...) uses the first contiguous FASTA
        // name immediately after '>' and counts only alphabetic sequence bytes.
        // Don't silently change coordinates by stripping sequence punctuation.
        size_t pos = 0;
        size_t index = 0;
        while (pos < raw.size) {
            const char* line = raw.data + pos;
            auto nl = static_cast<const char*>(std::memchr(line, '\n', raw.size - pos));
            const auto len = nl ? size_t(nl - line) : raw.size - pos;
            if (len && line[0] == '>') {
                require(len <= 1022, "FASTA header too long for Kent's FASTA reader");
                const string_view rest(line + 1, len - 1);
                const auto name = rest.substr(0, rest.find_first_of(" \t\r"));
                bool printable = std::all_of(name.begin(), name.end(),
                                             [](unsigned char c) { return c >= 33 && c <= 126; });
                require(index < fasta.seq.size() && printable && name == fasta.seq[index].name,
                        "FASTA name not compatible with Kent; require >identifier on each header");
                ++index;
            } else {
                for (size_t j = 0; j < len; ++j) {
                    const unsigned char c = line[j];
                    require((c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || c == ' ' ||
                                c == '\t' || c == '\r',
                            "Nonalphabetic FASTA sequence, compressed input or BOM; use the exact "
                            "plain genomic FASTA");
                }
            }
            pos += len + (nl != nullptr);
        }
        require(index == fasta.seq.size(), "FASTA record count changed or header is incompatible");
    }
};

struct Cursor {
    const Mapping& raw;
    const Seq& seq;
    bool reverse;
    int pos;
    size_t layout;
    int remaining = 0;
    int64_t offset = 0;
    Cursor(const Mapping& r, const Seq& s, int a, bool rev)
        : raw(r), seq(s), reverse(rev), pos(a),
          layout(size_t(std::upper_bound(s.layout.begin(), s.layout.end(), a,
                                         [](int p, const Layout& x) { return p < x.start; }) -
                        s.layout.begin() - 1)) {
    }
    void refill() {
        if (reverse) {
            if (pos < seq.layout[layout].start)
                --layout;
        } else if (layout + 1 < seq.layout.size() && pos == seq.layout[layout + 1].start)
            ++layout;
        const auto x = seq.layout[layout];
        const int rel = pos - x.start, within = rel % x.width;
        offset = x.offset + int64_t(rel / x.width) * x.stride + within;
        const int end = layout + 1 < seq.layout.size() ? seq.layout[layout + 1].start : seq.length;
        remaining = reverse ? within + 1 : std::min(x.width - within, end - pos);
        const auto lo = reverse ? offset - remaining + 1 : offset,
                   hi = reverse ? offset : offset + remaining - 1;
        require(lo >= 0 && uint64_t(hi) < raw.size, "FASTA changed during conversion");
    }
    char next() {
        if (!remaining)
            refill();
        const char nextBase = raw.data[offset];
        const int step = reverse ? -1 : 1;
        pos += step;
        offset += step;
        --remaining;
        return nextBase;
    }
};
struct Run {
    int t, q, n;
};
struct Counts {
    int match = 0, mismatch = 0, repeat = 0, unknown = 0;
};
char upper(char x) {
    return x >= 'a' && x <= 'z' ? char(x - 'a' + 'A') : x;
}
char base(char x, bool reverse) {
    switch (upper(x)) {
    case 'A':
        return reverse ? 'T' : 'A';
    case 'C':
        return reverse ? 'G' : 'C';
    case 'G':
        return reverse ? 'C' : 'G';
    case 'T':
        return reverse ? 'A' : 'T';
    case 'U':
        return reverse ? 'A' : 'U';  // Consistent with Kent's FASTA and complement tables.
    default:
        return 'N';  // Kent treats ambiguous non-ACGT(U) DNA as N.
    }
}
bool softmasked(char x) {
    return x >= 'a' && x <= 'z';
}
void count(const FastaSpan& target, const FastaSpan& query, const Seq& t, const Seq& q,
           bool reverse, Run b, Counts& c) {
    Cursor tc(target.raw, t, b.t, false),
        qc(query.raw, q, reverse ? q.length - 1 - b.q : b.q, reverse);
    for (int i = 0; i < b.n; ++i) {
        const char tr = tc.next(), qr = qc.next(), a = base(tr, false), bq = base(qr, reverse);
        if (a == 'N' || bq == 'N')
            ++c.unknown;
        else if (a != bq)
            ++c.mismatch;
        else if (softmasked(tr) || softmasked(qr))
            ++c.repeat;
        else
            ++c.match;
    }
}

bool writeRow(std::ostream& out, const Mapping& general, const FastaSpan& target,
              const FastaSpan& query, const Seq& t, const Seq& q, const Block& b,
              vector<Run>& runs) {
    if (!b.paired)
        return false;
    runs.clear();
    // GENERAL moves forward along LIA target (our UCSC query); on minus its
    // LIA query cursor runs backward. Flip the relative minus row so tStarts
    // are increasing; convert new PSL query block starts to RC axis.
    int x = b.rev ? b.e : b.q, y = b.t;
    operations({general.data + b.off, b.len}, [&](int n, char op) {
        if (op == 'm') {
            Run now{b.rev ? x - n : x, b.rev ? q.length - y - n : y, n};
            if (!runs.empty()) {
                auto& a = runs.back();
                const bool adjacent = b.rev ? (now.t + now.n == a.t && now.q + now.n == a.q)
                                            : (a.t + a.n == now.t && a.q + a.n == now.q);
                if (adjacent) {
                    a.t = std::min(a.t, now.t);
                    a.q = std::min(a.q, now.q);
                    a.n += n;
                } else
                    runs.push_back(now);
            } else
                runs.push_back(now);
        }
        if (op != 'd')
            x += b.rev ? -n : n;
        if (op != 'i')
            y += n;
    });
    if (b.rev)
        std::reverse(runs.begin(), runs.end());
    Counts c;
    int qInserts = 0, tInserts = 0, qInserted = 0, tInserted = 0;
    for (size_t i = 0; i < runs.size(); ++i) {
        auto cur = runs[i];
        if (i) {
            auto prev = runs[i - 1];
            const int qGap = cur.q - prev.q - prev.n, tGap = cur.t - prev.t - prev.n;
            require(qGap >= 0 && tGap >= 0 && (qGap || tGap),
                    "Overlapping or redundant PSL blocks");
            qInserts += qGap > 0;
            tInserts += tGap > 0;
            qInserted += qGap;
            tInserted += tGap;
        }
        count(target, query, t, q, b.rev, cur, c);
    }
    require(c.match + c.mismatch + c.repeat + c.unknown == b.paired, "Paired-column count changed");
    const auto a = runs.front(), z = runs.back();
    // PSL qStart/qEnd are forward even when qStarts uses reverse coordinates.
    const int qStart = b.rev ? q.length - z.q - z.n : a.q,
              qEnd = b.rev ? q.length - a.q : z.q + z.n;
    out << c.match << '\t' << c.mismatch << '\t' << c.repeat << '\t' << c.unknown << '\t'
        << qInserts << '\t' << qInserted << '\t' << tInserts << '\t' << tInserted << '\t'
        << (b.rev ? '-' : '+') << '\t' << q.name << '\t' << q.length << '\t' << qStart << '\t'
        << qEnd << '\t' << t.name << '\t' << t.length << '\t' << a.t << '\t' << z.t + z.n << '\t'
        << runs.size() << '\t';
    for (auto r : runs)
        out << r.n << ',';
    out << '\t';
    for (auto r : runs)
        out << r.q << ',';
    out << '\t';
    for (auto r : runs)
        out << r.t << ',';
    out << '\n';
    return true;
}
void writeSizes(const fs::path& p, const Fasta& s) {
    std::ofstream out(p, std::ios::binary);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out.imbue(std::locale::classic());
    for (const auto& seq : s.seq)
        out << seq.name << '\t' << seq.length << '\n';
    out.close();
}
int run(const fs::path& source, const fs::path& tFa, const fs::path& qFa, const fs::path& dir) {
    const FastaSpan t(tFa), q(qFa);
    const auto pairs = manifest(source, t.fasta, q.fasta);
    require(fs::create_directory(dir), "Output directory must not exist; choose a new directory");
    try {
        std::ofstream out(dir / "alignments.psl", std::ios::binary);
        out.exceptions(std::ios::badbit | std::ios::failbit);
        out.imbue(std::locale::classic());
        size_t rows = 0, skipped = 0;
        vector<Run> runs;
        // axtChain concatenates qName + strand + tName without length prefixes.
        // Ordinary accession names cannot collide; guard unconventional IDs
        // before admitting a group from a different pair with the same key.
        std::set<string> possibleCollisions;
        for (const auto& pair : pairs) {
            const auto& a = t.fasta.seq[pair.q];
            const auto& b = q.fasta.seq[pair.t];
            const Mapping m(pair.path);
            bool seen[2] = {false, false};
            try {
                parse(m, a, b, [&](const Block& row) {
                    if (writeRow(out, m, t, q, a, b, row, runs)) {
                        if (!seen[row.rev] && (a.name.find_first_of("+-") != string::npos ||
                                               b.name.find_first_of("+-") != string::npos)) {
                            const auto key = b.name + (row.rev ? '-' : '+') + a.name;
                            require(possibleCollisions.emplace(key).second,
                                    "Sequence names collide in Kent axtChain pair grouping");
                        }
                        seen[row.rev] = true;
                        ++rows;
                    } else
                        ++skipped;
                });
            } catch (const std::exception& e) {
                throw std::runtime_error(pair.path.string() + ": " + e.what());
            }
        }
        out.close();
        writeSizes(dir / "target.chrom.sizes", t.fasta);
        writeSizes(dir / "query.chrom.sizes", q.fasta);
        std::cout << "psl_rows\t" << rows << "\nrows_without_paired_columns\t" << skipped << "\n";
        if (!rows)
            std::cerr
                << "No aligned columns in the validated GENERAL files; successful empty PSL.\n";
        return 0;
    } catch (...) {
        std::error_code ec;
        for (auto name : {"alignments.psl", "target.chrom.sizes", "query.chrom.sizes"})
            fs::remove(dir / name, ec);
        fs::remove(dir, ec);
        throw;
    }
}
}  // namespace
#ifdef _WIN32
int wmain(int argc, wchar_t** argv) {
#else
int main(int argc, char** argv) {
#endif
    if (argc != 5) {
        std::cerr
            << "Usage: lia-general-to-psl GENERAL_DIR LIA_QUERY.fa LIA_TARGET.fa NEW_OUTPUT_DIR\n"
            << "LIA query = forward UCSC target; LIA target = UCSC query. Use the original plain "
               "FASTAs.\n";
        return 2;
    }
    try {
        return run(argv[1], argv[2], argv[3], argv[4]);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
