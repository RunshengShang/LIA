#pragma once
#include <alignment/coding_rescue.hpp>

// Reuse oriented sequences and position maps while screening immutable splice jobs.
// The downstream proposal/selection order remains the order of the input proposals.
namespace splice_cache {
// Physical maps are shared across eight transformed views. Three maps per
// axis preserve last-write semantics even for duplicate inputs.
struct PositionView {
    const std::vector<int>* positions = nullptr;
    bool reverse_source = false, reverse_target = false;
    int target_size = 0;
    int at(int x) const {
        if (x < 0 || x >= int(positions->size()))
            return -1;
        if (reverse_source)
            x = int(positions->size()) - 1 - x;
        int y = (*positions)[x];
        return y < 0 ? -1 : reverse_target ? target_size - 1 - y : y;
    }
};
struct Orientation {
    const std::string* source;
    const std::string* target;
    PositionView all, strand;
};

struct Screening {
    std::string qr, tr;
    std::array<Orientation, 8> views;
    std::array<std::vector<int>, 6> positions;

    Screening(const std::string& q, const std::string& t,
              const std::vector<competitive::Point>& old)
        : qr(competitive::revcomp(q)), tr(competitive::revcomp(t)) {
        for (int source_q = 0; source_q < 2; ++source_q) {
            const auto& source = source_q ? q : t;
            for (int kind = 0; kind < 3; ++kind)
                positions[3 * source_q + kind].assign(source.size(), -1);
            for (const auto& p : old) {
                int x = source_q ? p.q : p.t, y = source_q ? p.t : p.q;
                positions[3 * source_q][x] = y;
                positions[3 * source_q + 1 + int(p.reverse)][x] = y;
            }
        }
        for (int source_q = 0; source_q < 2; ++source_q)
            for (int rev = 0; rev < 2; ++rev)
                for (int trev = 0; trev < 2; ++trev) {
                    const auto& source = source_q ? q : t;
                    const auto& target = source_q ? t : q;
                    auto& view = views[(source_q << 2) | (rev << 1) | trev];
                    view.source = rev ? (source_q ? &qr : &tr) : &source;
                    view.target = trev ? (source_q ? &tr : &qr) : &target;
                    view.all = {&positions[3 * source_q], bool(rev), bool(trev),
                                int(target.size())};
                    view.strand = {&positions[3 * source_q + 1 + (rev != trev)], bool(rev),
                                   bool(trev), int(target.size())};
                }
    }

    const Orientation& view(const protein_splice::Job& job) const {
        return views[(int(job.source_q) << 2) | (int(job.rev) << 1) | int(job.trev)];
    }

    static int at(const PositionView& positions, int x) {
        return positions.at(x);
    }
    Screening(const Screening&) = delete;
    Screening& operator=(const Screening&) = delete;

    protein_splice::CodingSignal coding_signal(const protein_splice::Job& job,
                                               bool restrict_to_job = false) const {
        const auto& v = view(job);
        const auto& s = *v.source;
        const auto& g = *v.target;
        protein_splice::CodingSignal z;
        for (int i = job.start; i + 3 <= job.end; i += 3) {
            int gy[5];
            bool core = true, full = true;
            for (int k = 0; k < 5; ++k) {
                gy[k] = restrict_to_job && i + k >= job.end ? -1 : at(v.strand, i + k);
                if (gy[k] < 0) {
                    if (k < 3)
                        core = false;
                    full = false;
                }
            }
            if (!core)
                continue;
            std::string codon;
            for (int k = 0; k < 3; ++k)
                codon += g[gy[k]];
            char a = protein_splice::aa(s, i), b = protein_splice::aa(codon, 0);
            if (a == 'X' || b == 'X' || a == '*' || b == '*')
                continue;
            ++z.coherent;
            z.identical += a == b;
            if (!full)
                continue;
            for (int k = 1; k < 5; ++k)
                if (gy[k] != gy[0] + k)
                    full = false;
            if (!full || s.compare(i, 5, g, gy[0], 5) == 0)
                continue;
            ++z.informative;
            for (int f = 0; f < 3; ++f) {
                char x = protein_splice::aa(s, i + f), y = protein_splice::aa(g, gy[0] + f);
                if (x != '*' && x != 'X' && y != '*' && y != 'X')
                    z.syn[f] += x == y;
            }
        }
        return z;
    }

    int phase_margin(const protein_splice::Job& job) const {
        const auto& v = view(job);
        const auto& s = *v.source;
        const auto& g = *v.target;
        int syn[6] = {};
        for (int x = job.start; x + 5 <= job.end; x += 3) {
            int y = at(v.all, x);
            if (y < 0)
                continue;
            bool good = true;
            for (int k = 1; k < 5; ++k)
                if (at(v.all, x + k) != y + k)
                    good = false;
            if (!good || s.compare(x, 5, g, y, 5) == 0)
                continue;
            auto rs = competitive::revcomp(s.substr(x, 5));
            auto rg = competitive::revcomp(g.substr(y, 5));
            for (int f = 0; f < 3; ++f) {
                char a = protein_splice::aa(s, x + f), b = protein_splice::aa(g, y + f);
                if (a != '*' && b != '*' && a != 'X' && b != 'X')
                    syn[f] += a == b;
                a = protein_splice::aa(rs, f);
                b = protein_splice::aa(rg, f);
                if (a != '*' && b != '*' && a != 'X' && b != 'X')
                    syn[f + 3] += a == b;
            }
        }
        return syn[0] - *std::max_element(syn + 1, syn + 6);
    }
};
}  // namespace splice_cache
