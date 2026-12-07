#pragma once
namespace standalone {
// Coordinates are those of the normalized input. Only the seed views lose
// lowercase bases; nucleotides used by extension are kept separately.
struct SeedWindow {
    std::string_view q, t;
    bool permits(bool query, bool reverse, int start, int length) const {
        auto s = query ? q : t;
        if (reverse)
            start = int(s.size()) - start - length;
        return s.substr(start, length).find('N') == std::string_view::npos;
    }
};
struct SeedMasks {
    std::string q, t, tr, qr;
    static bool contains_softmask(std::string_view text) {

        size_t i = 0;
#if defined(__SSE2__)
        for (; i + 16 <= text.size(); i += 16) {
            auto v = _mm_loadu_si128(reinterpret_cast<const __m128i*>(text.data() + i));
            auto is = [&](char c) { return _mm_cmpeq_epi8(v, _mm_set1_epi8(c)); };
            auto acgt =
                _mm_or_si128(_mm_or_si128(is('a'), is('c')), _mm_or_si128(is('g'), is('t')));
            if (_mm_movemask_epi8(acgt))
                return true;
        }
#endif
        for (; i < text.size(); ++i)
            if (text[i] == 'a' || text[i] == 'c' || text[i] == 'g' || text[i] == 't')
                return true;
        return false;
    }
    static void prepare_axis(std::string& dna, std::string& seed, std::string& reverse,
                             bool clean) {
        if (!clean)
            dna.erase(std::remove_if(dna.begin(), dna.end(), whitespace), dna.end());
        seed.resize(dna.size());
        reverse.resize(dna.size());
        static constexpr auto complement = [] {
            std::array<char, 256> v{};
            for (auto& x : v)
                x = 'N';
            v['A'] = 'T';
            v['C'] = 'G';
            v['G'] = 'C';
            v['T'] = 'A';
            return v;
        }();
        for (size_t i = 0; i < dna.size(); ++i) {
            unsigned char c = dna[i];
            char rc = complement[c];
            reverse[dna.size() - 1 - i] = rc;
            seed[i] = rc == 'N' ? 'N' : char(c);
            dna[i] = upper(c);
        }
    }
    static std::string seed_bases(const std::string& text) {
        std::string out;
        out.reserve(text.size());
        for (char c : text) {
            if (whitespace(c))
                continue;
            out += c == 'A' || c == 'C' || c == 'G' || c == 'T' ? c : 'N';
        }
        return out;
    }
    void prepare(const std::string& query, const std::string& target) {
        q = seed_bases(query);
        t = seed_bases(target);
        qr = competitive::revcomp(q);
        tr = competitive::revcomp(t);
    }
};
#include <engine/packed_mask.hpp>
struct SeedViews {
    const std::string &q, &t, &tr, &qr;
    const PackedMask *packed_q = nullptr, *packed_t = nullptr;
    mutable std::string q_window, t_window;
    mutable int last_q = -1, last_nq = -1, last_t = -1, last_nt = -1;
    mutable bool last_rev = false;
    SeedViews(const SeedMasks& m) : q(m.q), t(m.t), tr(m.tr), qr(m.qr) {
    }
    SeedViews(const std::string& a, const std::string& b, const std::string& br,
              const std::string& ar)
        : q(a), t(b), tr(br), qr(ar) {
    }
    SeedWindow window(int qs, int nq, int ts, int nt, bool rev) const {
        if (packed_q) {
            if (qs != last_q || nq != last_nq) {
                packed_q->window(q_window, q, qs, nq, false);
                last_q = qs;
                last_nq = nq;
            }
            if (ts != last_t || nt != last_nt || rev != last_rev) {
                packed_t->window(t_window, rev ? tr : t, ts, nt, rev);
                last_t = ts;
                last_nt = nt;
                last_rev = rev;
            }
            return {q_window, t_window};
        }
        return {std::string_view(q).substr(qs, nq), std::string_view(rev ? tr : t).substr(ts, nt)};
    }
};
}  // namespace standalone
