#pragma once
#include <algorithm>
#include <charconv>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <string_view>

namespace lia_paf {
// Set only by the serial interval reader, before any align_one worker starts.
struct Projection {
    int64_t qlen, tlen, qoff, toff;
};
inline const Projection* projection = nullptr;
inline void number(std::string& out, int64_t n) {
    char b[32];
    auto p = std::to_chars(b, b + sizeof(b), n);
    out.append(b, p.ptr);
}
template <class C, class F> auto runs(const C& c, F visit, int) -> decltype(c.each(visit), void()) {
    c.each(visit);
}
template <class F> void runs(std::string_view c, F visit, long) {
    while (!c.empty()) {
        int n = 0;
        auto r = std::from_chars(c.data(), c.data() + c.size(), n);
        if (r.ec != std::errc{} || r.ptr == c.data() + c.size() || n <= 0)
            throw std::runtime_error("Invalid PAF source CIGAR");
        visit(n, *r.ptr);
        c.remove_prefix(r.ptr - c.data() + 1);
    }
}
template <class C, class Scores>
void row(std::string& out, std::string& cg, std::string_view q, std::string_view t,
         std::string_view qname, std::string_view tname, int64_t qs, int64_t qe, int64_t ts,
         int64_t te, bool rev, const C& cigar, const Scores& scores) {
    if (qs < 0 || ts < 0 || qe < qs || te < ts || qe > int64_t(q.size()) || te > int64_t(t.size()))
        throw std::runtime_error("Invalid PAF coordinates");
    int64_t x = qs, y = rev ? int64_t(t.size()) - te : ts, ye = rev ? int64_t(t.size()) - ts : te;
    int64_t matches = 0, columns = 0, score = 0, span = 0;
    char prev = 0;
    cg.clear();
    auto flush = [&] {
        if (!span)
            return;
        const auto first = cg.size();
        number(cg, span);
        cg += prev;
        if (rev)
            std::reverse(cg.begin() + first, cg.end());
        if (prev != 'M')
            score -= 400 + 30 * span;
    };
    runs(
        cigar,
        [&](int n, char op) {
            if (op == '=' || op == 'X')
                op = 'M';
            if (n <= 0 || (op != 'M' && op != 'I' && op != 'D') || (op != 'D' && x + n > qe) ||
                (op != 'I' && y + n > ye))
                throw std::runtime_error("PAF CIGAR exceeds alignment");
            if (op != prev) {
                flush();
                prev = op;
                span = 0;
            }
            span += n;
            columns += n;
            if (op == 'M')
                for (int i = 0; i < n; ++i) {
                    unsigned a = uint8_t(q[x + i]), b = uint8_t(t[y + i]);
                    score += scores[a * 256 + b];
                    matches += a == b && (a == 'A' || a == 'C' || a == 'G' || a == 'T');
                }
            if (op != 'D')
                x += n;
            if (op != 'I')
                y += n;
        },
        0);
    flush();
    if (x != qe || y != ye)
        throw std::runtime_error("PAF CIGAR does not reach endpoint");
    if (rev)
        std::reverse(cg.begin(), cg.end());
    auto field = [&](int64_t n) {
        out += '\t';
        number(out, n);
    };
    const int64_t qo = projection ? projection->qoff : 0, to = projection ? projection->toff : 0;
    out += qname;
    field(projection ? projection->qlen : q.size());
    field(qo + qs);
    field(qo + qe);
    out += rev ? "\t-\t" : "\t+\t";
    out += tname;
    field(projection ? projection->tlen : t.size());
    field(to + ts);
    field(to + te);
    field(matches);
    field(columns);
    out += "\t255\tcg:Z:";
    out += cg;
    out += "\tAS:i:";
    number(out, score);
    out += '\n';
}
}  // namespace lia_paf
