#pragma once
// Process ordinary single-record chromosome FASTAs in blocks. Unusual
// headers, additional records, and non-ASCII input use the original parser.
#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__))
#include <tmmintrin.h>
__attribute__((target("ssse3"))) static bool compact_fasta_lines(std::string& text, size_t start) {
    alignas(16) static constexpr auto drop = [] {
        std::array<std::array<unsigned char, 16>, 16> table{};
        for (int omit = 0; omit < 16; ++omit)
            for (int j = 0; j < 16; ++j)
                table[omit][j] = j == 15 ? 128 : j + (j >= omit);
        return table;
    }();
    size_t in = start, out = 0;
    for (; in + 16 <= text.size(); in += 16) {
        auto v = _mm_loadu_si128(reinterpret_cast<const __m128i*>(text.data() + in));
        auto linefeed = _mm_cmpeq_epi8(v, _mm_set1_epi8('\n'));
        auto unusual = _mm_andnot_si128(linefeed, _mm_cmplt_epi8(v, _mm_set1_epi8(33)));
        if (_mm_movemask_epi8(_mm_or_si128(unusual, _mm_cmpeq_epi8(v, _mm_set1_epi8('>')))))
            return false;
        unsigned skip = _mm_movemask_epi8(linefeed);
        if (!skip) {
            _mm_storeu_si128(reinterpret_cast<__m128i*>(text.data() + out), v);
            out += 16;
        } else if (!(skip & (skip - 1))) {
            auto mask =
                _mm_loadu_si128(reinterpret_cast<const __m128i*>(drop[__builtin_ctz(skip)].data()));
            _mm_storeu_si128(reinterpret_cast<__m128i*>(text.data() + out),
                             _mm_shuffle_epi8(v, mask));
            out += 15;
        } else {
            for (int i = 0; i < 16; ++i)
                if (!(skip & (1u << i)))
                    text[out++] = text[in + i];
        }
    }
    for (; in < text.size(); ++in) {
        unsigned char c = text[in];
        if (c >= 128 || c == '>' || (c < 33 && c != '\n'))
            return false;
        if (c != '\r' && c != '\n')
            text[out++] = c;
    }
    text.resize(out);
    return out != 0;
}
#endif
static std::string alignment_fasta(const std::string& path, bool& clean) {
    clean = false;
#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__))
    std::ifstream in(path, std::ios::binary | std::ios::ate);
    auto length = in.tellg();
    if (length >= 4000000 && __builtin_cpu_supports("ssse3")) {
        std::string buffer(static_cast<size_t>(length), '\0');
        in.seekg(0);
        if (!in.read(buffer.data(), length))
            throw std::runtime_error("Cannot read FASTA: " + path);
        auto head = buffer.find('\n');
        if (buffer[0] == '>' && head != std::string::npos &&
            compact_fasta_lines(buffer, head + 1)) {
            clean = true;
            return buffer;
        }
    }
#endif
    return fasta(path);
}
