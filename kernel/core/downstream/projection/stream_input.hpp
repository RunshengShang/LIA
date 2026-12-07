#pragma once
#include "input.hpp"

namespace rawsynteny {

// Sequential consumers finish using a GENERAL record and its CIGAR before
// this callback returns. Drop completed, page-aligned ranges from this process's
// resident set. The underlying file and the system page cache remain usable.
template <class F>
void stream_input(const projection::Mapping& file, const projection::Seq& query,
                  const projection::Seq& target, size_t begin, size_t end, F consume) {
    struct View {
        const char* data;
        size_t size;
    };
    constexpr size_t block = 1u << 20;
#ifndef _WIN32
    static const long page_size = ::sysconf(_SC_PAGESIZE);
#endif
    while (begin < end) {
        size_t after = begin + std::min(block, end - begin);
        if (after < end && file.data[after - 1] != '\n') {
            const auto* newline =
                static_cast<const char*>(memchr(file.data + after, '\n', end - after));
            after = newline ? size_t(newline - file.data) + 1 : end;
        }
        projection::parse(View{file.data + begin, after - begin}, query, target,
                          [&](projection::Block row) {
                              row.off += begin;
                              consume(row);
                          });
#ifndef _WIN32
        if (file.size >= block && page_size > 0) {
            const size_t page = static_cast<size_t>(page_size);
            const size_t aligned_begin = begin + (page - begin % page) % page;
            const size_t aligned_end = after - after % page;
            if (aligned_begin < aligned_end)
                ::madvise(const_cast<char*>(file.data + aligned_begin), aligned_end - aligned_begin,
                          MADV_DONTNEED);
        }
#endif
        begin = after;
    }
}
}  // namespace rawsynteny
