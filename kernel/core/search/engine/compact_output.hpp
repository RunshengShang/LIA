#pragma once
#include <engine/thread_object.hpp>
#include <zstd.h>
#include <zlib.h>
#include <lzma.h>
#include <algorithm>
#include <array>
#include <charconv>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace lia_compact {
constexpr std::string_view magic = "LIA197A1";
constexpr size_t chunk = 65536, group_size = 1024;
inline bool enabled = false;
inline void zcheck(size_t code) {
    if (ZSTD_isError(code))
        throw std::runtime_error(ZSTD_getErrorName(code));
}
inline void put_u(std::string& out, uint64_t n) {
    while (n >= 128) {
        out.push_back(char((n & 127) | 128));
        n >>= 7;
    }
    out.push_back(char(n));
}
inline void put_i(std::string& out, int64_t n) {
    put_u(out, n < 0 ? uint64_t(-(n + 1)) * 2 + 1 : uint64_t(n) * 2);
}
inline void put_text(std::string& out, std::string_view s) {
    put_u(out, s.size());
    out.append(s);
}
class Encoder : public std::streambuf {
    std::ofstream& file;
    std::unique_ptr<ZSTD_CCtx, decltype(&ZSTD_freeCCtx)> ctx{ZSTD_createCCtx(), ZSTD_freeCCtx};
    std::array<char, chunk> src{}, dst{};
    bool started = false, finished = false;
    void flush_bytes(ZSTD_EndDirective mode) {
        ZSTD_inBuffer in{src.data(), size_t(pptr() - pbase()), 0};
        size_t rem;
        do {
            ZSTD_outBuffer out{dst.data(), dst.size(), 0};
            rem = ZSTD_compressStream2(ctx.get(), &out, &in, mode);
            zcheck(rem);
            file.write(dst.data(), out.pos);
        } while (in.pos < in.size || (mode == ZSTD_e_end && rem));
        setp(src.data(), src.data() + src.size());
    }

  protected:
    int_type overflow(int_type c) override {
        flush_bytes(ZSTD_e_continue);
        if (!traits_type::eq_int_type(c, traits_type::eof())) {
            *pptr() = traits_type::to_char_type(c);
            pbump(1);
        }
        return traits_type::not_eof(c);
    }

  public:
    bool block_mode = false;
    bool background(unsigned workers) {
        if (!workers)
            return false;
        auto code = ZSTD_CCtx_setParameter(ctx.get(), ZSTD_c_nbWorkers, int(workers));
        return !ZSTD_isError(code);
    }
    explicit Encoder(std::ofstream& f, bool container = true, int level = 3) : file(f) {
        if (!ctx)
            throw std::bad_alloc();
        zcheck(ZSTD_CCtx_setParameter(ctx.get(), ZSTD_c_compressionLevel, level));
        zcheck(ZSTD_CCtx_setParameter(ctx.get(), ZSTD_c_checksumFlag, 1));
        setp(src.data(), src.data() + src.size());
        if (container) {
            sputn(magic.data(), magic.size());
            sputc('J');
        }
    }
    void bytes(std::string_view s) {
        if (sputn(s.data(), s.size()) != std::streamsize(s.size()))
            throw std::runtime_error("Short compact write");
    }
    void begin_blocks(std::string_view skeleton, uint64_t count) {
        if (started || pptr() - pbase() != std::ptrdiff_t(magic.size() + 1))
            throw std::logic_error("Late compact header");
        started = block_mode = true;
        src[magic.size()] = 'B';
        std::string header;
        put_text(header, skeleton);
        put_u(header, count);
        bytes(header);
    }
    void finish() {
        if (!finished) {
            flush_bytes(ZSTD_e_end);
            finished = true;
        }
    }
};
inline thread_local Encoder* active = nullptr;
inline LIA_THREAD_OBJECT(pair_name, std::filesystem::path{});
inline LIA_THREAD_OBJECT(general_path, std::filesystem::path{});
inline LIA_THREAD_OBJECT(query_name, std::string{});
inline LIA_THREAD_OBJECT(target_name, std::string{});
#include <engine/general_output.hpp>
inline std::string suffix() {
    return general_suffix();
}
class PairFile {
    std::ofstream file;
    std::unique_ptr<Encoder> encoder;
    std::unique_ptr<std::ostream> stream;
    std::unique_ptr<GeneralSink> general;

  public:
    explicit PairFile(const std::filesystem::path& path) : file(path, std::ios::binary) {
        file.exceptions(std::ios::failbit | std::ios::badbit);
        if (general_mode != GeneralMode::off) {
            general = std::make_unique<GeneralSink>(file, path);
            direct = general.get();
            pair_name = path.filename();
            general_path = path;
        } else if (enabled) {
            if (active)
                throw std::logic_error("Nested compact pair");
            encoder = std::make_unique<Encoder>(file);
            stream = std::make_unique<std::ostream>(encoder.get());
            stream->exceptions(std::ios::failbit | std::ios::badbit);
            active = encoder.get();
            pair_name = path.filename();
        }
    }
    std::ostream& output() {
        return stream ? *stream : file;
    }
    void close() {
        if (general)
            general->close();
        if (encoder)
            encoder->finish();
        file.close();
        active = nullptr;
        direct = nullptr;
    }
    ~PairFile() {
        if (active == encoder.get())
            active = nullptr;
        if (direct == general.get())
            direct = nullptr;
    }
};

constexpr std::string_view ops = "MID=X";
struct IdState {
    uint64_t last = 0;
    size_t index = 0;
};
struct Columns {
    std::array<std::string, 5> data;
    int64_t prev_q = 0, prev_t = 0;
    std::unordered_map<std::string, IdState> ids;
    void flush(Encoder& out) {
        std::string sizes;
        for (const auto& col : data)
            put_u(sizes, col.size());
        out.bytes(sizes);
        for (auto& col : data) {
            out.bytes(col);
            col.clear();
        }
    }
    template <class P> void append(const P& p) {
        auto& flags = data[0];
        auto& coords = data[1];
        auto& ident = data[2];
        auto& cg = data[3];
        auto& spans = data[4];
        unsigned tag = p.reverse ? 1 : 0;
        put_i(coords, p.qs - prev_q);
        put_i(coords, p.ts - prev_t);
        prev_q = p.qs;
        prev_t = p.ts;
        const std::string_view id = p.id;
        size_t split = id.size();
        while (split && id[split - 1] >= '0' && id[split - 1] <= '9')
            --split;
        uint64_t number = 0;
        bool numbered = split < id.size() && (id.size() - split == 1 || id[split] != '0');
        if (numbered) {
            auto res = std::from_chars(id.data() + split, id.data() + id.size(), number);
            numbered = res.ec == std::errc() && number <= uint64_t(INT64_MAX);
        }
        if (numbered) {
            const std::string prefix(id.substr(0, split));
            auto [it, inserted] = ids.try_emplace(prefix, IdState{0, ids.size()});
            put_u(ident, it->second.index);
            if (inserted)
                put_text(ident, prefix);
            put_i(ident, int64_t(number) - int64_t(it->second.last));
            it->second.last = number;
        } else {
            tag |= 2;
            put_text(ident, id);
        }
        const size_t before = cg.size();
        uint64_t q = 0, t = 0;
        bool valid = true;
        std::string_view cigar = p.cigar;
        for (size_t at = 0; at < cigar.size();) {
            auto start = at;
            while (at < cigar.size() && cigar[at] >= '0' && cigar[at] <= '9')
                ++at;
            uint64_t n = 0;
            if (at == start || at == cigar.size() || cigar[start] == '0' ||
                std::from_chars(cigar.data() + start, cigar.data() + at, n).ec != std::errc() ||
                n > INT32_MAX) {
                valid = false;
                break;
            }
            char op = cigar[at++];
            auto code = ops.find(op);
            if (code == std::string_view::npos) {
                valid = false;
                break;
            }
            put_u(cg, 1 + (n - 1) * 5 + code);
            if (op != 'D')
                q += n;
            if (op != 'I')
                t += n;
        }
        if (!valid) {
            tag |= 4;
            cg.resize(before);
            put_text(cg, cigar);
        } else
            put_u(cg, 0);
        if (!valid || q != uint64_t(p.qe - p.qs) || t != uint64_t(p.te - p.ts)) {
            tag |= 8;
            put_i(spans, p.qe - p.qs);
            put_i(spans, p.te - p.ts);
        }
        flags.push_back(char(tag));
    }
};
template <class Paths> void store(std::string_view skeleton, const Paths& paths) {
    active->begin_blocks(skeleton, paths.size());
    Columns cols;
    size_t used = 0;
    for (const auto& p : paths) {
        cols.append(p);
        if (++used == group_size) {
            cols.flush(*active);
            used = 0;
        }
    }
    if (used)
        cols.flush(*active);
}
}  // namespace lia_compact
