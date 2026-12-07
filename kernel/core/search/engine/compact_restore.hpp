#pragma once
#include <engine/compact_output.hpp>
#include <engine/json.hpp>

namespace lia_compact {
inline void require(bool ok) {
    if (!ok)
        throw std::runtime_error("Invalid or incomplete LIA compact file");
}
class Reader {
    std::ifstream f;
    std::unique_ptr<ZSTD_DCtx, decltype(&ZSTD_freeDCtx)> ctx{ZSTD_createDCtx(), ZSTD_freeDCtx};
    std::array<char, chunk> in{}, out{};
    ZSTD_inBuffer src{in.data(), 0, 0};
    size_t next = 0, used = 0;
    bool ended = false;
    bool fill() {
        while (next == used && !ended) {
            if (src.pos == src.size) {
                f.read(in.data(), in.size());
                require(f.gcount() > 0 && !f.bad());
                src = {in.data(), size_t(f.gcount()), 0};
            }
            ZSTD_outBuffer dst{out.data(), out.size(), 0};
            size_t rc = ZSTD_decompressStream(ctx.get(), &dst, &src);
            zcheck(rc);
            next = 0;
            used = dst.pos;
            if (rc == 0) {
                require(src.pos == src.size && f.peek() == std::ifstream::traits_type::eof() &&
                        !f.bad());
                ended = true;
            }
        }
        return next < used;
    }

  public:
    explicit Reader(const std::filesystem::path& path) : f(path, std::ios::binary) {
        if (!f)
            throw std::runtime_error("Cannot open compact input");
        if (!ctx)
            throw std::bad_alloc();
    }
    uint8_t byte() {
        require(fill());
        return uint8_t(out[next++]);
    }
    std::string take(uint64_t n) {
        std::string value;
        while (n) {
            require(fill());
            size_t count = std::min<uint64_t>(used - next, n);
            value.append(out.data() + next, count);
            next += count;
            n -= count;
        }
        return value;
    }
    void finish() {
        require(!fill());
    }
    void copy(std::ostream& dest) {
        while (fill()) {
            dest.write(out.data() + next, used - next);
            next = used;
        }
    }
};
struct Cursor {
    std::string storage;
    size_t pos = 0;
    uint8_t byte() {
        require(pos < storage.size());
        return uint8_t(storage[pos++]);
    }
    std::string take(uint64_t n) {
        require(n <= storage.size() - pos);
        std::string answer(storage.data() + pos, size_t(n));
        pos += n;
        return answer;
    }
};
template <class R> uint64_t get_u(R& r) {
    uint64_t value = 0;
    for (unsigned shift = 0; shift <= 63; shift += 7) {
        unsigned b = r.byte();
        require(shift < 63 || b <= 1);
        value |= uint64_t(b & 127) << shift;
        if (!(b & 128))
            return value;
    }
    throw std::runtime_error("Invalid compact integer");
}
template <class R> int64_t get_i(R& r) {
    uint64_t v = get_u(r);
    return (v & 1) ? -1 - int64_t(v >> 1) : int64_t(v >> 1);
}
inline int64_t plus(int64_t a, int64_t b) {
    require(b >= 0 ? a <= INT64_MAX - b : a >= INT64_MIN - b);
    return a + b;
}
struct DecodeState {
    int64_t q = 0, t = 0;
    std::vector<std::pair<std::string, int64_t>> ids;
    template <class Consumer> void block(std::array<Cursor, 5>& c, Consumer& consume) {
        unsigned tag = c[0].byte();
        require(tag < 16);
        q = plus(q, get_i(c[1]));
        t = plus(t, get_i(c[1]));
        require(q >= 0 && t >= 0);
        std::string id;
        if (tag & 2)
            id = c[2].take(get_u(c[2]));
        else {
            auto k = get_u(c[2]);
            require(k <= ids.size());
            if (k == ids.size())
                ids.emplace_back(c[2].take(get_u(c[2])), 0);
            auto& item = ids[k];
            item.second = plus(item.second, get_i(c[2]));
            require(item.second >= 0);
            id = item.first + std::to_string(item.second);
        }
        std::string cigar;
        int64_t qs = 0, ts = 0;
        if (tag & 4) {
            require(tag & 8);
            cigar = c[3].take(get_u(c[3]));
        } else {
            while (uint64_t code = get_u(c[3])) {
                uint64_t n = (code - 1) / 5 + 1;
                require(n <= INT32_MAX);
                char op = ops[(code - 1) % 5];
                cigar += std::to_string(n);
                cigar += op;
                if (op != 'D')
                    qs = plus(qs, int64_t(n));
                if (op != 'I')
                    ts = plus(ts, int64_t(n));
            }
        }
        if (tag & 8) {
            qs = get_i(c[4]);
            ts = get_i(c[4]);
        }
        require(qs >= 0 && ts >= 0);
        consume(q, plus(q, qs), t, plus(t, ts), bool(tag & 1), cigar, id);
    }
};
template <class Consumer> void visit_blocks(Reader& reader, uint64_t total, Consumer consume) {
    DecodeState state;
    for (uint64_t start = 0; start < total;) {
        size_t count = size_t(std::min<uint64_t>(group_size, total - start));
        std::array<uint64_t, 5> sizes;
        for (auto& n : sizes)
            n = get_u(reader);
        require(sizes[0] == count);
        std::array<Cursor, 5> cols;
        for (size_t i = 0; i < cols.size(); ++i)
            cols[i].storage = reader.take(sizes[i]);
        for (size_t i = 0; i < count; ++i) {
            state.block(cols, consume);
        }
        for (const auto& col : cols)
            require(col.pos == col.storage.size());
        start += count;
    }
    reader.finish();
}
inline void restore(const std::filesystem::path& path, std::ostream& out) {
    Reader first(path);
    require(first.take(magic.size()) == magic);
    auto kind = first.byte();
    if (kind == 'J') {
        first.copy(out);
        return;
    }
    require(kind == 'B');
    auto meta = first.take(get_u(first));
    auto n = get_u(first);
    const std::string s = ",\"alignments\":[";
    auto a = meta.rfind(s);
    require(a != std::string::npos);
    a += s.size();
    require(meta.substr(a) == "]}\n");
    out.write(meta.data(), a);
    bool first_row = true;
    visit_blocks(first, n,
                 [&](int64_t q, int64_t qe, int64_t t, int64_t te, bool rev,
                     const std::string& cigar, const std::string& id) {
                     if (!first_row)
                         out.put(',');
                     first_row = false;
                     Json row(out);
                     row.object();
                     row.string("block_id", id);
                     row.string("cigar", cigar);
                     row.number("query_end", qe);
                     row.number("query_start", q);
                     row.string("strand", rev ? "-" : "+");
                     row.number("target_end", te);
                     row.number("target_start", t);
                     row.end();
                 });
    out.write(meta.data() + a, meta.size() - a);
}
}  // namespace lia_compact
