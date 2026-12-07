#pragma once
#include <array>
#include <charconv>
#include <cstdint>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <unordered_map>
#include <zlib.h>

namespace lia_edges {
class Coverage {
    int size = 0;
    std::vector<uint64_t> bits;
    static uint64_t low(int n) {
        return n == 64 ? UINT64_MAX : ((uint64_t(1) << n) - 1);
    }

  public:
    void init(int n) {
        if (bits.empty()) {
            size = n;
            bits.resize((size_t(n) + 63) / 64);
        } else if (n != size)
            throw std::runtime_error("Inconsistent PAF axis length");
    }
    void cover(int a, int b) {
        if (a < 0 || b > size || b < a)
            throw std::runtime_error("Invalid PAF span");
        while (a < b) {
            int offset = a % 64, n = std::min(b - a, 64 - offset);
            bits[size_t(a) / 64] |= low(n) << offset;
            a += n;
        }
    }
    int free_from(int at, bool right, int limit) const {
        int todo = right ? std::min(limit, size - at) : std::min(limit, at), n = 0;
        while (n < todo) {
            int pos = right ? at + n : at - 1 - n, offset = pos % 64;
            int take = std::min(todo - n, right ? 64 - offset : offset + 1);
            uint64_t word = bits[size_t(pos) / 64];
            if (right) {
                word = (word >> offset) & low(take);
                if (word)
                    return n + __builtin_ctzll(word);
            } else {
                word = (word << (63 - offset)) & (~uint64_t(0) << (64 - take));
                if (word)
                    return n + __builtin_clzll(word);
            }
            n += take;
        }
        return n;
    }
};
template <class Visit> void gzip_lines(const char* path, Visit visit) {
    gzFile file = gzopen(path, "rb");
    if (!file)
        throw std::runtime_error("Cannot open backbone PAF");
    std::unique_ptr<gzFile_s, decltype(&gzclose)> owned(file, gzclose);
    std::array<char, 65536> buffer;
    std::string prefix;
    for (;;) {
        int n = gzread(file, buffer.data(), buffer.size());
        if (n < 0)
            throw std::runtime_error("Invalid backbone gzip");
        if (!n)
            break;
        std::string_view rest(buffer.data(), n);
        while (!rest.empty()) {
            auto at = rest.find('\n');
            if (at == rest.npos) {
                prefix += rest;
                break;
            }
            if (prefix.empty())
                visit(rest.substr(0, at));
            else {
                prefix += rest.substr(0, at);
                visit(std::string_view(prefix));
                prefix.clear();
            }
            rest.remove_prefix(at + 1);
        }
    }
    if (!prefix.empty())
        throw std::runtime_error("Incomplete backbone PAF row");
    if (gzclose(owned.release()) != Z_OK)
        throw std::runtime_error("Invalid gzip checksum");
}
struct Axis {
    int id;
    Coverage mask;
};
using Axes = std::map<std::string, Axis, std::less<>>;
inline Axis& get(Axes& axes, std::string_view name, int length) {
    auto it = axes.find(name);
    if (it == axes.end())
        it = axes.emplace(std::string(name), Axis{int(axes.size()), {}}).first;
    it->second.mask.init(length);
    return it->second;
}
struct Point {
    int q = -1, t = 0, x = 0, y = 0, side = 0;
    bool operator==(const Point& b) const {
        return std::tie(q, t, x, y, side) == std::tie(b.q, b.t, b.x, b.y, b.side);
    }
};
inline int plan(const char* input, int reach) {
    if (reach < 7 || reach > 4096)
        throw std::invalid_argument("Edge reach must be 7 to 4096");
    Axes queries, targets;
    std::vector<Point> recent(65536);
    std::ios::sync_with_stdio(false);
    std::cout.exceptions(std::ios::failbit | std::ios::badbit);
    for (bool enumerate : {false, true})
        gzip_lines(input, [&](std::string_view line) {
            auto next = [&] {
                auto tab = line.find('\t');
                auto value = line.substr(0, tab);
                line = tab == line.npos ? std::string_view{} : line.substr(tab + 1);
                return value;
            };
            std::array<std::string_view, 12> f;
            for (auto& field : f) {
                field = next();
                if (field.empty())
                    throw std::runtime_error("Incomplete PAF");
            }
            int qn = lia_gapfill::integer(f[1]), tn = lia_gapfill::integer(f[6]);
            int qs = lia_gapfill::integer(f[2]), qe = lia_gapfill::integer(f[3]);
            int ts = lia_gapfill::integer(f[7]), te = lia_gapfill::integer(f[8]);
            if (qe > qn || te > tn || qe < qs || te < ts || (f[4] != "+" && f[4] != "-"))
                throw std::runtime_error("Invalid PAF interval");
            auto& q = get(queries, f[0], qn);
            auto& t = get(targets, f[5], tn);
            bool rev = f[4] == "-";
            int x = rev ? qe : qs, y = ts;
            std::string_view cg;
            while (!line.empty()) {
                auto tag = next();
                if (tag.substr(0, 5) == "cg:Z:")
                    cg = tag.substr(5);
            }
            if (cg.empty())
                throw std::runtime_error("Missing PAF CIGAR");
            auto endpoint = [&](int a, int b, bool right, int support) {
                int qa = q.mask.free_from(a, right, reach);
                if (qa < 7)
                    return;
                bool target_right = right != rev;
                int ta = t.mask.free_from(b, target_right, reach);
                if (ta < 7)
                    return;
                Point key{q.id, t.id, a, b, 2 * int(rev) + int(right)};
                uint64_t h = (uint64_t(uint32_t(a)) * 0x9e3779b185ebca87ULL + uint32_t(b)) *
                             0xc2b2ae3d27d4eb4fULL;
                auto& slot = recent[(h ^ (h >> 31) ^ uint32_t(q.id * 37 + t.id * 13 + key.side)) &
                                    (recent.size() - 1)];
                if (slot == key)
                    return;
                slot = key;
                std::cout << f[0] << '\t' << (right ? a : a - qa) << '\t' << (right ? a + qa : a)
                          << '\t' << f[5] << '\t' << (target_right ? b : b - ta) << '\t'
                          << (target_right ? b + ta : b) << '\t' << (rev ? '-' : '+') << '\t'
                          << (right ? 'R' : 'L') << '\t' << support << '\n';
            };
            lia_paf::runs(
                cg,
                [&](int n, char op) {
                    if (op != 'M' && op != 'I' && op != 'D')
                        throw std::runtime_error("Unexpected native PAF operation");
                    int64_t nx = int64_t(x) + (op == 'D' ? 0 : (rev ? -int64_t(n) : n));
                    int64_t ny = int64_t(y) + (op == 'I' ? 0 : n);
                    if (nx < qs || nx > qe || ny > te)
                        throw std::runtime_error("PAF CIGAR exceeds specified span");
                    if (op == 'M') {
                        if (!enumerate) {
                            q.mask.cover(std::min(x, int(nx)), std::max(x, int(nx)));
                            t.mask.cover(y, int(ny));
                        } else {
                            endpoint(x, y, rev, n);
                            endpoint(int(nx), int(ny), !rev, n);
                        }
                    }
                    x = int(nx);
                    y = int(ny);
                },
                0);
            if (x != (rev ? qs : qe) || y != te)
                throw std::runtime_error("Wrong endpoint in first-pass PAF");
        });
    std::cout.flush();
    return 0;
}
}  // namespace lia_edges
