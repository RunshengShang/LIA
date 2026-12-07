#define LIA_ENGINEERED 1
#pragma once
#include <algorithm>
#include <array>
#include <atomic>
#include <charconv>
#include <climits>
#include <condition_variable>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <map>
#include <mutex>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <thread>
#include <tuple>
#include <vector>
#include <sys/stat.h>
#include "file_platform.hpp"

namespace projection {
namespace fs = std::filesystem;
using std::string;
using std::string_view;
using std::vector;
inline void require(bool valid, const string& msg) {
    if (!valid)
        throw std::runtime_error(msg);
}
inline void require(bool valid, const char* msg) {
    if (!valid)
        throw std::runtime_error(msg);
}
template <class T> T num(string_view s) {
    T v{};
    auto r = std::from_chars(s.data(), s.data() + s.size(), v);
    require(r.ec == std::errc{} && r.ptr == s.data() + s.size(), "Invalid integer");
    return v;
}
template <size_t N> std::array<string_view, N> fields(string_view line) {
    std::array<string_view, N> f;
    for (size_t i = 0; i < N - 1; ++i) {
        auto p = line.find('\t');
        require(p != line.npos, "Missing input column");
        f[i] = line.substr(0, p);
        line.remove_prefix(p + 1);
    }
    require(line.find('\t') == line.npos, "Unexpected input column");
    f.back() = line;
    return f;
}
struct Layout {
    int start, width;
    int64_t offset, stride;
};
struct Seq {
    string name;
    int length = 0;
    vector<Layout> layout;
};
struct Fasta {
    fs::path path;
    vector<Seq> seq;
    std::map<string, int> ids;
    // Included inside Fasta. The native driver creates a private directory for one
    // invocation. Reuse the line layout only while the underlying file is identical.
    struct FileIdentity {
        uint64_t device, inode, bytes;
        int64_t mtime_sec, mtime_ns, ctime_sec, ctime_ns;
    };
    static bool identity(const fs::path& p, FileIdentity& id) {
#ifdef _WIN32
        const HANDLE file = CreateFileW(p.c_str(), FILE_READ_ATTRIBUTES,
                                        FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE,
                                        nullptr, OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL, nullptr);
        if (file == INVALID_HANDLE_VALUE)
            return false;
        BY_HANDLE_FILE_INFORMATION info{};
        const bool ok = GetFileInformationByHandle(file, &info) != 0;
        CloseHandle(file);
        if (!ok || (info.dwFileAttributes & FILE_ATTRIBUTE_DIRECTORY))
            return false;
        id = {info.dwVolumeSerialNumber,
              (uint64_t(info.nFileIndexHigh) << 32) | info.nFileIndexLow,
              (uint64_t(info.nFileSizeHigh) << 32) | info.nFileSizeLow,
              info.ftLastWriteTime.dwHighDateTime,
              info.ftLastWriteTime.dwLowDateTime,
              info.ftCreationTime.dwHighDateTime,
              info.ftCreationTime.dwLowDateTime};
#else
        struct stat st{};
        if (stat(p.c_str(), &st) || !S_ISREG(st.st_mode))
            return false;
        id = {uint64_t(st.st_dev),    uint64_t(st.st_ino),     uint64_t(st.st_size),
#ifdef __APPLE__
              st.st_mtimespec.tv_sec, st.st_mtimespec.tv_nsec, st.st_ctimespec.tv_sec,
              st.st_ctimespec.tv_nsec};
#else
              st.st_mtim.tv_sec,   st.st_mtim.tv_nsec,  st.st_ctim.tv_sec,    st.st_ctim.tv_nsec};
#endif
#endif
        return true;
    }
    static fs::path cache_file(const FileIdentity& id) {
#ifdef _WIN32
        const wchar_t* dir = _wgetenv(L"LIA_PRIVATE_FASTA_INDEX");
        if (!dir || !fs::is_directory(dir) || fs::is_symlink(dir))
            return {};
#else
        const char* dir = getenv("LIA_PRIVATE_FASTA_INDEX");
        struct stat st{};
        if (!dir || lstat(dir, &st) || !S_ISDIR(st.st_mode) || st.st_uid != geteuid() ||
            (st.st_mode & 077))
            return {};
#endif
        return fs::path(dir) /
               (std::to_string(id.device) + "-" + std::to_string(id.inode) + ".idx");
    }
    bool load_layout(const fs::path& cache, const FileIdentity& expected) {
        std::ifstream in(cache, std::ios::binary);
        if (!in)
            return false;
        auto read = [&](auto& v) { return bool(in.read(reinterpret_cast<char*>(&v), sizeof(v))); };
        FileIdentity saved{};
        uint64_t version = 0, count = 0;
        if (!read(version) || version != 1 || !read(saved) ||
            memcmp(&saved, &expected, sizeof(saved)) || !read(count) || count > expected.bytes ||
            count > INT_MAX)
            return false;
        vector<Seq> entries;
        std::map<string, int> index;
        for (uint64_t i = 0; i < count; ++i) {
            Seq s;
            uint64_t namesize = 0, lines = 0;
            if (!read(namesize) || !namesize || namesize > expected.bytes || namesize > INT_MAX)
                return false;
            s.name.resize(namesize);
            if (!in.read(s.name.data(), namesize) || !read(s.length) || s.length <= 0 ||
                !read(lines) || !lines || lines > uint64_t(s.length) ||
                !index.emplace(s.name, int(i)).second)
                return false;
            s.layout.resize(lines);
            if (!in.read(reinterpret_cast<char*>(s.layout.data()), lines * sizeof(Layout)))
                return false;
            entries.push_back(std::move(s));
        }
        if (entries.empty() || in.peek() != std::char_traits<char>::eof() || in.bad())
            return false;
        seq.swap(entries);
        ids.swap(index);
        return true;
    }
    void save_layout(const fs::path& cache, const FileIdentity& original) const {
        FileIdentity current{};
        if (!identity(path, current) || memcmp(&current, &original, sizeof(current)))
            return;
        auto tmp = cache;
#ifdef _WIN32
        tmp += L"." + std::to_wstring(GetCurrentProcessId());
#else
        tmp += "." + std::to_string(getpid());
#endif
        std::ofstream out(tmp, std::ios::binary);
        if (!out)
            return;
        auto write = [&](const auto& v) {
            out.write(reinterpret_cast<const char*>(&v), sizeof(v));
        };
        write(uint64_t{1});
        write(original);
        write(uint64_t(seq.size()));
        for (const auto& s : seq) {
            write(uint64_t(s.name.size()));
            out.write(s.name.data(), s.name.size());
            write(s.length);
            write(uint64_t(s.layout.size()));
            out.write(reinterpret_cast<const char*>(s.layout.data()),
                      s.layout.size() * sizeof(Layout));
        }
        out.close();
        std::error_code error;
        if (out)
            fs::rename(tmp, cache, error);
        if (!out || error)
            fs::remove(tmp, error);
    }

    explicit Fasta(fs::path p) : path(std::move(p)) {
        FileIdentity id{};
        auto cache = identity(path, id) ? cache_file(id) : fs::path{};
        if (!cache.empty() && load_layout(cache, id))
            return;
        std::ifstream f(path, std::ios::binary);
        require(bool(f), "Cannot read FASTA");
        string line;
        int64_t offset = 0;
        while (std::getline(f, line)) {
            int64_t line_bytes = int64_t(line.size()) + 1;
            size_t i = 0;
            if (!offset && line.compare(0, 3, "\xef\xbb\xbf") == 0)
                i = 3;
            if (i < line.size() && line[i] == '>') {
                auto a = line.find_first_not_of(" \t", i + 1);
                require(a != string::npos, "Empty FASTA identifier");
                auto name = line.substr(a, line.find_first_of(" \t\r", a) - a);
                require(!name.empty() && ids.emplace(name, int(seq.size())).second,
                        "Duplicate or empty FASTA identifier");
                seq.push_back({std::move(name), 0, {}});
            } else {
                while (i < line.size()) {
                    i = line.find_first_not_of(" \t\r", i);
                    if (i == string::npos)
                        break;
                    size_t j = line.size();
                    for (char delimiter : {' ', '\t', '\r'}) {
                        auto hit =
                            static_cast<const char*>(memchr(line.data() + i, delimiter, j - i));
                        if (hit)
                            j = size_t(hit - line.data());
                    }
                    require(!seq.empty(), "Missing FASTA header");
                    auto& s = seq.back();
                    require(j - i <= size_t(INT_MAX - s.length),
                            "Record exceeds native coordinates");
                    int n = int(j - i);
                    bool same = false;
                    if (!s.layout.empty()) {
                        auto z = s.layout.back();
                        int rel = s.length - z.start;
                        same = n == z.width && rel % z.width == 0 &&
                               z.offset + (rel / z.width) * z.stride == offset + int64_t(i);
                    }
                    if (!same)
                        s.layout.push_back({s.length, n, offset + int64_t(i), line_bytes});
                    s.length += n;
                    i = j;
                }
            }
            offset += line_bytes;
        }
        require(!f.bad() && !seq.empty(), "Empty or unreadable FASTA");
        for (auto& s : seq)
            require(s.length > 0, "Empty record " + s.name);
        if (!cache.empty())
            save_layout(cache, id);
    }
};
inline char normalized(char c, bool complement) {
    static const auto table = [] {
        std::array<std::array<char, 256>, 2> a;
        for (auto& row : a)
            row.fill('N');
        string bases = "ACGTRYMKBDHVSWNX", rc = "TGCAYRKMVHDBSWNX";
        for (size_t i = 0; i < bases.size(); ++i)
            for (int delta : {0, 32}) {
                a[0][int(bases[i]) + delta] = bases[i];
                a[1][int(bases[i]) + delta] = rc[i];
            }
        return a;
    }();
    return table[complement][static_cast<unsigned char>(c)];
}
class SequenceReader {
    const Fasta& fasta;
    int fd;
    static constexpr int page_size = 4096;
    struct Page {
        int64_t index = -1;
        size_t n = 0;
        std::array<char, page_size> data;
    };
    vector<Page> cache;
    void bytes(int64_t off, int n, bool rev, string& out) {
        while (n) {
            int64_t k = off / page_size;
            auto& p = cache[k % cache.size()];
            int begin = int(off % page_size);
            if (p.index != k) {
                auto got = read_at(fd, p.data.data(), p.data.size(), k * page_size);
                require(got > 0, "Cannot read FASTA bases");
                p.index = k;
                p.n = size_t(got);
            }
            require(size_t(begin) < p.n, "Invalid FASTA offset");
            int take = std::min(n, int(p.n) - begin);
            for (int i = 0; i < take; ++i)
                out.push_back(normalized(p.data[begin + i], rev));
            n -= take;
            off += take;
        }
    }

  public:
    explicit SequenceReader(const Fasta& f) : fasta(f), fd(open_readonly(f.path)), cache(512) {
        require(fd >= 0, "Cannot open indexed FASTA");
    }
    ~SequenceReader() {
        close(fd);
    }
    void read(int id, int start, int n, bool rev, string& out) {
        out.clear();
        out.reserve(n);
        auto& s = fasta.seq[id];
        auto it = std::upper_bound(s.layout.begin(), s.layout.end(), start,
                                   [](int x, const Layout& r) { return x < r.start; }) -
                  1;
        while (n) {
            int rel = start - it->start, within = rel % it->width;
            int take = std::min(n, it->width - within);
            if (it + 1 != s.layout.end())
                take = std::min(take, (it + 1)->start - start);
            bytes(it->offset + (rel / it->width) * it->stride + within, take, rev, out);
            start += take;
            n -= take;
            if (it + 1 != s.layout.end() && start == (it + 1)->start)
                ++it;
        }
        if (rev)
            std::reverse(out.begin(), out.end());
    }
};
struct Mapping {
    int fd;
    size_t size;
    const char* data = nullptr;
    explicit Mapping(const fs::path& p) : fd(open_readonly(p)), size(0) {
#ifdef _WIN32
        require(fd >= 0, "Cannot open " + p.u8string());
        const auto file = reinterpret_cast<HANDLE>(_get_osfhandle(fd));
        LARGE_INTEGER length{};
        if (!GetFileSizeEx(file, &length)) {
            _close(fd);
            throw std::runtime_error("Cannot stat mapped input");
        }
        size = static_cast<size_t>(length.QuadPart);
        if (size) {
            const HANDLE mapping = CreateFileMappingW(file, nullptr, PAGE_READONLY, 0, 0, nullptr);
            if (!mapping) {
                _close(fd);
                throw std::runtime_error("Cannot create input mapping");
            }
            data = static_cast<const char*>(MapViewOfFile(mapping, FILE_MAP_READ, 0, 0, 0));
            CloseHandle(mapping);
            if (!data) {
                _close(fd);
                throw std::runtime_error("Cannot map input");
            }
        }
#else
        require(fd >= 0, "Cannot open " + p.string());
        struct stat st{};
        if (fstat(fd, &st) < 0) {
            close(fd);
            throw std::runtime_error("Cannot stat mapped input");
        }
        size = size_t(st.st_size);
        if (size) {
            auto v = mmap(nullptr, size, PROT_READ, MAP_PRIVATE, fd, 0);
            if (v == MAP_FAILED) {
                close(fd);
                throw std::runtime_error("Cannot map input");
            }
            data = static_cast<const char*>(v);
        }
#endif
    }
    ~Mapping() {
#ifdef _WIN32
        if (data)
            UnmapViewOfFile(data);
        _close(fd);
#else
        if (data)
            munmap(const_cast<char*>(data), size);
        close(fd);
#endif
    }
};
struct Pair {
    int q, t;
    fs::path path;
    uint64_t bytes;
};
inline vector<Pair> manifest(const fs::path& dir, const Fasta& q, const Fasta& t) {
    std::ifstream f(dir / "pairs.tsv");
    string line;
    auto next = [&] {
        if (!std::getline(f, line))
            return false;
        if (!line.empty() && line.back() == '\r')
            line.pop_back();
        return true;
    };
    require(next() && line == "query\ttarget\toutput", "Invalid pairs.tsv header");
    vector<Pair> pairs;
    std::set<std::pair<int, int>> known;
    std::set<string> names;
    while (next()) {
        auto v = fields<3>(line);
        int a = q.ids.at(string(v[0])), b = t.ids.at(string(v[1]));
        fs::path name(v[2]), p = dir / name;
        require(!name.empty() && name == name.filename() && !fs::is_symlink(p) &&
                    fs::is_regular_file(p),
                "Invalid GENERAL body");
        require(known.emplace(a, b).second && names.emplace(v[2]).second,
                "Duplicate pair or filename");
        pairs.push_back({a, b, p, fs::file_size(p)});
    }
    require(!f.bad() && pairs.size() == q.seq.size() * t.seq.size(), "Incomplete pair manifest");
    return pairs;
}
struct Op {
    int n;
    char code;
};
template <class F> void operations(string_view cigar, F fn) {
    while (!cigar.empty()) {
        int n = 0;
        auto r = std::from_chars(cigar.data(), cigar.data() + cigar.size(), n);
        require(!cigar.empty() && r.ec == std::errc{} && n > 0 &&
                    r.ptr < cigar.data() + cigar.size(),
                "Invalid CIGAR length");
        char c = *r.ptr;
        require(c == 'm' || c == 'i' || c == 'd', "Invalid GENERAL CIGAR operation");
        fn(n, c);
        cigar.remove_prefix(size_t(r.ptr - cigar.data()) + 1);
    }
}
struct Block {
    int q, e, t, u, paired;
    bool rev;
    int64_t score, rank;
    size_t off, len;
};
template <class Map, class F> void parse(const Map& m, const Seq& q, const Seq& t, F consume) {
    for (size_t p = 0; p < m.size;) {
        const char* begin = m.data + p;
        auto end = static_cast<const char*>(memchr(begin, '\n', m.size - p));
        size_t n = end ? size_t(end - begin) : m.size - p;
        p += n + bool(end);
        string_view s(begin, n);
        if (!s.empty() && s.back() == '\r')
            s.remove_suffix(1);
        auto f = fields<9>(s);
        require(f[1] == q.name && f[5] == t.name && (f[4] == "+" || f[4] == "-"),
                "GENERAL identifiers or strand disagree");
        Block b{num<int>(f[2]),
                num<int>(f[3]),
                num<int>(f[6]),
                num<int>(f[7]),
                0,
                f[4] == "-",
                num<int64_t>(f[0]),
                0,
                size_t(f[8].data() - m.data),
                f[8].size()};
        require(0 <= b.q && b.q < b.e && b.e <= q.length && 0 <= b.t && b.t < b.u &&
                    b.u <= t.length,
                "Invalid GENERAL coordinates");
        int64_t bound = 2000LL * ((b.e - b.q) + int64_t(b.u - b.t));
        require(b.score >= -bound && b.score <= bound, "Invalid native alignment score");
        int64_t nq = 0, nt = 0;
        operations(f[8], [&](int k, char op) {
            if (op != 'd')
                nq += k;
            if (op != 'i')
                nt += k;
            require(nq <= b.e - b.q && nt <= b.u - b.t, "CIGAR exceeds row bounds");
            if (op == 'm')
                b.paired += k;
        });
        require(nq == b.e - b.q && nt == b.u - b.t, "CIGAR endpoints disagree");
        consume(b);
    }
}
}  // namespace projection
