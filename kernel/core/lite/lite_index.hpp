#pragma once
#include <algorithm>
#include <array>
#include <atomic>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <mutex>
#include <set>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace lite {
namespace fs = std::filesystem;
using std::string;
using std::vector;
#ifndef LIA_LITE_WORD_LENGTH
#define LIA_LITE_WORD_LENGTH 19
#endif
constexpr int word_length = LIA_LITE_WORD_LENGTH, word_bits = 2 * word_length, bucket_bits = 18;
static_assert(word_length >= 13 && word_length <= 23);
struct Record {
    string name, bases;
};
struct Packed {
    size_t length = 0;
    vector<uint8_t> bytes;
    explicit Packed(const string& s) : length(s.size()), bytes((s.size() + 1) / 2) {
        for (size_t i = 0; i + 1 < s.size(); i += 2)
            bytes[i / 2] = uint8_t(s[i] | (s[i + 1] << 4));
        if (s.size() & 1)
            bytes.back() = s.back();
    }
    size_t size() const {
        return length;
    }
    char operator[](size_t i) const {
        return (bytes[i / 2] >> ((i & 1) * 4)) & 15;
    }
};
struct Reference {
    string name;
    Packed bases;
};
const std::array<unsigned char, 256> encoding = [] {
    std::array<unsigned char, 256> arr{};
    arr.fill(4);
    for (int i = 0; i < 4; ++i)
        arr["ACGT"[i]] = arr["acgt"[i]] = i;
    arr['x'] = arr['X'] = 5;
    return arr;
}();
inline char complement(char b) {
    return b < 4 ? char(b ^ 3) : b;
}
template <class F> void fasta(const fs::path& path, F receive) {
    std::ifstream f(path, std::ios::binary);
    if (!f)
        throw std::runtime_error("Cannot read " + path.string());
    Record record;
    std::set<string> names;
    string line;
    bool first = true;
    auto finish = [&] {
        if (record.name.empty())
            return;
        if (record.bases.empty())
            throw std::runtime_error("Empty FASTA record " + record.name);
        receive(std::move(record));
        record = {};
    };
    while (std::getline(f, line)) {
        if (first && line.compare(0, 3, "\xef\xbb\xbf") == 0)
            line.erase(0, 3);
        first = false;
        if (!line.empty() && line[0] == '>') {
            finish();
            size_t start = line.find_first_not_of(" \t", 1);
            if (start == string::npos)
                throw std::runtime_error("Missing FASTA identifier");
            record.name = line.substr(start, line.find_first_of(" \t\r", start) - start);
            if (record.name.empty() || !names.insert(record.name).second)
                throw std::runtime_error("Duplicate or empty FASTA identifier");
        } else {
            for (unsigned char c : line) {
                if (c <= 32)
                    continue;
                if (c > 127 || record.name.empty())
                    throw std::runtime_error("Invalid FASTA sequence");
                record.bases.push_back(char(encoding[c]));
            }
            if (record.bases.size() > size_t(INT32_MAX))
                throw std::runtime_error("FASTA record exceeds native coordinate range");
        }
    }
    if (f.bad() || names.empty())
        throw std::runtime_error("Unreadable or empty FASTA");
    finish();
}
template <class F> void parallel(size_t count, unsigned threads, F work) {
    if (!count)
        return;
    std::atomic<size_t> next{0};
    std::mutex mutex;
    std::exception_ptr failure;
    auto run = [&] {
        try {
            for (size_t i; (i = next.fetch_add(1)) < count;)
                work(i);
        } catch (...) {
            std::lock_guard<std::mutex> lock(mutex);
            if (!failure)
                failure = std::current_exception();
            next = count;
        }
    };
    vector<std::thread> pool;
    try {
        for (size_t i = 1; i < std::min<size_t>(threads, count); ++i)
            pool.emplace_back(run);
    } catch (...) {
        next = count;
        for (auto& t : pool)
            t.join();
        throw;
    }
    run();
    for (auto& t : pool)
        t.join();
    if (failure)
        std::rethrow_exception(failure);
}
inline uint64_t hash_word(uint64_t x) {
    x += 0x632be59bd9b4e019ULL;
    x ^= x >> 23;
    x *= 0x9e3779b97f4a7c15ULL;
    return x ^ (x >> 32);
}
template <class Seq, class F>
void seeds(const Seq& seq, int begin, int end, unsigned mask, F emit) {
    uint64_t forward = 0, reverse = 0;
    int valid = 0;
    constexpr uint64_t keep = (uint64_t(1) << word_bits) - 1;
    for (int i = begin; i < end; ++i) {
        unsigned b = uint8_t(seq[i]);
        if (b >= 4) {
            valid = 0;
            forward = reverse = 0;
            continue;
        }
        forward = ((forward << 2) | b) & keep;
        reverse = (reverse >> 2) | (uint64_t(b ^ 3) << (word_bits - 2));
        if (++valid < word_length)
            continue;
        bool rev = reverse < forward;
        uint64_t key = rev ? reverse : forward;
        if (!(hash_word(key) & mask))
            emit(key, i - word_length + 1, rev);
    }
}
struct Occ {
    uint32_t suffix, pos, id_strand;
};
static_assert(sizeof(Occ) == 12);
struct Index {
    vector<Reference> targets;
    vector<Occ> words;
    vector<size_t> offsets;
    unsigned mask, bits;
    Index(const fs::path& fasta_path, unsigned threads, unsigned sample_mask) : mask(sample_mask) {
        fasta(fasta_path,
              [&](Record&& r) { targets.push_back({std::move(r.name), Packed(r.bases)}); });
        constexpr int chunk = 4 * 1024 * 1024;
        struct Chunk {
            uint32_t rid;
            int begin, end;
        };
        vector<Chunk> chunks;
        for (size_t r = 0; r < targets.size(); ++r) {
            if (r > UINT32_MAX / 2)
                throw std::runtime_error("Too many reference records");
            for (size_t a = 0; a < targets[r].bases.size(); a += chunk)
                chunks.push_back(
                    {uint32_t(r), int(a), int(std::min(a + chunk, targets[r].bases.size()))});
        }
        size_t bases = 0;
        for (const auto& t : targets)
            bases += t.bases.size();
        bits = std::max(10, word_bits - 31);
        while (bits < bucket_bits && (size_t(1) << bits) < bases / (4 * (mask + 1)))
            ++bits;
        size_t buckets = size_t(1) << bits;
        const uint32_t suffix_mask = (uint32_t(1) << (word_bits - bits)) - 1;
        offsets.assign(buckets + 1, 0);
        auto bucket = [&](uint64_t x) { return size_t(x >> (word_bits - bits)); };
        size_t lanes = std::min<size_t>(threads, chunks.size());
        vector<vector<size_t>> cursor(lanes, vector<size_t>(buckets));
        auto scan = [&](size_t lane, auto visit) {
            for (size_t i = lane; i < chunks.size(); i += lanes) {
                auto c = chunks[i];
                seeds(targets[c.rid].bases, std::max(0, c.begin - word_length + 1), c.end, mask,
                      [&](uint64_t key, int p, bool rev) {
                          visit(key, p, 2 * c.rid + unsigned(rev));
                      });
            }
        };
        parallel(lanes, threads, [&](size_t lane) {
            scan(lane, [&](uint64_t key, int, uint32_t) { ++cursor[lane][bucket(key)]; });
        });
        for (size_t b = 0; b < buckets; ++b) {
            size_t pos = offsets[b];
            for (auto& lane : cursor) {
                size_t n = lane[b];
                lane[b] = pos;
                pos += n;
            }
            offsets[b + 1] = pos;
        }
        words.resize(offsets.back());
        parallel(lanes, threads, [&](size_t lane) {
            scan(lane, [&](uint64_t key, int p, uint32_t id) {
                words[cursor[lane][bucket(key)]++] = {uint32_t(key) & suffix_mask, uint32_t(p), id};
            });
        });
        cursor.clear();
        constexpr size_t batch = 128;
        parallel(buckets / batch, threads, [&](size_t k) {
            for (size_t b = k * batch; b < (k + 1) * batch; ++b)
                std::sort(words.begin() + offsets[b], words.begin() + offsets[b + 1],
                          [](Occ x, Occ y) {
                              return x.suffix != y.suffix         ? x.suffix < y.suffix
                                     : x.id_strand != y.id_strand ? x.id_strand < y.id_strand
                                                                  : x.pos < y.pos;
                          });
        });
    }
    std::pair<size_t, size_t> range(uint64_t key, size_t limit) const {
        size_t b = key >> (word_bits - bits);
        auto lo = words.begin() + offsets[b], hi = words.begin() + offsets[b + 1];
        uint32_t suffix = uint32_t(key) & ((uint32_t(1) << (word_bits - bits)) - 1);
        auto first =
            std::lower_bound(lo, hi, suffix, [](Occ w, uint32_t k) { return w.suffix < k; });
        if (first == hi || first->suffix != suffix ||
            (size_t(hi - first) > limit && first[limit].suffix == suffix))
            return {};
        auto after = first + 1;
        while (after != hi && after->suffix == suffix)
            ++after;
        return {size_t(first - words.begin()), size_t(after - first)};
    }
};
}  // namespace lite
