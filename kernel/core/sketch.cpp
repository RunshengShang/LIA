#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace {
using U64 = uint64_t;
constexpr std::array<int, 3> lengths{15, 21, 31};
U64 hash_word(U64 v) {
    v ^= v >> 30;
    v *= UINT64_C(0xbf58476d1ce4e5b9);
    v ^= v >> 27;
    v *= UINT64_C(0x94d049bb133111eb);
    return v ^ (v >> 31);
}
struct Key {
    U64 hash;
    unsigned count;
};
struct Sketch {
    std::array<std::vector<Key>, 3> keys;
    std::array<U64, 256> spectrum{};
    U64 bases = 0;
    double gc = 0;
};
class Builder {
    std::array<std::vector<U64>, 3> sampled;
    std::array<U64, 256> spectrum{};
    U64 forward = 0, reverse = 0, bases = 0, gc = 0;
    unsigned valid = 0;
    void reset() {
        valid = 0;
        forward = reverse = 0;
    }

  public:
    void span(std::string_view text, bool first_is_header = false) {
        reset();
        if (text.substr(0, 3) == "\xef\xbb\xbf")
            text.remove_prefix(3);
        bool header = first_is_header, line_start = true;
        for (char c : text) {
            if (c == '\n') {
                header = false;
                line_start = true;
                continue;
            }
            if (line_start && c == '>') {
                header = true;
                reset();
            }
            line_start = false;
            if (header || c == '\r' || c == ' ' || c == '\t')
                continue;
            unsigned code;
            switch (c | 32) {
            case 'a':
                code = 0;
                break;
            case 'c':
                code = 1;
                break;
            case 'g':
                code = 2;
                break;
            case 't':
                code = 3;
                break;
            default:
                reset();
                continue;
            }
            ++bases;
            gc += (code == 1 || code == 2);
            forward = (forward << 2) | code;
            reverse = (reverse >> 2) | (U64(3 - code) << 60);
            valid = std::min(valid + 1, 31u);
            if (valid >= 4)
                ++spectrum[std::min(forward & 255u, reverse >> 54)];
            for (size_t i = 0; i < lengths.size(); ++i) {
                unsigned k = lengths[i];
                if (valid < k)
                    continue;
                U64 mask = (U64(1) << (2 * k)) - 1;
                U64 word = std::min(forward & mask, reverse >> (2 * (31 - k)));
                // Homopolymers and short tandem repeats occur across distant taxa.
                if (((word ^ (word >> 2)) & ((U64(1) << (2 * k - 2)) - 1)) == 0 ||
                    ((word ^ (word >> 6)) & ((U64(1) << (2 * k - 6)) - 1)) == 0 ||
                    ((word ^ (word >> 4)) & ((U64(1) << (2 * k - 4)) - 1)) == 0)
                    continue;
                U64 h = hash_word(word);
                if ((h & 31) == 0)
                    sampled[i].push_back(h);
            }
        }
    }
    Sketch finish() {
        Sketch s;
        s.spectrum = spectrum;
        s.bases = bases;
        s.gc = bases ? double(gc) / bases : 0;
        for (size_t j = 0; j < sampled.size(); ++j) {
            auto& raw = sampled[j];
            std::sort(raw.begin(), raw.end());
            for (size_t i = 0; i < raw.size();) {
                size_t end = i + 1;
                while (end < raw.size() && raw[end] == raw[i])
                    ++end;
                s.keys[j].push_back({raw[i], unsigned(end - i)});
                i = end;
            }
        }
        return s;
    }
};
Sketch sketch(const std::string& path, size_t windows) {
    std::ifstream f(std::filesystem::u8path(path), std::ios::binary | std::ios::ate);
    if (!f)
        throw std::runtime_error("Cannot open FASTA: " + path);
    auto size = static_cast<U64>(f.tellg());
    constexpr size_t width = 65536;
    Builder b;
    if (size <= windows * width) {
        std::string buf(size, '\0');
        f.seekg(0);
        f.read(buf.data(), buf.size());
        b.span(buf);
    } else {
        std::string buf(width, '\0');
        f.seekg(0);
        U64 last_offset = 0;
        bool last_header = f.peek() == '>';
        for (size_t i = 0; i < windows; ++i) {
            U64 offset = (size / windows) * i + (size % windows) * i / windows +
                         size / (2 * windows) - width / 2;
            f.seekg(offset);
            f.read(buf.data(), buf.size());
            auto start = buf.find('\n'), end = buf.rfind('\n');
            if (start != std::string::npos && start != end)
                b.span(std::string_view(buf).substr(start + 1, end - start));
            else {
                // Unwrapped sequence lines may exceed a sampling window. Find
                // the preceding line start, bounding total backwards reads by file size.
                bool header = last_header;
                U64 pos = offset;
                while (pos > last_offset) {
                    auto n = std::min<U64>(pos - last_offset, width);
                    pos -= n;
                    std::string prev(n, '\0');
                    f.seekg(pos);
                    f.read(prev.data(), n);
                    auto newline = prev.rfind('\n');
                    if (newline == std::string::npos)
                        continue;
                    if (newline + 1 < prev.size())
                        header = prev[newline + 1] == '>';
                    else {
                        f.seekg(pos + newline + 1);
                        header = f.peek() == '>';
                    }
                    break;
                }
                b.span(buf, header);
                last_header = (end == std::string::npos)
                                  ? header
                                  : (end + 1 < buf.size() && buf[end + 1] == '>');
                if (end == buf.size() - 1) {
                    f.seekg(offset + width);
                    last_header = f.peek() == '>';
                }
                last_offset = offset + width;
            }
        }
    }
    return b.finish();
}
// Calibration exemplars contain hashes only. Query names never enter scoring.
struct Signature {
    uint32_t tier;
    std::array<std::vector<U64>, 2> keys;
};
std::array<std::vector<U64>, 2> signature(const Sketch& s) {
    std::array<std::vector<U64>, 2> out;
    for (size_t j = 0; j < 2; ++j)
        for (const auto& k : s.keys[j + 1])
            if ((k.hash & 127) == 0)
                out[j].push_back(k.hash);
    return out;
}
template <class T> void binary_write(std::ostream& out, T v) {
    out.write(reinterpret_cast<const char*>(&v), sizeof(v));
}
template <class T> T binary_read(std::istream& in) {
    T v{};
    in.read(reinterpret_cast<char*>(&v), sizeof(v));
    return v;
}
std::vector<Signature> load_bank(const char* path) {
    std::ifstream in(std::filesystem::u8path(path), std::ios::binary);
    in.exceptions(std::ios::failbit | std::ios::badbit);
    char magic[8];
    in.read(magic, 8);
    if (std::string_view(magic, 8) != "LIASK001")
        throw std::runtime_error("Invalid sketch model");
    auto count = binary_read<uint32_t>(in);
    if (count > 256)
        throw std::runtime_error("Invalid exemplar count");
    std::vector<Signature> out(count);
    for (auto& row : out) {
        row.tier = binary_read<uint32_t>(in);
        if (row.tier > 4)
            throw std::runtime_error("Invalid tier");
        for (auto& keys : row.keys) {
            auto n = binary_read<uint32_t>(in);
            if (n > 1000000)
                throw std::runtime_error("Invalid signature length");
            keys.resize(n);
            in.read(reinterpret_cast<char*>(keys.data()), n * sizeof(U64));
        }
    }
    return out;
}
std::array<std::array<double, 2>, 4> bank_scores(const Sketch& s,
                                                 const std::vector<Signature>& bank) {
    auto query = signature(s);
    std::array<std::array<double, 2>, 4> scores{};
    for (const auto& exemplar : bank)
        if (exemplar.tier < 4)
            for (size_t j = 0; j < 2; ++j) {
                const auto& a = exemplar.keys[j];
                const auto& b = query[j];
                size_t i = 0, k = 0, common = 0;
                while (i < a.size() && k < b.size()) {
                    if (a[i] < b[k])
                        ++i;
                    else if (b[k] < a[i])
                        ++k;
                    else {
                        ++common;
                        ++i;
                        ++k;
                    }
                }
                double norm = std::sqrt(double(std::max<size_t>(a.size(), 1)) *
                                        std::max<size_t>(b.size(), 1));
                scores[exemplar.tier][j] = std::max(scores[exemplar.tier][j], common / norm);
            }
    return scores;
}
double secs(std::chrono::steady_clock::time_point t) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count();
}
}  // namespace
int main(int argc, char** argv) {
    try {
        if (argc < 3)
            throw std::runtime_error("Usage: lia-sketch reference.fa query.fa [...]");
        if ((std::string_view(argv[1]) == "--signature" ||
             std::string_view(argv[1]) == "--reference-signature") &&
            argc == 4) {
            auto keys =
                signature(sketch(argv[2], std::string_view(argv[1]) == "--signature" ? 32 : 128));
            std::ofstream out(std::filesystem::u8path(argv[3]), std::ios::binary);
            out.exceptions(std::ios::failbit | std::ios::badbit);
            for (const auto& list : keys) {
                binary_write(out, uint32_t(list.size()));
                out.write(reinterpret_cast<const char*>(list.data()), list.size() * sizeof(U64));
            }
            return 0;
        }
        int first = 1;
        std::vector<Signature> bank;
        if (std::string_view(argv[1]) == "--bank" && argc >= 5) {
            bank = load_bank(argv[2]);
            first = 3;
        }
        auto t = std::chrono::steady_clock::now();
        auto ref = sketch(argv[first], 128);
        double anchor = 0;
        if (!bank.empty()) {
            auto refkeys = signature(ref);
            for (const auto& row : bank)
                if (row.tier == 4) {
                    const auto& a = row.keys[1];
                    const auto& b = refkeys[1];
                    size_t i = 0, j = 0, common = 0;
                    while (i < a.size() && j < b.size()) {
                        if (a[i] < b[j])
                            ++i;
                        else if (b[j] < a[i])
                            ++j;
                        else {
                            ++common;
                            ++i;
                            ++j;
                        }
                    }
                    if (std::min(a.size(), b.size()) >= 64)
                        anchor = double(common) / std::min(a.size(), b.size());
                }
        }
        double reference_s = secs(t);
        for (int arg = first + 1; arg < argc; ++arg) {
            t = std::chrono::steady_clock::now();
            auto q = sketch(argv[arg], 32);
            std::cout << std::setprecision(10) << "{\"reference_bases\":" << ref.bases
                      << ",\"query_bases\":" << q.bases << ",\"reference_anchor\":" << anchor
                      << ",\"reference_seconds\":" << reference_s << ",\"query_gc\":" << q.gc
                      << ",\"k\":[";
            for (size_t j = 0; j < lengths.size(); ++j) {
                const auto& a = ref.keys[j];
                const auto& b = q.keys[j];
                size_t i = 0, shared = 0, weights = 0, hitweights = 0, repeats = 0;
                for (const auto& word : b) {
                    auto w = std::min(word.count, 8u);
                    weights += w;
                    while (i < a.size() && a[i].hash < word.hash)
                        ++i;
                    if (i == a.size() || a[i].hash != word.hash)
                        continue;
                    ++shared;
                    hitweights += w;
                    repeats += a[i].count >= 3;
                }
                if (j)
                    std::cout << ',';
                std::cout << "{\"k\":" << lengths[j] << ",\"reference\":" << a.size()
                          << ",\"query\":" << b.size() << ",\"shared\":" << shared
                          << ",\"hit_weight\":" << hitweights << ",\"weight\":" << weights
                          << ",\"repeat_hits\":" << repeats << "}";
            }
            auto scores = bank_scores(q, bank);
            std::cout << "],\"exemplars\":[";
            for (size_t tier = 0; tier < scores.size(); ++tier) {
                if (tier)
                    std::cout << ',';
                std::cout << '[' << scores[tier][0] << ',' << scores[tier][1] << ']';
            }
            std::cout << "],\"spectrum\":[";
            for (size_t j = 0; j < q.spectrum.size(); ++j) {
                if (j)
                    std::cout << ',';
                std::cout << q.spectrum[j];
            }
            std::cout << "],\"query_seconds\":" << secs(t) << "}\n";
        }
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
