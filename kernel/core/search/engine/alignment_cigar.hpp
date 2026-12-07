#pragma once
#include <array>
#include <charconv>
#include <cstdint>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
namespace lia_encoded {
template <class Work> inline void text_runs(std::string_view s, Work process) {
    while (!s.empty()) {
        int n = 0;
        auto r = std::from_chars(s.data(), s.data() + s.size(), n);
        if (r.ec != std::errc{} || n < 1 || r.ptr == s.data() + s.size())
            throw std::runtime_error("Invalid CIGAR length");
        char op = *r.ptr;
        s.remove_prefix(r.ptr - s.data() + 1);
        process(n, op);
    }
}
class Cigar {
    static constexpr std::string_view operations = "MID=X";
    std::array<unsigned char, 8> storage{1};
    static_assert(sizeof(uintptr_t) == 8 && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__);
    bool local() const {
        return storage[0] & 1;
    }
    unsigned char* ptr() const {
        unsigned char* p;
        std::memcpy(&p, storage.data(), 8);
        return p;
    }
    std::string_view bytes() const {
        if (local())
            return {reinterpret_cast<const char*>(storage.data() + 1), size_t(storage[0] >> 1)};
        auto p = ptr();
        uint32_t n;
        std::memcpy(&n, p, 4);
        return {reinterpret_cast<const char*>(p + 4), n};
    }
    void release() {
        if (!local())
            delete[] ptr();
    }
    void set(std::string_view encoded) {
        if (encoded.size() > UINT32_MAX)
            throw std::length_error("Encoded CIGAR too long");
        std::array<unsigned char, 8> next{};
        if (encoded.size() <= 7) {
            next[0] = static_cast<unsigned char>(encoded.size() * 2 + 1);
            if (!encoded.empty())
                std::memcpy(next.data() + 1, encoded.data(), encoded.size());
        } else {
            uint32_t n = encoded.size();
            auto p = new unsigned char[size_t(n) + 4];
            std::memcpy(p, &n, 4);
            std::memcpy(p + 4, encoded.data(), n);
            std::memcpy(next.data(), &p, 8);
        }
        release();
        storage = next;
    }
    static void encode(std::string& out, std::string_view text) {
        text_runs(text, [&](int n, char op) {
            size_t index = operations.find(op);
            if (index == operations.npos)
                throw std::runtime_error("Unknown CIGAR operation");
            uint64_t v = (uint64_t(n - 1) << 3) | index;
            while (v >= 128) {
                out.push_back(char(v | 128));
                v >>= 7;
            }
            out.push_back(char(v));
        });
    }

  public:
    Cigar() = default;
    Cigar(const std::string& text) {
        *this = text;
    }
    Cigar(const Cigar& other) {
        set(other.bytes());
    }
    Cigar(Cigar&& other) noexcept : storage(other.storage) {
        other.storage[0] = 1;
    }
    ~Cigar() {
        release();
    }
    Cigar& operator=(Cigar&& other) noexcept {
        if (this != &other) {
            release();
            storage = other.storage;
            other.storage[0] = 1;
        }
        return *this;
    }
    Cigar& operator=(const std::string& text) {
        std::string tmp;
        encode(tmp, text);
        set(tmp);
        return *this;
    }
    Cigar& operator+=(const Cigar& other) {
        std::string tmp(bytes());
        tmp += other.bytes();
        set(tmp);
        return *this;
    }
    Cigar& operator+=(std::string_view text) {
        std::string tmp(bytes());
        encode(tmp, text);
        set(tmp);
        return *this;
    }
    Cigar& operator+=(const std::string& text) {
        return *this += std::string_view(text);
    }
    template <class Work> void each(Work work) const {
        auto s = bytes();
        const unsigned char* p = reinterpret_cast<const unsigned char*>(s.data());
        const unsigned char* end = p + s.size();
        while (p != end) {
            uint64_t v = *p++;
            if (v >= 128) {
                v &= 127;
                unsigned shift = 7;
                for (;;) {
                    unsigned c = *p++;
                    v |= uint64_t(c & 127) << shift;
                    if (c < 128)
                        break;
                    shift += 7;
                }
            }
            work(int(v >> 3) + 1, operations[v & 7]);
        }
    }
};
template <class T, class Work> inline void each(const T& cigar, Work work) {
    if constexpr (std::is_same_v<T, Cigar>)
        cigar.each(work);
    else
        text_runs(std::string_view(cigar), work);
}
}  // namespace lia_encoded
