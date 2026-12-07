#pragma once
#include <cmath>
#include <iomanip>
#include <ostream>
#include <stdexcept>
#include <string_view>
#include <vector>

// Minimal streaming JSON writer with no external dependencies.
class Json {
    std::ostream& out;
    struct Level {
        bool object, first = true, value_pending = false;
    };
    std::vector<Level> levels;
    void before() {
        if (levels.empty())
            return;
        auto& level = levels.back();
        if (level.object) {
            if (!level.value_pending)
                throw std::logic_error("JSON key required");
            level.value_pending = false;
        } else {
            if (!level.first)
                out << ',';
            level.first = false;
        }
    }
    void quote(std::string_view s) {
        static constexpr char hex[] = "0123456789abcdef";
        out << '"';
        std::size_t begin = 0;
        for (std::size_t i = 0; i < s.size(); ++i) {
            const unsigned char c = s[i];
            if (c == '"' || c == '\\' || c < 32) {
                if (i > begin)
                    out.write(s.data() + begin, i - begin);
                if (c == '"' || c == '\\')
                    out << '\\' << char(c);
                else
                    out << "\\u00" << hex[c >> 4] << hex[c & 15];
                begin = i + 1;
            }
        }
        if (begin < s.size())
            out.write(s.data() + begin, s.size() - begin);
        out << '"';
    }

  public:
    explicit Json(std::ostream& stream) : out(stream) {
        out << std::setprecision(17);
    }
    void object() {
        before();
        out << '{';
        levels.push_back({true});
    }
    void array() {
        before();
        out << '[';
        levels.push_back({false});
    }
    void end() {
        if (levels.empty() || levels.back().value_pending)
            throw std::logic_error("Incomplete JSON");
        out << (levels.back().object ? '}' : ']');
        levels.pop_back();
    }
    void key(std::string_view k) {
        auto& level = levels.back();
        if (!level.object || level.value_pending)
            throw std::logic_error("Unexpected JSON key");
        if (!level.first)
            out << ',';
        level.first = false;
        quote(k);
        out << ':';
        level.value_pending = true;
    }
    void string(std::string_view s) {
        before();
        quote(s);
    }
    template <class T> void number(T value) {
        before();
        out << value;
    }
    void real(double value) {
        if (!std::isfinite(value))
            throw std::domain_error("Nonfinite JSON number");
        number(value);
    }
    void boolean(bool value) {
        before();
        out << (value ? "true" : "false");
    }
    void null() {
        before();
        out << "null";
    }
    template <class T> void number(std::string_view k, T value) {
        key(k);
        number(value);
    }
    void string(std::string_view k, std::string_view value) {
        key(k);
        string(value);
    }
    void boolean(std::string_view k, bool value) {
        key(k);
        boolean(value);
    }
};
