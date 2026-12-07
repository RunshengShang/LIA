#pragma once
#include <engine/json.hpp>
#include <map>
#include <variant>
#include <type_traits>

namespace standalone {
// Typed C++ audit data, serialized directly; no executable or interpreted data.
class Value {
  public:
    using Array = std::vector<Value>;
    using Object = std::map<std::string, Value>;
    std::variant<std::nullptr_t, bool, std::int64_t, double, std::string, Array, Object> data;
    Value() : data(nullptr) {
    }
    Value(std::nullptr_t) : data(nullptr) {
    }
    Value(bool v) : data(v) {
    }
    template <class T, std::enable_if_t<std::is_integral_v<T> && !std::is_same_v<T, bool>, int> = 0>
    Value(T v) : data(std::int64_t(v)) {
    }
    Value(double v) : data(v) {
    }
    Value(const char* v) : data(std::string(v)) {
    }
    Value(std::string v) : data(std::move(v)) {
    }
    Value(Array v) : data(std::move(v)) {
    }
    Value(Object v) : data(std::move(v)) {
    }
    static Value object(std::initializer_list<std::pair<const std::string, Value>> v = {}) {
        return Object(v);
    }
    static Value array(std::initializer_list<Value> v = {}) {
        return Array(v);
    }
    Value& operator[](const std::string& key) {
        return std::get<Object>(data)[key];
    }
    const Value& at(const std::string& key) const {
        return std::get<Object>(data).at(key);
    }
    bool contains(const std::string& key) const {
        return std::get<Object>(data).count(key);
    }
    void push(Value v) {
        std::get<Array>(data).push_back(std::move(v));
    }
    void write(Json& j) const {
        switch (data.index()) {
        case 0:
            j.null();
            break;
        case 1:
            j.boolean(std::get<bool>(data));
            break;
        case 2:
            j.number(std::get<std::int64_t>(data));
            break;
        case 3:
            j.real(std::get<double>(data));
            break;
        case 4:
            j.string(std::get<std::string>(data));
            break;
        case 5:
            j.array();
            for (const auto& v : std::get<Array>(data))
                v.write(j);
            j.end();
            break;
        case 6:
            j.object();
            for (const auto& [k, v] : std::get<Object>(data)) {
                j.key(k);
                v.write(j);
            }
            j.end();
            break;
        }
    }
};
template <class Range> inline Value values(const Range& range) {
    Value out = Value::array();
    for (const auto& v : range)
        out.push(v);
    return out;
}
}  // namespace standalone
