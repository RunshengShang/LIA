#pragma once
// Included after the native Value and Json types.
namespace lia_compact {
inline bool biological_json = false;
inline void axes(Json& out, size_t q, size_t t) {
    out.object();
    out.string("query", query_name);
    out.string("target", target_name);
    out.number("query_length", q);
    out.number("target_length", t);
    out.key("alignments");
}
inline std::string skeleton(size_t q, size_t t) {
    std::ostringstream buf;
    Json j(buf);
    axes(j, q, t);
    j.array();
    j.end();
    j.end();
    buf << '\n';
    return buf.str();
}
inline void write_result(Json& out, const standalone::Value& result, size_t q, size_t t) {
    if (direct || biological_json) {
        if (!direct) {
            axes(out, q, t);
            out.array();
        }
        const auto& rows = result.at("selected").at("base_alignments");
        const auto& primary = std::get<standalone::Value::Array>(rows.data);
        auto emit = [](GeneralSink& dest, const standalone::Value& p) {
            auto number = [&](const char* name) { return std::get<int64_t>(p.at(name).data); };
            auto str = [&](const char* name) -> const std::string& {
                return std::get<std::string>(p.at(name).data);
            };
            dest.row(number("query_start"), number("query_end"), number("target_start"),
                     number("target_end"), str("strand") == "-", str("cigar"));
        };

        const auto& supported = std::get<standalone::Value::Array>(
            result.at("supported_block_graph").at("base_alignments").data);
        auto geometry = [](const standalone::Value& p) {
            std::ostringstream text;
            Json row(text);
            row.array();
            for (const char* k :
                 {"query_start", "query_end", "target_start", "target_end", "strand"})
                p.at(k).write(row);
            std::string canonical;
            std::string_view c = std::get<std::string>(p.at("cigar").data);
            char previous = 0;
            int64_t span = 0;
            auto flush = [&] {
                if (span) {
                    decimal(canonical, span);
                    canonical += previous;
                }
            };
            while (!c.empty()) {
                int64_t n = 0;
                auto v = std::from_chars(c.data(), c.data() + c.size(), n);
                if (v.ec != std::errc{} || n <= 0 || n > INT32_MAX || v.ptr == c.data() + c.size())
                    throw std::runtime_error("Invalid CIGAR");
                char op = *v.ptr;
                c.remove_prefix(v.ptr - c.data() + 1);
                if (op == '=' || op == 'X')
                    op = 'M';
                if (op != previous) {
                    flush();
                    span = 0;
                    previous = op;
                }
                span += n;
            }
            flush();
            row.string(canonical);
            row.end();
            return text.str();
        };
        std::unordered_set<std::string> seen;
        auto write_unique = [&](const auto& group) {
            for (const auto& p : group)
                if (seen.insert(geometry(p)).second) {
                    if (direct) {
                        emit(*direct, p);
                        continue;
                    }
                    out.object();
                    for (const char* k : {"query_start", "query_end", "target_start", "target_end",
                                          "strand", "cigar"}) {
                        out.key(k);
                        p.at(k).write(out);
                    }
                    out.end();
                }
        };
        write_unique(primary);
        write_unique(supported);
        if (!direct) {
            out.end();
            out.end();
        }
        return;
    }
    if (!active) {
        result.write(out);
        return;
    }
    const auto& selected = result.at("selected").at("base_alignments");
    const auto& graph = result.at("supported_block_graph");
    const auto& all = graph.at("base_alignments");
    axes(out, q, t);
    selected.write(out);
    const auto& primary = std::get<standalone::Value::Array>(selected.data);
    const auto& supported = std::get<standalone::Value::Array>(all.data);
    auto row_key = [](const standalone::Value& row) {
        std::ostringstream s;
        Json j(s);
        row.write(j);
        return s.str();
    };
    size_t common = 0;
    while (common < std::min(primary.size(), supported.size()) &&
           row_key(primary[common]) == row_key(supported[common]))
        ++common;
    if (common == primary.size()) {
        if (common < supported.size()) {
            out.key("additional_alignments");
            out.array();
            for (size_t i = common; i < supported.size(); ++i)
                supported[i].write(out);
            out.end();
        }
    } else {
        // Include every supported row and preserve its multiplicity and order.
        std::unordered_map<std::string, size_t> indexes;
        for (size_t i = 0; i < primary.size(); ++i)
            indexes.try_emplace(row_key(primary[i]), i);
        std::vector<size_t> order;
        size_t next = primary.size();
        out.key("additional_alignments");
        out.array();
        for (const auto& row : supported) {
            auto [it, added] = indexes.try_emplace(row_key(row), next);
            if (added) {
                row.write(out);
                ++next;
            }
            order.push_back(it->second);
        }
        out.end();
        out.key("supported_order");
        out.array();
        for (size_t i : order)
            out.number(i);
        out.end();
    }
    for (const auto& item : std::get<standalone::Value::Object>(graph.data)) {
        if (item.first == "composition_alternatives" || item.first == "unresolved_repeat_blocks") {
            out.key(item.first);
            item.second.write(out);
        }
    }
    out.end();
}
inline void benchmark_metadata(const standalone::Value& result, const standalone::Value& timings) {
    const char* folder = std::getenv("LIA_COMPARISON_METADATA");
    if (!folder || !*folder)
        return;
    std::ofstream f(std::filesystem::path(folder) / (pair_name.string() + ".json"),
                    std::ios::binary);
    f.exceptions(std::ios::badbit | std::ios::failbit);
    Json out(f);
    out.object();
    for (const auto& item : std::get<standalone::Value::Object>(result.data)) {
        out.key(item.first);
        item.second.write(out);
    }
    out.key("timings");
    timings.write(out);
    out.end();
    f << '\n';
    f.close();
}
}  // namespace lia_compact
