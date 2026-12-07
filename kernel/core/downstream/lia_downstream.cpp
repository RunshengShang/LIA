#define BOOST_BIND_GLOBAL_PLACEHOLDERS
#ifdef __APPLE__
#define _HAS_AUTO_PTR_ETC 0
#endif
#include <boost/property_tree/json_parser.hpp>

#include <algorithm>
#include <array>
#include <cerrno>
#include <charconv>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <map>
#include <memory>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <vector>
#ifdef _WIN32
#include "windows_process.hpp"
#else
#include <openssl/evp.h>
#include <fcntl.h>
#ifdef __APPLE__
#include <mach-o/dyld.h>
#include <stdio.h>
#else
#include <linux/fs.h>
#endif
#ifdef __linux__
#include <sys/syscall.h>
#endif
#include <sys/wait.h>
#include <unistd.h>
#endif

#include "frozen_policy.hpp"

namespace {

namespace fs = std::filesystem;
using Tree = boost::property_tree::ptree;
using Clock = std::chrono::steady_clock;

constexpr std::string_view usage =
    "Usage: lia-downstream --query FASTA --target FASTA --output DIRECTORY\n"
    "       (--alignments GENERAL_DIRECTORY | --aligner LIA1.0.0) [OPTIONS]\n"
    "\n"
    "  --downstream-mode MODE    one-to-one, query-to-many, or target-to-many\n"
    "  --search-mode TIER        Lite, Medium, High, Max, or auto\n"
    "                            One-to-one with --alignments reads raw/search.json or uses auto\n"
    "  --threads N              thread budget, 1 to 64 (default 16)\n"
    "  --preserve-coverage       retention with regional screening (one-to-one default)\n"
    "  --backbone-only           stop before default raw coverage retention\n"
    "  --rescue-engine PATH      use the two-anchor recovery executable\n"
    "  --retention-engine PATH   use a coverage retention executable\n"
    "  --coherence-filter PATH   use a regional-evidence filter\n"
    "  --supported-islands       retain supported isolated rows with coverage retention\n"
    "  --query-sizes PATH        override complete/query.sizes for regional screening\n"
    "  --native-projector PATH   override raw-profiled\n"
    "  --selector PATH           override adaptive-selector\n"
    "  --directional-selector PATH  override directional-selector\n"
    "  --audit-hashes            hash the input FASTAs, manifest, and published artifacts\n";

struct ArgumentError : std::runtime_error {
    using std::runtime_error::runtime_error;
};

void require(bool condition, const char* message) {
    if (!condition)
        throw std::runtime_error(message);
}

void argument(bool condition, const char* message) {
    if (!condition)
        throw ArgumentError(message);
}

bool exists_entry(const fs::path& path) {
    const auto type = fs::symlink_status(path).type();
    return type != fs::file_type::not_found;
}

struct Options {
    fs::path query, target, output, alignments, aligner;
    fs::path projector, selector, directional, rescue, retention, coherence, query_sizes;
    std::string mode = "one-to-one", tier = "auto";
    int threads = 16;
    bool preserve = false, backbone_only = false, supported_islands = false, audit_hashes = false;
};

std::string tier_label(std::string_view value) {
    try {
        return rawsynteny::frozen_search_tier(value);
    } catch (const std::invalid_argument& error) {
        throw ArgumentError(error.what());
    }
}

fs::path adjacent_executable(const fs::path& bin, std::string name) {
#ifdef _WIN32
    name += ".exe";
#endif
    return bin / name;
}

void set_environment(const char* key, const fs::path& value) {
#ifdef _WIN32
    if (!SetEnvironmentVariableW(fs::path(key).c_str(), value.c_str()))
        windows_runtime::fail("Set stage environment");
#else
    if (::setenv(key, value.c_str(), 1) != 0)
        throw std::system_error(errno, std::generic_category(), "Set stage environment");
#endif
}

Options options(int argc, char** argv) {
    Options args;
    bool explicitly_selected_tier = false;
#ifdef _WIN32
    const auto bin = windows_runtime::executable().parent_path();
#elif defined(__APPLE__)
    uint32_t size = 0;
    _NSGetExecutablePath(nullptr, &size);
    std::vector<char> buffer(size);
    if (_NSGetExecutablePath(buffer.data(), &size))
        throw std::runtime_error("Executable path unavailable");
    const auto bin = fs::canonical(buffer.data()).parent_path();
#else
    const auto bin = fs::read_symlink("/proc/self/exe").parent_path();
#endif
    args.projector = adjacent_executable(bin, "raw-profiled");
    args.selector = adjacent_executable(bin, "adaptive-selector");
    args.directional = adjacent_executable(bin, "directional-selector");
    const std::map<std::string_view, fs::path*> paths = {
        {"--query", &args.query},
        {"--target", &args.target},
        {"--output", &args.output},
        {"--alignments", &args.alignments},
        {"--aligner", &args.aligner},
        {"--native-projector", &args.projector},
        {"--selector", &args.selector},
        {"--directional-selector", &args.directional},
        {"--rescue-engine", &args.rescue},
        {"--retention-engine", &args.retention},
        {"--coherence-filter", &args.coherence},
        {"--query-sizes", &args.query_sizes},
    };
    const std::map<std::string_view, bool*> switches = {
        {"--preserve-coverage", &args.preserve},
        {"--backbone-only", &args.backbone_only},
        {"--supported-islands", &args.supported_islands},
        {"--audit-hashes", &args.audit_hashes},
    };
    for (int i = 1; i < argc; ++i) {
        const std::string_view word(argv[i]);
        const auto split = word.find('=');
        const auto flag = word.substr(0, split);
        if (const auto option = switches.find(flag); option != switches.end()) {
            argument(split == std::string_view::npos, "Boolean flags take no value");
            *option->second = true;
            continue;
        }
        const auto path = paths.find(flag);
        if (path == paths.end() && flag != "--downstream-mode" && flag != "--search-mode" &&
            flag != "--threads") {
            throw ArgumentError("Unknown option: " + std::string(flag));
        }
        argument(split != std::string_view::npos ||
                     (i + 1 < argc && std::string_view(argv[i + 1]).substr(0, 2) != "--"),
                 "An option value is missing");
        auto value =
            split == std::string_view::npos ? std::string_view(argv[++i]) : word.substr(split + 1);
        argument(!value.empty(), "Empty option value");
        if (path != paths.end())
            *path->second = fs::u8path(value);
        else if (flag == "--downstream-mode")
            args.mode = value;
        else if (flag == "--search-mode") {
            args.tier = tier_label(value);
            explicitly_selected_tier |= args.tier != "auto";
        } else {
            if (!value.empty() && value.front() == '+')
                value.remove_prefix(1);
            const auto parsed =
                std::from_chars(value.data(), value.data() + value.size(), args.threads);
            argument(parsed.ec == std::errc{} && parsed.ptr == value.data() + value.size(),
                     "Invalid --threads integer");
        }
    }
    argument(!args.query.empty() && !args.target.empty() && !args.output.empty(),
             "--query, --target, and --output are required");
    argument(args.alignments.empty() != args.aligner.empty(),
             "Provide exactly one of --alignments or --aligner");
    argument(args.threads >= 1 && args.threads <= 64, "--threads must be between 1 and 64");
    argument(args.mode == "one-to-one" || args.mode == "query-to-many" ||
                 args.mode == "target-to-many",
             "Unknown downstream mode");
    argument(args.alignments.empty() || args.mode != "one-to-one" || !explicitly_selected_tier,
             "One-to-one with --alignments reads the search tier from the archive. Omit "
             "--search-mode or use auto.");
    argument(int(args.preserve) + int(args.backbone_only) + int(!args.rescue.empty()) +
                     int(!args.retention.empty()) <=
                 1,
             "Recovery options are mutually exclusive");
    if (args.mode == "one-to-one" && !args.backbone_only && args.rescue.empty() &&
        args.retention.empty() && args.coherence.empty()) {
        args.preserve = true;
    }
    if (args.preserve) {
        const auto adjacent = fs::canonical(args.projector).parent_path();
        args.retention = adjacent_executable(adjacent, "raw-retain");
        if (args.coherence.empty())
            args.coherence = adjacent_executable(adjacent, "coherence-filter");
        args.supported_islands = true;
    }
    argument(!args.supported_islands || !args.retention.empty(),
             "--supported-islands requires coverage retention");
    argument(args.mode == "one-to-one" ||
                 (args.rescue.empty() && args.retention.empty() && args.coherence.empty()),
             "Raw recovery and regional filtering require one-to-one mode");
    return args;
}

class Scratch {
    fs::path path_;

  public:
    explicit Scratch(const fs::path& parent) {
#ifdef _WIN32
        path_ = windows_runtime::scratch_path(parent);
#else
        auto pattern = (parent / ".raw-synteny-XXXXXX").u8string();
        if (!::mkdtemp(pattern.data()))
            throw std::system_error(errno, std::generic_category(), "Create staging directory");
        path_ = std::move(pattern);
#endif
    }
    Scratch(const Scratch&) = delete;
    Scratch& operator=(const Scratch&) = delete;
    ~Scratch() {
        std::error_code ignored;
        fs::remove_all(path_, ignored);
    }
    const fs::path& path() const {
        return path_;
    }
};

void execute(const std::vector<std::string>& command, const fs::path& capture = {}) {
#ifdef _WIN32
    windows_runtime::execute(command, capture);
#else
    std::vector<char*> argv;
    argv.reserve(command.size() + 1);
    for (const auto& item : command)
        argv.push_back(const_cast<char*>(item.c_str()));
    argv.push_back(nullptr);
    int destination = -1;
    if (!capture.empty()) {
        destination = ::open(capture.c_str(), O_WRONLY | O_CREAT | O_EXCL | O_CLOEXEC, 0600);
        if (destination < 0)
            throw std::system_error(errno, std::generic_category(), "Open a stage receipt");
    }
    const auto child = ::fork();
    if (child == 0) {
        if (destination >= 0 && destination != STDOUT_FILENO) {
            if (::dup2(destination, STDOUT_FILENO) < 0)
                ::_exit(126);
            ::close(destination);
        } else if (destination == STDOUT_FILENO && ::fcntl(STDOUT_FILENO, F_SETFD, 0) < 0) {
            ::_exit(126);
        }
        ::execv(argv.front(), argv.data());
        ::_exit(127);
    }
    const int fork_error = errno;
    if (destination >= 0)
        ::close(destination);
    if (child < 0)
        throw std::system_error(fork_error, std::generic_category(), "Create a stage process");
    int status = 0;
    pid_t waited;
    do {
        waited = ::waitpid(child, &status, 0);
    } while (waited < 0 && errno == EINTR);
    if (waited < 0)
        throw std::system_error(errno, std::generic_category(), "Wait for stage process");
    if (WIFEXITED(status) && WEXITSTATUS(status) == 0)
        return;
    const auto message = WIFSIGNALED(status)
                             ? " was terminated by signal " + std::to_string(WTERMSIG(status))
                             : " exited with status " + std::to_string(WEXITSTATUS(status));
    throw std::runtime_error(command.front() + message);
#endif
}

struct Receipt {
    std::string json;
    Tree fields;
};

Receipt parse_json(std::string source) {
    Receipt parsed;
    const auto first = source.find_first_not_of(" \r\n\t"),
               last = source.find_last_not_of(" \r\n\t");
    require(first != std::string::npos && source[first] == '{' && source[last] == '}',
            "Expected one JSON object from stage");
    parsed.json = source.substr(first, last - first + 1);
    std::istringstream stream(parsed.json);
    boost::property_tree::read_json(stream, parsed.fields);
    return parsed;
}

Receipt read_json(const fs::path& path) {
    std::ifstream stream(path, std::ios::binary);
    if (!stream)
        throw std::runtime_error("Cannot open stage receipt " + path.u8string());
    const std::string contents((std::istreambuf_iterator<char>(stream)), {});
    require(!stream.bad(), "Cannot read stage receipt");
    return parse_json(contents);
}

std::optional<std::string> search_tier(const Receipt& receipt, const fs::path& path) {
    const auto count = receipt.fields.count("search_mode");
    if (count == 0)
        return std::nullopt;
    const auto tier = receipt.fields.get<std::string>("search_mode", "");
    if (count != 1 || (tier != "Lite" && tier != "Medium" && tier != "High" && tier != "Max")) {
        throw std::runtime_error("Invalid archived search tier in " + path.u8string());
    }
    return tier;
}

std::vector<std::string> tabs(std::string_view row) {
    std::vector<std::string> parts;
    for (;;) {
        const auto split = row.find('\t');
        parts.emplace_back(row.substr(0, split));
        if (split == std::string_view::npos)
            return parts;
        row.remove_prefix(split + 1);
    }
}

Tree read_tsv(const fs::path& path) {
    std::ifstream stream(path);
    std::string head, row;
    if (!std::getline(stream, head) || !std::getline(stream, row))
        throw std::runtime_error("Cannot read " + path.u8string());
    if (!head.empty() && head.back() == '\r')
        head.pop_back();
    if (!row.empty() && row.back() == '\r')
        row.pop_back();
    const auto names = tabs(head), values = tabs(row);
    require(names.size() == values.size(), "TSV header and row lengths disagree");
    Tree result;
    for (std::size_t i = 0; i < names.size(); ++i) {
        require(!names[i].empty() && !result.get_child_optional(names[i]),
                "Invalid or duplicate TSV column");
        result.put(names[i], values[i]);
    }
    return result;
}

std::optional<std::int64_t> optional_count(const Tree& document, const char* key) {
    if (document.get<std::string>(key) == "null")
        return std::nullopt;
    return document.get<std::int64_t>(key);
}

Receipt make_policy(const Tree& projection, const Tree& evidence, const Tree* distance,
                    std::string_view tier) {
    rawsynteny::FrozenPolicyInput input;
    input.query_best_bp = optional_count(projection, "query_best_bp");
    input.target_best_bp = optional_count(projection, "target_best_bp");
    input.query_bp = evidence.get<std::int64_t>("query_bp");
    input.target_bp = evidence.get<std::int64_t>("target_bp");
    input.unsupported_rows = evidence.get<std::int64_t>("unsupported_rows");
    input.one_axis_rows = evidence.get<std::int64_t>("one_axis_rows");
    input.reciprocal_neighborhood_rows = evidence.get<std::int64_t>("reciprocal_neighborhood_rows");
    input.raw_matched_occurrences = projection.get<std::int64_t>("raw_matched_occurrences");
    input.selected_paired_bp = projection.get<std::int64_t>("selected_paired_bp");
    input.input_rows = projection.get<std::int64_t>("input_rows");
    input.mode = projection.get<std::string>("mode");
    input.tier = tier;
    if (distance) {
        rawsynteny::FrozenPolicyDistance sample;
        sample.supported_sites = distance->get<std::int64_t>("supported_sites");
        sample.supported_mismatches = distance->get<std::int64_t>("supported_mismatches");
        sample.all_sites = distance->get<std::int64_t>("all_sites");
        sample.all_mismatches = distance->get<std::int64_t>("all_mismatches");
        input.distance = sample;
    }
    return parse_json(rawsynteny::frozen_policy_json(input));
}

std::string quote(std::string_view text) {
    constexpr std::string_view hex = "0123456789abcdef";
    std::string result = "\"";
    for (unsigned char c : text) {
        if (c == '"' || c == '\\') {
            result += '\\';
            result += static_cast<char>(c);
        } else if (c < 32) {
            result += "\\u00";
            result += hex[c >> 4];
            result += hex[c & 15];
        } else {
            result += static_cast<char>(c);
        }
    }
    result += '"';
    return result;
}

struct Object {
    std::vector<std::pair<std::string, std::string>> fields;
    void raw(std::string key, std::string value) {
        fields.emplace_back(std::move(key), std::move(value));
    }
    void string(std::string key, std::string_view value) {
        raw(std::move(key), quote(value));
    }
    template <class Num> void number(std::string key, Num value) {
        std::ostringstream stream;
        stream << std::setprecision(17) << value;
        raw(std::move(key), stream.str());
    }
    std::string json() const {
        std::string result = "{";
        const char* separator = "\n";
        for (const auto& field : fields) {
            result += separator + quote(field.first) + ": " + field.second;
            separator = ",\n";
        }
        return result + "\n}";
    }
};

void record_search_tier(const fs::path& path, const fs::path& temporary, std::string_view tier,
                        const std::optional<Receipt>& existing) {
    std::string json = existing ? existing->json.substr(0, existing->json.size() - 1) : "{";
    if (existing && !existing->fields.empty())
        json += ',';
    std::ofstream stream;
    stream.exceptions(std::ios::badbit | std::ios::failbit);
    stream.open(temporary, std::ios::binary);
    stream << json << "\n\"search_mode\": " << quote(tier) << "\n}\n";
    stream.close();
    fs::rename(temporary, path);
}

std::string sha256(const fs::path& path) {
    std::ifstream stream(path, std::ios::binary);
    if (!stream)
        throw std::runtime_error("Cannot hash " + path.u8string());
#ifdef _WIN32
    windows_runtime::Sha256 context;
    context.start();
#else
    std::unique_ptr<EVP_MD_CTX, decltype(&EVP_MD_CTX_free)> context(EVP_MD_CTX_new(),
                                                                    EVP_MD_CTX_free);
    require(context && EVP_DigestInit_ex(context.get(), EVP_sha256(), nullptr) == 1,
            "Cannot initialize SHA-256");
#endif
    std::vector<char> buffer(1u << 20);
    while (stream.read(buffer.data(), static_cast<std::streamsize>(buffer.size())) ||
           stream.gcount()) {
#ifdef _WIN32
        context.update(buffer.data(), static_cast<size_t>(stream.gcount()));
#else
        require(EVP_DigestUpdate(context.get(), buffer.data(),
                                 static_cast<std::size_t>(stream.gcount())) == 1,
                "Cannot update SHA-256");
#endif
    }
    require(stream.eof() && !stream.bad(), "File read failed during SHA-256");
    std::array<unsigned char, 32> digest{};
#ifdef _WIN32
    context.finish(digest);
#else
    unsigned length = 0;
    require(EVP_DigestFinal_ex(context.get(), digest.data(), &length) == 1 &&
                length == digest.size(),
            "Cannot finalize SHA-256");
#endif
    std::ostringstream hex;
    for (auto byte : digest)
        hex << std::hex << std::setw(2) << std::setfill('0') << static_cast<unsigned>(byte);
    return hex.str();
}

double elapsed(Clock::time_point end, Clock::time_point start) {
    return std::chrono::duration<double>(end - start).count();
}

void publish(const fs::path& stage, const fs::path& output) {
#ifdef _WIN32
    if (!MoveFileExW(stage.c_str(), output.c_str(), 0))
        windows_runtime::fail("Publish output without replacement");
#elif defined(__APPLE__)
    if (::renamex_np(stage.c_str(), output.c_str(), RENAME_EXCL))
        throw std::system_error(errno, std::generic_category(),
                                "Publish output without replacement");
#else
    if (::syscall(SYS_renameat2, AT_FDCWD, stage.c_str(), AT_FDCWD, output.c_str(),
                  RENAME_NOREPLACE) != 0) {
        // Some mounted filesystems lack RENAME_NOREPLACE. Only the internal
        // worker may use plain rename inside a fresh private work directory.
        const int err = errno;
        const char* private_dir = std::getenv("LIA_PRIVATE_OUTPUT_DIR");
        if ((err == EINVAL || err == ENOSYS || err == EOPNOTSUPP) && private_dir &&
            fs::equivalent(output.parent_path(), fs::path(private_dir)) && !exists_entry(output)) {
            fs::rename(stage, output);
            return;
        }
        errno = err;
        throw std::system_error(errno, std::generic_category(),
                                "Publish output without replacement");
    }
#endif
}

void run(Options args) {
    auto requested = fs::absolute(args.output);
    while (requested.has_relative_path() && requested.filename().empty())
        requested = requested.parent_path();
    argument(!exists_entry(requested), "Output already exists");
    fs::create_directories(requested.parent_path());
    const auto output = fs::canonical(requested.parent_path()) / requested.filename();
    const auto query = fs::canonical(args.query), target = fs::canonical(args.target);
    const auto projector = fs::canonical(args.projector);
    const auto selector =
        fs::canonical(args.mode == "one-to-one" ? args.selector : args.directional);
    const bool align = !args.aligner.empty(), retain = !args.retention.empty();
    const auto recovery_path = retain ? args.retention : args.rescue;
    const bool recover = !recovery_path.empty(), regional = !args.coherence.empty();
    const auto recovery_exe = recover ? fs::canonical(recovery_path) : fs::path{},
               coherence_exe = regional ? fs::canonical(args.coherence) : fs::path{},
               upstream = align ? fs::canonical(args.aligner) : fs::path{};

    Scratch temporary(output.parent_path());
    const auto scratch = temporary.path(), stage = scratch / "stage", complete = stage / "complete";
    const auto fasta_index = scratch / "fasta-index";
    fs::create_directory(fasta_index);
#ifndef _WIN32
    fs::permissions(fasta_index, fs::perms::owner_all, fs::perm_options::replace);
#endif
    set_environment("LIA_PRIVATE_FASTA_INDEX", fasta_index);
    fs::create_directories(complete);
    const auto raw = align ? stage / "raw" : fs::canonical(args.alignments);
    const auto search_receipt = raw / "search.json";
    const auto thread_count = std::to_string(args.threads);
    double search_seconds = 0;
    if (align) {
        if (args.tier == "auto")
            args.tier = "High";
        const auto before = Clock::now();
        execute({upstream.u8string(), "--query", query.u8string(), "--target", target.u8string(),
                 "--output", raw.u8string(), "--threads", thread_count, "--search-mode",
                 args.tier});
        search_seconds = elapsed(Clock::now(), before);
    }
    if (align || args.mode == "one-to-one") {
        const auto receipt = fs::exists(search_receipt)
                                 ? std::optional<Receipt>(read_json(search_receipt))
                                 : std::nullopt;
        const auto recorded = receipt ? search_tier(*receipt, search_receipt) : std::nullopt;
        if (recorded) {
            args.tier = *recorded;
        } else if (align) {
            record_search_tier(search_receipt, scratch / "search.json", args.tier, receipt);
        }
    }
    const auto start = Clock::now();
    set_environment("LIA_NATIVE_UPSTREAM_TIER", args.tier);
    execute({projector.u8string(), args.mode, query.u8string(), target.u8string(), raw.u8string(),
             complete.u8string(), thread_count});
    const auto native_end = Clock::now();
    const auto native = read_json(complete / "projection.json");
    const auto evidence = read_tsv(complete / "raw-evidence.tsv");
    const auto has_distance = fs::is_regular_file(complete / "distance.tsv");
    const auto distance = has_distance ? read_tsv(complete / "distance.tsv") : Tree{};
    const auto policy =
        make_policy(native.fields, evidence, has_distance ? &distance : nullptr, args.tier);

    const auto retained = regional ? scratch / "retained" : stage / "primary";
    const auto selected_path = recover ? scratch / "selected" : retained;
    std::vector<std::string> command{selector.u8string(), complete.u8string(),
                                     selected_path.u8string()};
    if (args.mode == "one-to-one") {
        for (const auto& parameter : policy.fields.get_child("parameters"))
            command.push_back(parameter.second.get_value<std::string>());
    } else {
        for (const auto* key : {"max_gap_bp", "weak_floor_bp"})
            command.push_back(policy.fields.get<std::string>(key));
    }
    const auto selected_file = scratch / "selection-stage.json";
    execute(command, selected_file);
    const auto selected = read_json(selected_file);
    auto final_bp = selected.fields.get<std::int64_t>("retained_bp");
    const auto total = native.fields.get<std::int64_t>("selected_paired_bp");
    require(final_bp >= 0 && total >= final_bp &&
                selected.fields.get<std::int64_t>("removed_bp") == total - final_bp,
            "Selection does not partition the native projection");
    const auto selected_end = Clock::now();

    std::string recovery_json = "null", coherence_json = "null";
    if (recover) {
        command = {recovery_exe.u8string(),
                   (selected_path / "primary-edges.tsv").u8string(),
                   raw.u8string(),
                   query.u8string(),
                   target.u8string(),
                   retained.u8string(),
                   "100000",
                   "4",
                   std::to_string(std::min(args.threads, 8))};
        if (retain) {
            command.push_back(complete.u8string());
            command.push_back(args.supported_islands ? "1" : "0");
        }
        const auto receipt_file = scratch / "recovery-stage.json";
        execute(command, receipt_file);
        auto receipt = read_json(receipt_file);
        const auto paired = receipt.fields.get<std::int64_t>("paired_bp");
        require(receipt.fields.get<std::int64_t>("input_bp") == final_bp && paired >= final_bp &&
                    receipt.fields.get<std::int64_t>("restored_bp") == paired - final_bp,
                "Raw recovery totals disagree");
        final_bp = paired;
        recovery_json = std::move(receipt.json);
    }
    const auto recovery_end = Clock::now();
    if (regional) {
        const auto sizes =
            args.query_sizes.empty() ? complete / "query.sizes" : fs::canonical(args.query_sizes);
        const auto receipt_file = scratch / "coherence-stage.json";
        execute({coherence_exe.u8string(), retained.u8string(), sizes.u8string(),
                 (stage / "primary").u8string()},
                receipt_file);
        auto receipt = read_json(receipt_file);
        const auto kept = receipt.fields.get<std::int64_t>("retained_bp");
        require(kept >= 0 && kept <= final_bp &&
                    receipt.fields.get<std::int64_t>("removed_bp") == final_bp - kept,
                "Regional screening does not partition the retained projection");
        final_bp = kept;
        coherence_json = std::move(receipt.json);
        if (recover) {
            const auto evidence_dir = stage / "recovery-evidence";
            fs::create_directory(evidence_dir);
            for (const auto* name : {"recovered.tsv", "gap-recovered.tsv"}) {
                if (fs::exists(retained / name))
                    fs::rename(retained / name, evidence_dir / name);
            }
        }
    }
    const auto stop = Clock::now();
    Object timing;
    timing.number("native_projection_seconds", elapsed(native_end, start));
    timing.number("selection_and_write_seconds", elapsed(selected_end, native_end));
    timing.number("recovery_seconds", elapsed(recovery_end, selected_end));
    timing.number("regional_filter_seconds", elapsed(stop, recovery_end));
    timing.number("wall_seconds", elapsed(stop, start));
    Object report;
    report.string("profile", "raw-adaptive");
    report.string("raw", (align ? output / "raw" : raw).u8string());
    if (align)
        report.number("upstream_search_seconds", search_seconds);
    else
        report.raw("upstream_search_seconds", "null");
    report.string("query", query.u8string());
    report.string("target", target.u8string());
    report.number("threads", args.threads);
    report.raw("policy", policy.json);
    report.raw("metrics", selected.json);
    report.string("complete_native", "complete");
    report.number("complete_paired_bp", total);
    report.raw("recovery", std::move(recovery_json));
    report.raw("coherence", std::move(coherence_json));
    report.number("final_paired_bp", final_bp);
    report.raw("timing", timing.json());
    report.raw("supported_islands", args.supported_islands ? "true" : "false");
    Object executables;
    const auto executable = [&](const char* name, const fs::path& path) {
        const auto checksum = sha256(path);
        report.string(std::string(name) + "_sha256", checksum);
        Object entry;
        entry.string("path", path.u8string());
        entry.string("sha256", checksum);
        executables.raw(name, entry.json());
    };
    executable("native_projector", projector);
    executable("selector", selector);
    if (align)
        executable("upstream_aligner", upstream);
    if (recover)
        executable("rescue_engine", recovery_exe);
    if (regional)
        executable("coherence_filter", coherence_exe);
    report.raw("executables", executables.json());
    if (args.audit_hashes) {
        Object input;
        input.string("query_fasta", sha256(query));
        input.string("target_fasta", sha256(target));
        input.string("raw_pairs_manifest", sha256(raw / "pairs.tsv"));
        report.raw("input_sha256", input.json());
        std::vector<fs::path> files;
        for (const auto& entry : fs::recursive_directory_iterator(stage))
            if (entry.is_regular_file())
                files.push_back(entry.path());
        std::sort(files.begin(), files.end());
        Object artifacts;
        for (const auto& file : files)
            artifacts.string(file.lexically_relative(stage).generic_string(), sha256(file));
        report.raw("files_sha256", artifacts.json());
    }
    std::ofstream receipt;
    receipt.exceptions(std::ios::badbit | std::ios::failbit);
    receipt.open(stage / "selection.json", std::ios::binary);
    receipt << report.json() << '\n';
    receipt.close();
    fs::remove_all(fasta_index);
    publish(stage, output);
}

}  // namespace

int main(int argc, char** argv) try {
    if (argc == 2 && std::string_view(argv[1]) == "--version") {
        std::cout << "LIA1.0.0\n";
        return 0;
    }
    if (argc == 2 && (std::string_view(argv[1]) == "--help" || std::string_view(argv[1]) == "-h")) {
        std::cout << usage;
        return 0;
    }
    run(options(argc, argv));
    return 0;
} catch (const ArgumentError& error) {
    std::cerr << "lia-downstream: " << error.what() << '\n';
    return 2;
} catch (const std::exception& error) {
    std::cerr << "lia-downstream: " << error.what() << '\n';
    return 1;
}
