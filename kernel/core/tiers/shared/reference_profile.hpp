// Optional, workload-specific timing hints. Query and target identities and
// FASTA byte lengths must agree before a historical duration influences order.
class ReferenceProfile {
    const Record& ref;
    size_t ordinal, n;
    uint64_t* elapsed = nullptr;
    std::vector<uint64_t> previous;
    const char* dest = nullptr;
    static fs::path file(const char* dir, size_t i) {
        return fs::path(dir) / ("times-" + std::to_string(i) + ".tsv");
    }
    static bool header(std::istream& in, const Record& r, uint64_t& sum, uint64_t& longest) {
        std::string version, id;
        std::streamoff bytes;
        return bool(in >> version >> id >> bytes >> sum >> longest) &&
               version == "LIA1.0.0-times-1" && id == r.name && bytes == r.bytes;
    }

  public:
    static uint64_t reference_cost(const char* dir, size_t i, const Record& r, unsigned threads) {
        std::ifstream input(file(dir, i));
        uint64_t total = 0, longest = 0;
        if (!header(input, r, total, longest))
            return 0;
        return std::max(total / std::max(threads, 1u), longest);
    }
    ReferenceProfile(const Record& r, size_t i, const std::vector<PartnerRecord>& partners)
        : ref(r), ordinal(i), n(partners.size()) {
        if (const char* dir = std::getenv("LIA_HISTORY_IN")) {
            std::ifstream input(file(dir, i));
            uint64_t sum, longest;
            if (header(input, r, sum, longest)) {
                previous.resize(n);
                size_t index, assembly, record;
                std::streamoff bytes;
                std::string id;
                uint64_t micros;
                while (input >> index >> assembly >> record >> id >> bytes >> micros) {
                    if (index >= n)
                        continue;
                    const auto& p = partners[index];
                    if (p.assembly == assembly && p.ordinal == record && p.record.name == id &&
                        p.record.bytes == bytes)
                        previous[index] = micros;
                }
            }
        }
        dest = std::getenv("LIA_HISTORY_OUT");
        if (!dest)
            return;
        if (!n || n > SIZE_MAX / sizeof(uint64_t))
            throw std::length_error("Invalid profile size");
#ifdef _WIN32
        elapsed = new uint64_t[n]();
#else
        void* mem = mmap(nullptr, n * sizeof(uint64_t), PROT_READ | PROT_WRITE,
                         MAP_SHARED | MAP_ANONYMOUS, -1, 0);
        if (mem == MAP_FAILED)
            throw std::runtime_error("Cannot allocate timing profile");
        elapsed = static_cast<uint64_t*>(mem);
#endif
    }
    ReferenceProfile(const ReferenceProfile&) = delete;
    ~ReferenceProfile() {
#ifdef _WIN32
        delete[] elapsed;
#else
        if (elapsed)
            munmap(elapsed, n * sizeof(uint64_t));
#endif
    }
    bool rank(std::vector<size_t>& order) const {
        // If any input is new, use the current batch's observations. Historical
        // and live scores use different units and must not be mixed blindly.
        if (previous.empty() || std::find(previous.begin(), previous.end(), 0) != previous.end())
            return false;
        std::stable_sort(order.begin(), order.end(),
                         [&](size_t a, size_t b) { return previous[a] > previous[b]; });
        return true;
    }
    void observe(size_t i, std::chrono::steady_clock::duration dt) {
        if (elapsed)
            elapsed[i] = uint64_t(std::max<int64_t>(
                1, std::chrono::duration_cast<std::chrono::microseconds>(dt).count()));
    }
    void save(const std::vector<PartnerRecord>& partners) const {
        if (!dest)
            return;
        auto output = file(dest, ordinal);
        auto temporary = output;
        temporary += "." +
                     std::to_string(
#ifdef _WIN32
                         _getpid()
#else
                         getpid()
#endif
                             ) +
                     ".tmp";
        std::ofstream log(temporary);
        log.exceptions(std::ios::failbit | std::ios::badbit);
        uint64_t total = 0, longest = 0;
        for (size_t j = 0; j < n; ++j) {
            total += elapsed[j];
            longest = std::max(longest, elapsed[j]);
        }
        log << "LIA1.0.0-times-1\t" << ref.name << '\t' << ref.bytes << '\t' << total << '\t'
            << longest << '\n';
        for (size_t j = 0; j < n; ++j) {
            const auto& p = partners[j];
            log << j << '\t' << p.assembly << '\t' << p.ordinal << '\t' << p.record.name << '\t'
                << p.record.bytes << '\t' << elapsed[j] << '\n';
        }
        log.close();
        fs::rename(temporary, output);
    }
};
