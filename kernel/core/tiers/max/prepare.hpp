// Included within one_vs_all. Candidate options also support isolated ablations.
inline bool option(const char* key, bool fallback) {
    const char* value = std::getenv(key);
    if (!value)
        return fallback;
    if (std::string_view(value) == "0")
        return false;
    if (std::string_view(value) == "1")
        return true;
    throw std::invalid_argument(key);
}
inline Axis read_axis(const fs::path& path, const Record& r) {
#ifdef _WIN32
    return load_axis(path, r);
#else
    if (!option("LIA_MAPPED_READ", true))
        return load_axis(path, r);
    const long page = sysconf(_SC_PAGESIZE);
    auto base = r.offset / page * page;
    size_t lead = size_t(r.offset - base), n = size_t(r.bytes) + lead;
    int fd = open(path.c_str(), O_RDONLY | O_CLOEXEC);
    if (fd < 0)
        throw std::runtime_error("Cannot open FASTA: " + path.string());
    void* mem = mmap(nullptr, n, PROT_READ, MAP_PRIVATE, fd, base);
    close(fd);
    if (mem == MAP_FAILED)
        throw std::runtime_error("Cannot map FASTA: " + path.string());
    struct Release {
        void* p;
        size_t n;
        ~Release() {
            munmap(p, n);
        }
    } release{mem, n};
    const char* p = static_cast<const char*>(mem) + lead;
    const char* end = p + r.bytes;
    const char* e = static_cast<const char*>(memchr(p, '\n', end - p));
    if (!e)
        throw std::runtime_error("Empty FASTA record: " + r.name);
    if (end - p >= 3 && std::memcmp(p, "\xef\xbb\xbf", 3) == 0)
        p += 3;
    if (p >= e || *p++ != '>')
        throw std::runtime_error("FASTA changed: " + path.string());
    while (p < e && whitespace(*p))
        ++p;
    auto start = p;
    while (p < e && !whitespace(*p))
        ++p;
    if (std::string_view(start, p - start) != r.name)
        throw std::runtime_error("FASTA identifier changed");
    std::string dna;
    dna.reserve(r.bytes);
    p = e + 1;
    while (p < end) {
        e = static_cast<const char*>(memchr(p, '\n', end - p));
        if (!e)
            e = end;
        auto next = e == end ? end : e + 1;
        while (p < e && whitespace(*p))
            ++p;
        while (e > p && whitespace(e[-1]))
            --e;
        const auto* c = p;
#if defined(__SSE2__)
        for (; e - c >= 16; c += 16)
            if (_mm_movemask_epi8(_mm_loadu_si128(reinterpret_cast<const __m128i*>(c))))
                throw std::runtime_error("Native FASTA sequence must be ASCII");
#endif
        for (; c < e; ++c)
            if (static_cast<unsigned char>(*c) >= 128)
                throw std::runtime_error("Native FASTA sequence must be ASCII");
        dna.append(p, e - p);
        p = next;
    }
    return Axis(r.name, std::move(dna));
#endif
}
struct ScaffoldBank {
    chr::TargetWordDemand seed_demand;
    chr::QueryKeyFilter nt, aa;
    chr::ScaffoldGroupKeys nt_groups, aa_groups;
    std::vector<uint8_t> groups;
    std::vector<std::unique_ptr<Axis>> axes;
    bool filter = false, all = false;
    explicit ScaffoldBank(const std::vector<fs::path>& paths,
                          const std::vector<PartnerRecord>& records, bool fixed_query) {
        if (fixed_query || std::getenv("LIA_REFERENCE_SCAN"))
            return;

        ns_make_tables(1);
        seed_demand.train(
            records.size(), [&](size_t i) { return records[i].record.bytes; },
            [&](size_t i, auto add) {
                auto axis = read_axis(paths[records[i].assembly], records[i].record);
                axis.prepare_chromosome(true, false);
                axis.runs->words(axis.dna, 4, [&](int, uint32_t k) { add(k); });
                for (unsigned rev = 0; rev < 2; ++rev) {
                    chr::Translation frame(axis.dna, axis.dna,
                                           rev ? &*axis.reverse_runs : &*axis.runs, rev);
                    frame.sample([&](uint32_t h, int) { add(h); });
                }
            });
        bool preload = option("LIA_BOUNDED_PRELOAD", true);
        filter = !seed_demand.complete && option("LIA_SPARSE_TARGET", true);
        if (!preload && !filter)
            return;
        std::vector<size_t> sorted(records.size());
        std::iota(sorted.begin(), sorted.end(), size_t{0});
        std::stable_sort(sorted.begin(), sorted.end(), [&](size_t a, size_t b) {
            return records[a].record.bytes < records[b].record.bytes;
        });
        size_t total = 0, count = 0;
        for (auto i : sorted) {
            size_t bytes = records[i].record.bytes;
            if (bytes > 262144 || total + bytes > 16u * 1024 * 1024)
                break;
            total += bytes;
            ++count;
        }
        if (count < 8 || count * 4 < records.size()) {
            filter = false;
            if (!preload)
                return;
        }
        if (!count)
            return;
        if (filter) {
            nt.prepare();
            aa.prepare();
            ns_make_tables(1);
        }
        const bool partition = filter && count >= 32 && option("LIA_GROUP_STREAMS", true);
        if (partition) {
            nt_groups.prepare();
            aa_groups.prepare();
            groups.resize(records.size());
        }
        axes.resize(records.size());
        eligible.resize(records.size());
        all = count == records.size();
        for (size_t j = 0; j < count; ++j) {
            auto i = sorted[j];
            const auto& p = records[i];
            auto axis = std::make_unique<Axis>(read_axis(paths[p.assembly], p.record));
            if (filter) {
                unsigned group = j % chr::ScaffoldGroupKeys::count;
                if (partition)
                    groups[i] = uint8_t(group);
                axis->prepare_chromosome(true, false);
                axis->runs->words(axis->dna, 4, [&](int, uint32_t k) {
                    nt.add(k);
                    if (partition)
                        nt_groups.add(k, group);
                });
                for (int rev = 0; rev < 2; ++rev) {
                    chr::Translation q(axis->dna, axis->dna,
                                       rev ? &*axis->reverse_runs : &*axis->runs, rev);
                    q.sample([&](uint32_t h, int) {
                        aa.add(h);
                        if (partition)
                            aa_groups.add(h, group);
                    });
                }
                eligible[i] = true;
            }
            if (preload)
                axes[i] = std::move(axis);
        }
    }
    std::vector<bool> eligible;
};
inline void filtered_target(Axis& t, const ScaffoldBank& bank, unsigned threads) {
    lia_parallel::strands(threads, [&](bool rev) {
        auto& stream = chr::scaffold_streams[rev];
        const auto& dna = rev ? t.reverse : t.dna;
        const auto& runs = rev ? *t.reverse_runs : *t.runs;
        auto codons = chr::TargetCodons(dna, runs);
        auto nt_words = [&](auto emit) {
            runs.target_words(dna, [&](int y, uint32_t k) { emit(k, y); });
        };
        auto aa_words = [&](auto emit) {
            if (const auto& all = t.target_samples[rev]) {
                for (const auto& w : *all)
                    emit(w.hash, int(w.coordinate));
            } else
                codons.sample(emit);
        };
        // Small sparse hits fit in the bounded first pass. For large streams
        // count to the end before reserving full storage, as in the baseline.
        constexpr size_t prefix = 32768;
        auto count = [&](auto sample, const auto& filter, auto& out) {
            size_t n = 0;
            sample([&](uint32_t k, int y) {
                if (!filter.has(k))
                    return;
                if (n < prefix)
                    out.push_back({k, y});
                ++n;
            });
            return n;
        };
        size_t nt = count(nt_words, bank.nt, stream.nt);
        size_t aa = count(aa_words, bank.aa, stream.aa);
        if (nt + aa > (64u << 20) / sizeof(chr::FilteredTarget::Word)) {
            stream = chr::FilteredTarget{};
            return;
        }
        auto finish = [&](auto sample, const auto& filter, auto& out, size_t n) {
            if (n <= prefix)
                return;
            out.reserve(n);
            size_t seen = 0;
            sample([&](uint32_t k, int y) {
                if (filter.has(k) && seen++ >= prefix)
                    out.push_back({k, y});
            });
        };
        finish(nt_words, bank.nt, stream.nt, nt);
        finish(aa_words, bank.aa, stream.aa, aa);

        stream.dna = &dna;
        chr::partition_stream(stream, chr::group_streams[rev], bank.nt_groups, bank.aa_groups);
    });
}
