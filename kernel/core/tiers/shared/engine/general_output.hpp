// Included inside lia_compact after the streaming zstd encoder.
enum class GeneralMode { off, plain, gzip, zstd, xz };
inline GeneralMode general_mode = GeneralMode::off;
inline int compression_level = 0;
inline bool short_general_names = false;
inline bool paf_rows = false;
inline std::string general_suffix() {
    if (paf_rows)
        return general_mode == GeneralMode::gzip ? ".paf.gz" : ".paf";
    if (short_general_names && general_mode == GeneralMode::plain)
        return ".short.general";
    if (short_general_names && general_mode == GeneralMode::gzip)
        return ".short.general.gz";
    if (general_mode == GeneralMode::plain)
        return ".general";
    if (general_mode == GeneralMode::gzip)
        return ".general.gz";
    if (general_mode == GeneralMode::zstd)
        return ".general.zst";
    if (general_mode == GeneralMode::xz)
        return ".general.xz";
    return enabled ? ".liaz" : ".json";
}
inline thread_local std::string_view q_bases, t_bases, reverse_target;
inline void decimal(std::string& text, int64_t n) {
    char buf[32];
    auto end = std::to_chars(buf, buf + sizeof(buf), n).ptr;
    text.append(buf, end);
}
class XzOutput {
    lzma_stream stream = LZMA_STREAM_INIT;
    std::array<uint8_t, 65536> output;
    std::ofstream& file;

  public:
    XzOutput(std::ofstream& dest, unsigned level) : file(dest) {
        if (lzma_easy_encoder(&stream, level, LZMA_CHECK_CRC64) != LZMA_OK) {
            lzma_end(&stream);
            throw std::runtime_error("Initializing xz output failed");
        }
    }
    XzOutput(const XzOutput&) = delete;
    void write(std::string_view data, lzma_action action) {
        stream.next_in = reinterpret_cast<const uint8_t*>(data.data());
        stream.avail_in = data.size();
        do {
            stream.next_out = output.data();
            stream.avail_out = output.size();
            auto result = lzma_code(&stream, action);
            if (result != LZMA_OK && result != LZMA_STREAM_END)
                throw std::runtime_error("Writing xz output failed");
            file.write(reinterpret_cast<const char*>(output.data()),
                       output.size() - stream.avail_out);
            if (result == LZMA_STREAM_END)
                return;
        } while (stream.avail_in || action == LZMA_FINISH);
    }
    ~XzOutput() {
        lzma_end(&stream);
    }
};
class GeneralSink {
    std::ofstream& file;
    gzFile gzip = nullptr;
    std::unique_ptr<Encoder> zstd;
    std::unique_ptr<XzOutput> xz;
    std::string buffer, forward;
    void flush() {
        if (gzip) {
            for (size_t i = 0; i < buffer.size();) {
                size_t n = std::min(buffer.size() - i, size_t(1 << 20));
                if (gzwrite(gzip, buffer.data() + i, unsigned(n)) != int(n))
                    throw std::runtime_error("Writing general.gz failed");
                i += n;
            }
        } else if (zstd)
            zstd->bytes(buffer);
        else if (xz)
            xz->write(buffer, LZMA_RUN);
        else
            file.write(buffer.data(), buffer.size());
        buffer.clear();
    }
    static const std::array<int16_t, 256 * 256>& scores() {
        static const auto table = []() {
            std::array<int16_t, 256 * 256> a;
            a.fill(-100);
            for (size_t i = 0; i < 256; ++i)
                a['X' * 256 + i] = a[i * 256 + 'X'] = -1000;
            constexpr int h[4][4] = {{91, -114, -31, -123},
                                     {-114, 100, -125, -31},
                                     {-31, -125, 100, -114},
                                     {-123, -31, -114, 91}};
            const std::string b = "ACGT";
            for (size_t i = 0; i < 4; ++i)
                for (size_t j = 0; j < 4; ++j)
                    a[unsigned(b[i]) * 256 + unsigned(b[j])] = h[i][j];
            return a;
        }();
        return table;
    }

  public:
    static const auto& paf_scores() {
        return scores();
    }
    bool background(unsigned workers) {
        return zstd && zstd->background(workers);
    }
    void finish_background() {
        flush();
        zstd->finish();
    }
    explicit GeneralSink(std::ofstream& f, const std::filesystem::path& path) : file(f) {
        if (general_mode == GeneralMode::gzip) {
            const std::string mode =
                "wb" + std::to_string(compression_level ? compression_level : 6);
#ifdef _WIN32
            gzip = gzopen_w(path.c_str(), mode.c_str());
#else
            gzip = gzopen(path.c_str(), mode.c_str());
#endif
            if (!gzip)
                throw std::runtime_error("Opening general.gz failed");
            if (gzbuffer(gzip, 128 * 1024) != 0) {
                gzclose(gzip);
                gzip = nullptr;
                throw std::bad_alloc();
            }
        } else if (general_mode == GeneralMode::zstd)
            zstd =
                std::make_unique<Encoder>(file, false, compression_level ? compression_level : 3);
        else if (general_mode == GeneralMode::xz)
            xz = std::make_unique<XzOutput>(file, compression_level ? compression_level : 5);
        buffer.reserve(1 << 17);
    }
    static void format_row(std::string& buffer, std::string& forward, int64_t qs, int64_t qe,
                           int64_t ts, int64_t te, bool rev, std::string_view cigar) {
        if (qs < 0 || qs > qe || qe > int64_t(q_bases.size()) || ts < 0 || ts > te ||
            te > int64_t(t_bases.size()))
            throw std::runtime_error("General alignment has invalid coordinates");
        auto t = rev ? reverse_target : t_bases;
        if (paf_rows) {
            lia_paf::row(buffer, forward, q_bases, t, query_name, target_name, qs, qe, ts, te, rev,
                         cigar, scores());
            return;
        }
        int64_t q = qs, y = rev ? int64_t(t.size()) - te : ts,
                ye = rev ? int64_t(t.size()) - ts : te, score = 0;
        const auto& table = scores();
        forward.clear();
        char prev = 0;
        int64_t span = 0;
        auto emit = [&]() {
            if (!span)
                return;
            size_t start = forward.size();
            decimal(forward, span);
            forward.push_back(prev);
            if (rev)
                std::reverse(forward.begin() + start, forward.end());
            if (prev != 'm')
                score -= 400 + 30 * span;
        };
        for (size_t i = 0; i < cigar.size();) {
            uint64_t un = 0;
            auto res = std::from_chars(cigar.data() + i, cigar.data() + cigar.size(), un);
            if (res.ec != std::errc{} || !un || un > INT32_MAX ||
                res.ptr == cigar.data() + cigar.size())
                throw std::runtime_error("Invalid general CIGAR count");
            i = res.ptr - cigar.data() + 1;
            char op = *res.ptr;
            int n = int(un);
            if (op == '=' || op == 'X' || op == 'M')
                op = 'm';
            else if (op == 'D')
                op = 'd';
            else if (op == 'I')
                op = 'i';
            else
                throw std::runtime_error("Invalid general CIGAR operation");
            if (op != 'd' && q + n > qe)
                throw std::runtime_error("CIGAR exceeds query");
            if (op != 'i' && y + n > ye)
                throw std::runtime_error("CIGAR exceeds target");
            if (op == 'm') {
                const char* a = q_bases.data() + q;
                const char* b = t.data() + y;
                int64_t sum = 0;
                for (int k = 0; k < n; ++k)
                    sum += table[unsigned(uint8_t(a[k])) * 256 + uint8_t(b[k])];
                score += sum;
            }
            if (op != prev) {
                emit();
                span = 0;
                prev = op;
            }
            span += n;
            if (op != 'd')
                q += n;
            if (op != 'i')
                y += n;
        }
        emit();
        if (q != qe || y != ye)
            throw std::runtime_error("General CIGAR and coordinates disagree");
        if (rev)
            std::reverse(forward.begin(), forward.end());
        decimal(buffer, score);
        buffer += '\t';
        buffer += query_name;
        buffer += '\t';
        decimal(buffer, qs);
        buffer += '\t';
        decimal(buffer, qe);
        buffer += (rev ? "\t-\t" : "\t+\t");
        buffer += target_name;
        buffer += '\t';
        decimal(buffer, ts);
        buffer += '\t';
        decimal(buffer, te);
        buffer += '\t';
        buffer += forward;
        buffer += '\n';
    }
    void row(int64_t qs, int64_t qe, int64_t ts, int64_t te, bool rev, std::string_view cigar) {
        format_row(buffer, forward, qs, qe, ts, te, rev, cigar);
        if (buffer.size() >= (1 << 17))
            flush();
    }
    void append_formatted(std::string_view block) {
        buffer.append(block);
        if (buffer.size() >= (1 << 17))
            flush();
    }
    void close() {
        flush();
        if (gzip) {
            auto g = gzip;
            gzip = nullptr;
            if (gzclose(g) != Z_OK)
                throw std::runtime_error("Closing general.gz failed");
        }
        if (zstd)
            zstd->finish();
        if (xz)
            xz->write({}, LZMA_FINISH);
    }
    ~GeneralSink() {
        if (gzip)
            gzclose(gzip);
    }
};
inline thread_local GeneralSink* direct = nullptr;
