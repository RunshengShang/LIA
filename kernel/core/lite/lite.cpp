#ifdef _WIN32
#include <fcntl.h>
#include <stdlib.h>
#endif
// LIA's nucleotide-only kernel for closely related assemblies.
#include "lite_chain.hpp"
#include "lite_reciprocal.hpp"
#include <iostream>
namespace lite {
struct Roster {
    vector<string> q, t;
};
Roster direction(const fs::path& query, const fs::path& target, const fs::path& stage,
                 unsigned threads, unsigned density) {
    Roster records;
    auto longest_file = std::max(fs::file_size(query), fs::file_size(target));
    unsigned sample = longest_file < 8192      ? 1
                      : longest_file < 1048576 ? std::min(8u, density)
                                               : density;
    Index idx(target, threads, sample - 1);
    for (auto& t : idx.targets)
        records.t.push_back(t.name);
    std::ofstream manifest(stage / "pairs.tsv");
    manifest.exceptions(std::ios::badbit | std::ios::failbit);
    manifest << "query\ttarget\toutput\n";
    size_t qi = 0;
    fasta(query, [&](const Record& q) {
        records.q.push_back(q.name);
        constexpr size_t span = 32768;
        size_t nt = (q.bases.size() + span - 1) / span;
        vector<vector<Row>> results(nt);
        parallel(nt, threads, [&](size_t k) {
            results[k] =
                tile(idx, q.bases, int(k * span), int(std::min((k + 1) * span, q.bases.size())));
        });
        vector<vector<const Row*>> grouped(idx.targets.size());
        for (auto& v : results)
            for (auto& r : v)
                grouped[r.rid].push_back(&r);
        ++qi;
        for (size_t j = 0; j < grouped.size(); ++j) {
            auto name = "q" + std::to_string(qi) + "_t" + std::to_string(j + 1) + ".general";
            std::ofstream f(stage / name, std::ios::binary);
            f.exceptions(std::ios::badbit | std::ios::failbit);
            const auto& t = idx.targets[j].name;
            for (auto r : grouped[j])
                f << r->score << '\t' << q.name << '\t' << r->a << '\t' << r->b
                  << (r->rev ? "\t-\t" : "\t+\t") << t << '\t' << r->c << '\t' << r->d << '\t'
                  << r->cigar << '\n';
            f.close();
            manifest << q.name << '\t' << t << '\t' << name << '\n';
        }
    });
    manifest.close();
    return records;
}
void run(const fs::path& query, const fs::path& target, const fs::path& dest, unsigned threads,
         unsigned density) {
    if (fs::exists(dest))
        throw std::runtime_error("Output already exists");
    if (!dest.parent_path().empty())
        fs::create_directories(dest.parent_path());
    fs::path stage = dest.string() + ".partial";
    if (!fs::create_directory(stage))
        throw std::runtime_error("Staging directory already exists");
    try {
        auto first = direction(query, target, stage, threads, density);
        auto scratch = stage / ".reciprocal";
        fs::create_directory(scratch);
        auto other = direction(target, query, scratch, threads, density);
        if (first.q != other.t || first.t != other.q)
            throw std::runtime_error("Input records changed between passes");
        auto file = [](size_t q, size_t t) {
            return "q" + std::to_string(q + 1) + "_t" + std::to_string(t + 1) + ".general";
        };
        parallel(first.q.size() * first.t.size(), std::min(threads, 4u), [&](size_t i) {
            size_t q = i / first.t.size(), t = i % first.t.size();
            join_pair(stage / file(q, t), scratch / file(t, q));
        });
        fs::remove_all(scratch);
        fs::rename(stage, dest);
    } catch (...) {
        std::error_code ignored;
        fs::remove_all(stage, ignored);
        throw;
    }
}
}  // namespace lite
int main(int argc, char** argv) {
    try {
        if (argc != 5 && argc != 6)
            throw std::runtime_error(
                "usage: lia-lite QUERY TARGET OUTPUT THREADS [SAMPLING_PERIOD]");
        int threads = std::stoi(argv[4]), period = argc == 6 ? std::stoi(argv[5]) : 16;
        if (threads < 1 || threads > 64 || period < 1 || period > 256 || (period & (period - 1)))
            throw std::runtime_error("Invalid Lite configuration");
        lite::run(argv[1], argv[2], argv[3], threads, period);
    } catch (const std::exception& e) {
        std::cerr << "LIA Lite: " << e.what() << '\n';
        return 1;
    }
}
