// Build from kernel/ with g++ -std=c++17 -O2 -Icore/search -pthread
// tests/thread_object.cpp -o check-tls (add -static on MinGW).
// Check lifetimes even when the allocator does not catch a stale free.
#include <engine/thread_object.hpp>
#include <atomic>
#include <cstdio>
#include <memory>
#include <string>
#include <thread>
#include <vector>

std::atomic<int> created{}, destroyed{}, owners_destroyed{}, errors{};
struct Mapping {
    ~Mapping() { ++owners_destroyed; }
};
struct Table {
    std::vector<int> v;
    std::thread::id owner;
    Table() : v(4096, -1), owner(std::this_thread::get_id()) { ++created; }
    Table(const Table&) = delete;
    ~Table() {
        if (owner != std::this_thread::get_id() || v.size() != 4096 || v[10] < 0)
            ++errors;
        ++destroyed;
    }
};
inline LIA_THREAD_OBJECT(query, std::string{});
inline LIA_THREAD_OBJECT(target, std::string{});
Table& scratch() {
    static LIA_THREAD_OBJECT(table, Table{});
    return table;
}
auto& mapping() {
    LIA_THREAD_OBJECT(ptr, std::unique_ptr<Mapping>{});
    return ptr;
}
int main() {
    constexpr int rounds = 64, n = 8;
    query = "parent";
    for (int wave = 0; wave < rounds; ++wave) {
        std::atomic<int> ready{};
        std::vector<std::thread> jobs;
        for (int i = 0; i < n; ++i)
            jobs.emplace_back([&, i] {
                auto& table = scratch();
                if (!query.empty() || !target.empty() || table.v[10] != -1 || mapping())
                    ++errors;
                mapping() = std::make_unique<Mapping>();
                table.v[10] = i;
                query = std::string(90, char('a' + i));
                target = std::string(80, char('A' + i));
                ++ready;
                while (ready != n)
                    std::this_thread::yield();
                if (!mapping() || scratch().v[10] != i || query != std::string(90, char('a' + i)) ||
                    target != std::string(80, char('A' + i)))
                    ++errors;
            });
        for (auto& job : jobs)
            job.join();
        if (query != "parent" || !target.empty() || destroyed != (wave + 1) * n ||
            owners_destroyed != (wave + 1) * n)
            ++errors;
    }
    std::printf("{\"created\":%d,\"destroyed\":%d,\"mappings_destroyed\":%d,\"errors\":%d}\n",
                int(created), int(destroyed), int(owners_destroyed), int(errors));
    return errors || created != n * rounds || destroyed != n * rounds;
}
