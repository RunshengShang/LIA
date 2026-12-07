#pragma once
#include <cstdio>
#include <filesystem>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <io.h>
#include <fcntl.h>
#else
#include <sys/resource.h>
#include <sys/mman.h>
#include <fcntl.h>
#include <unistd.h>
#endif

namespace projection {
inline int open_readonly(const std::filesystem::path& path) {
#ifdef _WIN32
    return _wopen(path.c_str(), _O_RDONLY | _O_BINARY | _O_NOINHERIT);
#else
    return ::open(path.c_str(), O_RDONLY);
#endif
}

inline auto read_at(int fd, char* data, unsigned size, int64_t offset) {
#ifdef _WIN32
    if (_lseeki64(fd, offset, SEEK_SET) < 0)
        return -1;
    return _read(fd, data, size);
#else
    return pread(fd, data, size, offset);
#endif
}

inline size_t descriptor_limit() {
#ifdef _WIN32
    return static_cast<size_t>(_getmaxstdio());
#else
    struct rlimit limit{};
    if (getrlimit(RLIMIT_NOFILE, &limit) != 0)
        throw std::runtime_error("Cannot read file descriptor limit");
    return limit.rlim_cur;
#endif
}
}  // namespace projection
