#pragma once
#ifdef __cplusplus
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <fcntl.h>
#include <cstdlib>

inline int setenv(const char* name, const char* value, int overwrite) {
    if (!overwrite && std::getenv(name))
        return 0;
    return _putenv_s(name, value);
}
#endif
