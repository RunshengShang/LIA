#pragma once

// MinGW GCC with winpthreads can run emutls_destroy before the C++
// thread_local destructors (MSYS2/MINGW-packages#2519). Only store a
// non-owning reference in emutls. LIA uses ordinary threads, so each
// worker gets a separate Windows FLS value and cleanup callback.
#if defined(__MINGW32__) && defined(__GNUC__) && !defined(__clang__)
#include <memory>
#include <new>
#ifndef NOMINMAX
#define NOMINMAX
#endif
#pragma push_macro("near")
#pragma push_macro("far")
#include <fibersapi.h>
#pragma pop_macro("far")
#pragma pop_macro("near")

namespace lia_threads {
template <class T> struct Slot {
    static void NTAPI destroy(void* value) noexcept {
        delete static_cast<T*>(value);
    }
    const DWORD index = FlsAlloc(destroy);
    Slot() {
        if (index == FLS_OUT_OF_INDEXES)
            throw std::bad_alloc();
    }
    Slot(const Slot&) = delete;
    ~Slot() {
        // Joined workers have already run destroy. This also releases
        // the calling thread's value when the process exits normally.
        FlsFree(index);
    }
};

// Each declaration has its own lambda type (even two strings in one
// scope). Only call this from the thread_local initializer below.
template <class Factory> auto& make_object(Factory make) {
    using T = decltype(make());
    static Slot<T> slot;
    std::unique_ptr<T> value(new T(make()));
    if (!FlsSetValue(slot.index, value.get()))
        throw std::bad_alloc();
    return *value.release();
}
}  // namespace lia_threads
#define LIA_THREAD_OBJECT(name, ...) \
    thread_local auto& name = ::lia_threads::make_object([] { return __VA_ARGS__; })
#else
#define LIA_THREAD_OBJECT(name, ...) thread_local auto name = __VA_ARGS__
#endif
