#include <engine/region_kernel.hpp>
#include <engine/region16_kernel.hpp>

// Safe local rectangles use the exact sixteen-lane implementation. Its
// dispatcher retains the validated int32/scalar kernel for other inputs.
extern "C" int region_sw(const char* q, int m, const char* t, int n, int model, int* ends,
                         char* ops, int capacity) {
    return standalone_region16_sw(q, m, t, n, model, ends, ops, capacity);
}

extern "C" int standalone_region_avx2_available() {
#if defined(LIA_ENABLE_AVX2) && (defined(__x86_64__) || defined(__i386__))
    return __builtin_cpu_supports("avx2") ? 1 : 0;
#else
    return 0;
#endif
}