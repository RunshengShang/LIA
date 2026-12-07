#pragma once

// Exact regional local-alignment C ABI (AVX2 with scalar fallback).
extern "C" int region_sw(const char* q, int m, const char* t, int n, int model, int* ends,
                         char* ops, int capacity);

// Diagnostic only: reports whether this build and CPU can use the SIMD path.
// The kernel still uses scalar DP whenever either input is shorter than eight.
extern "C" int standalone_region_avx2_available();
