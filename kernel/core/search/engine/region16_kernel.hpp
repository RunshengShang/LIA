#pragma once

// Exact local affine DP. Both existing scoring models retain their +2 match
// score and nonpositive mismatch/gap scores. Safe int16 rectangles use sixteen
// AVX2 lanes; other inputs delegate to the existing runtime-dispatched kernel.
extern "C" int standalone_region16_sw(const char* q, int m, const char* t, int n, int model,
                                      int* ends, char* ops, int capacity);
// Diagnostic only: true exactly when this build/CPU/dimension combination
// selects the new sixteen-lane implementation.
extern "C" int standalone_region16_eligible(int m, int n);
