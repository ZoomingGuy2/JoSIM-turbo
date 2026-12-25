// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSIM_CPU_FEATURES_HPP
#define JOSIM_CPU_FEATURES_HPP

// The vector instructions of x86 processors, and the question at run time whether this processor has them: one
// program then runs on every x86-64 processor and still uses the faster instructions where there are any.

#if (defined(__x86_64__) || defined(__i386__) || defined(_M_X64)) && !defined(_M_ARM64EC)
#define JOSIM_X86 1
#include <immintrin.h>
#ifdef _WIN32
#include <intrin.h>
#endif
#if defined(_MSC_VER) && defined(__clang__) // leaves these out unless everything is compiled for such a processor
#include <smmintrin.h>
#include <avxintrin.h>
#include <avx2intrin.h>
#include <fmaintrin.h>
#include <xsaveintrin.h>
#endif
#endif

namespace JoSIM::detail {

struct CpuFeatures { bool avx = false, avx2 = false, fma = false; };

#if defined(JOSIM_X86) && defined(_WIN32)
// GCC and Clang have a builtin for this, but it needs a library that programs for Windows are often not linked with.
#if defined(__GNUC__) || defined(__clang__)
__attribute__((target("xsave")))
#endif
inline CpuFeatures ask_cpu() {
    CpuFeatures r;
    int info[4] = {0, 0, 0, 0};
    __cpuid(info, 0);
    const int leaves = info[0];
    __cpuid(info, 1);
    const bool fma = info[2] >> 12 & 1, saves = info[2] >> 27 & 1, avx = info[2] >> 28 & 1;
    if (!saves || !avx || (_xgetbv(0) & 6) != 6) { return r; } // Windows has to preserve the wide registers
    r.avx = true;
    r.fma = fma;
    if (leaves >= 7) { __cpuidex(info, 7, 0); r.avx2 = info[1] >> 5 & 1; }
    return r;
}
#elif defined(JOSIM_X86)
inline CpuFeatures ask_cpu() {
    CpuFeatures r;
    r.avx = __builtin_cpu_supports("avx") != 0;
    r.avx2 = __builtin_cpu_supports("avx2") != 0;
    r.fma = __builtin_cpu_supports("fma") != 0;
    return r;
}
#else
inline CpuFeatures ask_cpu() { return {}; }
#endif

inline const CpuFeatures& cpu_features() { static const CpuFeatures features = ask_cpu(); return features; }
inline bool cpu_has_avx() { return cpu_features().avx; }
inline bool cpu_has_avx2() { return cpu_features().avx2; }
inline bool cpu_has_fma() { return cpu_features().fma; }

} // namespace JoSIM::detail
#endif // JOSIM_CPU_FEATURES_HPP
