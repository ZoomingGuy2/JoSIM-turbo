// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#include "JoSIM/NumericChecks.hpp"

#include <algorithm>
#include <cmath>

#if (defined(__GNUC__) || defined(__clang__)) && (defined(__x86_64__) || defined(__i386__))
#include <immintrin.h>
#define JOSIM_X86_PACKED_CHECK 1
#endif

namespace {
bool bounded_scalar(const double* values, size_t count, double limit) {
    for(size_t i=0;i<count;++i) {
        if(!(std::abs(values[i])<=limit)) { return false; }
    }
    return true;
}

#ifdef JOSIM_X86_PACKED_CHECK
__attribute__((target("avx")))
bool bounded_avx(const double* values,size_t count,double limit) {
    const auto sign=_mm256_set1_pd(-0.0);
    const auto bound=_mm256_set1_pd(limit);
    // Unordered comparisons flag NaN as well as out-of-range magnitudes.
    const auto invalid=[&](const double* data) __attribute__((target("avx"))) {
        return _mm256_cmp_pd(_mm256_andnot_pd(sign,_mm256_loadu_pd(data)),bound,_CMP_NLE_UQ);
    };
    size_t i=0;
    for(;count-i>=16;i+=16) {
        const auto first=_mm256_or_pd(invalid(values+i),invalid(values+i+4));
        const auto second=_mm256_or_pd(invalid(values+i+8),invalid(values+i+12));
        if(_mm256_movemask_pd(_mm256_or_pd(first,second))) { return false; }
    }
    for(;count-i>=4;i+=4) {
        if(_mm256_movemask_pd(invalid(values+i))) { return false; }
    }
    return bounded_scalar(values+i,count-i,limit);
}
#endif
}

bool JoSIM::detail::bounded_values(const double* values,size_t count,double limit) {
    if(count==0) { return true; }
    limit = std::min(limit, std::numeric_limits<double>::max());
#ifdef JOSIM_X86_PACKED_CHECK
    if(__builtin_cpu_supports("avx")) { return bounded_avx(values,count,limit); }
#endif
    return bounded_scalar(values,count,limit);
}
