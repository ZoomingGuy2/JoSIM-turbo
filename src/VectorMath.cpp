// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#include "JoSIM/VectorMath.hpp"
#include <cmath>
#ifdef JOSIM_HAVE_VECTOR_SINE
#include <immintrin.h>

extern "C" __m256d _ZGVdN4v_sin(__m256d);
namespace {
__attribute__((target("avx2")))
void sine_four(const double* input,double* output) {
    _mm256_storeu_pd(output,_ZGVdN4v_sin(_mm256_loadu_pd(input)));
}
}
#endif
bool JoSIM::detail::vector_sine_available() {
#ifdef JOSIM_HAVE_VECTOR_SINE
    return __builtin_cpu_supports("avx2");
#else
    return false;
#endif
}
void JoSIM::detail::sine_batch(const double* input,double* output,size_t count,bool vectorize) {
    size_t i=0;
#ifdef JOSIM_HAVE_VECTOR_SINE
    if(vectorize && vector_sine_available()) {
        for(;i+4<=count;i+=4) {
            bool ordinary=true;
            for(size_t j=0;j<4;++j) { ordinary=ordinary && std::isfinite(input[i+j]) && std::abs(input[i+j])<1e6; }
            if(ordinary) { sine_four(input+i,output+i); }
            else { for(size_t j=0;j<4;++j) { output[i+j]=std::sin(input[i+j]); } }
        }
    }
#endif
    for(;i<count;++i) { output[i]=std::sin(input[i]); }
}
