// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#include "JoSIM/VectorMath.hpp"
#include "CpuFeatures.hpp"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <limits>
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#define JOSIM_VECTOR_NORMALS __attribute__((target("avx2,fma")))
#elif defined(__aarch64__)
#define JOSIM_VECTOR_NORMALS
#include <arm_neon.h>
#endif
#ifdef JOSIM_HAVE_VECTOR_SINE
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
    return cpu_has_avx2();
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

#ifdef JOSIM_VECTOR_NORMALS
#define JOSIM_NORMALS JOSIM_VECTOR_NORMALS __attribute__((always_inline)) inline
namespace {
#ifdef __x86_64__
using V=__m256d;
constexpr size_t pairs=4;
JOSIM_NORMALS V all(double x) { return _mm256_set1_pd(x); }
JOSIM_NORMALS V mla(V a,V b,V c) { return _mm256_fmadd_pd(a,b,c); }  // a*b+c
JOSIM_NORMALS V mls(V a,V b,V c) { return _mm256_fnmadd_pd(a,b,c); } // c-a*b
JOSIM_NORMALS V mul(V a,V b) { return _mm256_mul_pd(a,b); }
JOSIM_NORMALS V over(V a,V b) { return _mm256_div_pd(a,b); }
JOSIM_NORMALS V plus(V a,V b) { return _mm256_add_pd(a,b); }
JOSIM_NORMALS V minus(V a,V b) { return _mm256_sub_pd(a,b); }
JOSIM_NORMALS V larger(V a,V b) { return _mm256_max_pd(a,b); }
JOSIM_NORMALS V root(V a) { return _mm256_sqrt_pd(a); }
JOSIM_NORMALS V nearest(V a) { return _mm256_round_pd(a,_MM_FROUND_TO_NEAREST_INT|_MM_FROUND_NO_EXC); }
// Raw numbers divided by 2^64 and rounded to nearest, but always below one: the same as in Rng.cpp.
JOSIM_NORMALS V unit(__m256i r) {
    const V hi=_mm256_castsi256_pd(_mm256_or_si256(_mm256_srli_epi64(r,32),_mm256_castpd_si256(all(0x1p84))));
    const V lo=_mm256_castsi256_pd(_mm256_blend_epi32(r,_mm256_castpd_si256(all(0x1p52)),0xAA));
    return _mm256_min_pd(mul(plus(minus(hi,all(0x1p84+0x1p52)),lo),all(0x1p-64)),all(0x1.fffffffffffffp-1));
}
// Four pairs in the order 0 2 1 3, and back.
JOSIM_NORMALS void fetch(const uint64_t* raw,V& u1,V& u2) {
    const __m256i a=_mm256_load_si256(reinterpret_cast<const __m256i*>(raw)),b=_mm256_load_si256(reinterpret_cast<const __m256i*>(raw+4));
    u1=unit(_mm256_unpacklo_epi64(a,b)); u2=unit(_mm256_unpackhi_epi64(a,b));
}
JOSIM_NORMALS void put(double* output,V c,V s) {
    const V lo=_mm256_unpacklo_pd(c,s),hi=_mm256_unpackhi_pd(c,s);
    _mm_storeu_pd(output,_mm256_castpd256_pd128(lo)); _mm_storeu_pd(output+2,_mm256_extractf128_pd(lo,1));
    _mm_storeu_pd(output+4,_mm256_castpd256_pd128(hi)); _mm_storeu_pd(output+6,_mm256_extractf128_pd(hi,1));
}
// x=2^k m with m in [sqrt(1/2),sqrt(2)), for normal positive numbers.
JOSIM_NORMALS void split(V x,V& m,V& k) {
    const __m256i bits=_mm256_castpd_si256(x),shifted=_mm256_sub_epi64(bits,_mm256_set1_epi64x(0x3fe6a09e667f3bcdLL));
    const __m256i exponent=_mm256_and_si256(shifted,_mm256_set1_epi64x(static_cast<long long>(0xfff0000000000000ULL)));
    m=_mm256_castsi256_pd(_mm256_sub_epi64(bits,exponent));
    const __m256i biased=_mm256_add_epi64(_mm256_srli_epi64(_mm256_add_epi64(exponent,_mm256_set1_epi64x(0x4000000000000000LL)),52),_mm256_castpd_si256(all(0x1p52)));
    k=minus(_mm256_castsi256_pd(biased),all(0x1p52+1024.0));
}
// Cosine and sine after n more quarter turns.
JOSIM_NORMALS void rotate(V n,V cs,V sn,V& cosine,V& sine) {
    const __m256i q=_mm256_castpd_si256(plus(n,all(0x1.8p52)));
    const V odd=_mm256_castsi256_pd(_mm256_slli_epi64(q,63)),flip=_mm256_castsi256_pd(_mm256_slli_epi64(_mm256_srli_epi64(q,1),63));
    sine=_mm256_xor_pd(_mm256_blendv_pd(sn,cs,odd),flip);
    cosine=_mm256_xor_pd(_mm256_blendv_pd(cs,sn,odd),_mm256_xor_pd(flip,odd));
}
#else
using V=float64x2_t;
constexpr size_t pairs=2;
JOSIM_NORMALS V all(double x) { return vdupq_n_f64(x); }
JOSIM_NORMALS V mla(V a,V b,V c) { return vfmaq_f64(c,a,b); } // a*b+c
JOSIM_NORMALS V mls(V a,V b,V c) { return vfmsq_f64(c,a,b); } // c-a*b
JOSIM_NORMALS V mul(V a,V b) { return vmulq_f64(a,b); }
JOSIM_NORMALS V over(V a,V b) { return vdivq_f64(a,b); }
JOSIM_NORMALS V plus(V a,V b) { return vaddq_f64(a,b); }
JOSIM_NORMALS V minus(V a,V b) { return vsubq_f64(a,b); }
JOSIM_NORMALS V larger(V a,V b) { return vmaxq_f64(a,b); }
JOSIM_NORMALS V root(V a) { return vsqrtq_f64(a); }
JOSIM_NORMALS V nearest(V a) { return vrndnq_f64(a); }
// Raw numbers divided by 2^64 and rounded to nearest, but always below one: the same as in Rng.cpp.
JOSIM_NORMALS V unit(uint64x2_t r) { return vminq_f64(vcvtq_n_f64_u64(r,64),all(0x1.fffffffffffffp-1)); }
JOSIM_NORMALS void fetch(const uint64_t* raw,V& u1,V& u2) { const uint64x2x2_t r=vld2q_u64(raw); u1=unit(r.val[0]); u2=unit(r.val[1]); }
JOSIM_NORMALS void put(double* output,V c,V s) { vst2q_f64(output,(float64x2x2_t{{c,s}})); }
// x=2^k m with m in [sqrt(1/2),sqrt(2)), for normal positive numbers.
JOSIM_NORMALS void split(V x,V& m,V& k) {
    const uint64x2_t bits=vreinterpretq_u64_f64(x),shifted=vsubq_u64(bits,vdupq_n_u64(0x3fe6a09e667f3bcdULL));
    const uint64x2_t exponent=vandq_u64(shifted,vdupq_n_u64(0xfff0000000000000ULL));
    m=vreinterpretq_f64_u64(vsubq_u64(bits,exponent)); k=vcvtq_f64_s64(vshrq_n_s64(vreinterpretq_s64_u64(exponent),52));
}
// Cosine and sine after n more quarter turns.
JOSIM_NORMALS void rotate(V n,V cs,V sn,V& cosine,V& sine) {
    const uint64x2_t q=vreinterpretq_u64_s64(vcvtq_s64_f64(n)),odd=vtstq_u64(q,vdupq_n_u64(1)),flip=vshlq_n_u64(vshrq_n_u64(q,1),63);
    const auto signs=[](V v,uint64x2_t s) { return vreinterpretq_f64_u64(veorq_u64(vreinterpretq_u64_f64(v),s)); };
    sine=signs(vbslq_f64(odd,cs,sn),flip);
    cosine=signs(vbslq_f64(odd,sn,cs),veorq_u64(flip,vshlq_n_u64(q,63)));
}
#endif
JOSIM_NORMALS V horner(V,V p) { return p; }
template<class... C> JOSIM_NORMALS V horner(V x,V p,double c,C... rest) { return horner(x,mla(p,x,all(c)),rest...); }
// The two functions below follow e_log.c, k_sin.c and k_cos.c of fdlibm and use their coefficients:
//   Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.
//   Developed at SunPro, a Sun Microsystems, Inc. business. Permission to use, copy, modify, and distribute this
//   software is freely granted, provided that this notice is preserved.
// Natural logarithm of normal positive numbers: x=2^k(1+f) with 1+f in
// [sqrt(1/2),sqrt(2)), and log(1+f) as a series in s=f/(2+f).
JOSIM_NORMALS V logarithm(V x) {
    V m,k; split(x,m,k);
    const V f=minus(m,all(1.0)),s=over(f,plus(f,all(2.0))),z=mul(s,s),w=mul(z,z);
    const V even=mul(w,horner(w,all(1.531383769920937332e-01),2.222219843214978396e-01,3.999999999940941908e-01));
    const V odd=mul(z,horner(w,all(1.479819860511658591e-01),1.818357216161805012e-01,2.857142874366239149e-01,6.666666666666735130e-01));
    const V half=mul(all(0.5),mul(f,f)),rest=plus(even,odd);
    const V tail=mla(s,plus(half,rest),mul(k,all(1.90821492927058770002e-10)));
    return mla(k,all(6.93147180369123816490e-01),minus(f,minus(half,tail)));
}
// Cosine and sine of 2 pi u for u in [0,1).
JOSIM_NORMALS void turn(V u,V& cosine,V& sine) {
    const V t=mul(u,all(4.0)),n=nearest(t);
    const V r=mul(minus(t,n),all(1.5707963267948966)),z=mul(r,r);
    const V sn=mla(mul(z,r),horner(z,all(1.58969099521155010221e-10),-2.50507602534068634195e-08,2.75573137070700676789e-06,
                                   -1.98412698298579493134e-04,8.33333333332248946124e-03,-1.66666666666666324348e-01),r);
    const V cs=plus(mls(all(0.5),z,all(1.0)),mul(mul(z,z),horner(z,all(-1.13596475577881948265e-11),2.08757232129817482790e-09,
                                   -2.75573143513906633035e-07,2.48015872894767294178e-05,-1.38888888888741095749e-03,4.16666666666666019037e-02)));
    rotate(n,cs,sn,cosine,sine);
}
JOSIM_VECTOR_NORMALS
void transform(const uint64_t* raw,double* output,size_t count) {
    for(size_t k=0;k<count;k+=2*pairs) {
        V u1,u2,c,s;
        fetch(raw+k,u1,u2);
        const V r=root(mul(all(-2.0),logarithm(larger(u1,all(std::numeric_limits<double>::min())))));
        turn(u2,c,s);
        put(output+k,mul(c,r),mul(s,r));
    }
}
}
bool JoSIM::detail::normal_pairs_available() {
#ifdef __x86_64__
    return cpu_has_avx2() && cpu_has_fma();
#else
    return true;
#endif
}
void JoSIM::detail::normal_pairs(const uint64_t* raw,double* output,size_t count) { transform(raw,output,count); }
#else
bool JoSIM::detail::normal_pairs_available() { return false; }
void JoSIM::detail::normal_pairs(const uint64_t*,double*,size_t) { std::abort(); }
#endif
