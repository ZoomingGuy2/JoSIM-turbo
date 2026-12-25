// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSIM_DOMAIN_PACKET_HPP
#define JOSIM_DOMAIN_PACKET_HPP

// A packet is four doubles that the domain engine calculates with at once: one register of an x86-64 processor with
// AVX2, or two registers of a 64-bit ARM processor. Everything in the engine that depends on the processor or on the
// compiler is in this file; the rest is written in terms of the functions below.

#include "CpuFeatures.hpp"

#if defined(_WIN32) && defined(__GNUC__) && !defined(__clang__)
// GCC does not align 32-byte variables on the stack of a Windows program (GCC bug 54412), so there is no engine here.
#elif (defined(__x86_64__) || defined(_M_X64)) && !defined(_M_ARM64EC)
#define JOSIM_DOMAIN_ENGINE 1
#define JOSIM_PACKET_AVX2 1
#elif defined(__aarch64__)
#define JOSIM_DOMAIN_ENGINE 1
#include <arm_neon.h>
#endif

#ifdef JOSIM_DOMAIN_ENGINE
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <new>
#ifdef _WIN32
#include <malloc.h>
#elif defined(__linux__)
#include <sys/mman.h>
#endif

// KERNEL: compiled for the processor features the engine asks for. INLINE: the same, and always inlined.
#if defined(_MSC_VER) && !defined(__clang__)
#define JOSIM_KERNEL
#define JOSIM_INLINE __forceinline
#define JOSIM_COLD __declspec(noinline)
#define JOSIM_UNLIKELY(x) (x)
#else
#ifdef JOSIM_PACKET_AVX2
#define JOSIM_KERNEL __attribute__((target("avx2,fma")))
#define JOSIM_INLINE __attribute__((target("avx2,fma"), always_inline)) inline
#else
#define JOSIM_KERNEL
#define JOSIM_INLINE __attribute__((always_inline)) inline
#endif
#define JOSIM_COLD __attribute__((noinline, cold))
#define JOSIM_UNLIKELY(x) __builtin_expect(x, 0)
#endif
// Windows passes packets in memory unless told otherwise.
#if defined(_WIN32) && defined(JOSIM_PACKET_AVX2)
#define JOSIM_PACKET_CALL __vectorcall
#else
#define JOSIM_PACKET_CALL
#endif

namespace JoSIM::domains {

#ifdef JOSIM_PACKET_AVX2
inline bool processor_suits() { return detail::cpu_has_avx2() && detail::cpu_has_fma(); }

using V = __m256d;
JOSIM_INLINE V load(const double* p) { return _mm256_load_pd(p); }
JOSIM_INLINE void store(double* p, V v) { _mm256_store_pd(p, v); }
JOSIM_INLINE V all(double x) { return _mm256_set1_pd(x); }
JOSIM_INLINE V zero() { return _mm256_setzero_pd(); }
JOSIM_INLINE V mla(V a, V b, V c) { return _mm256_fmadd_pd(a, b, c); }  // a * b + c, rounded once
JOSIM_INLINE V mls(V a, V b, V c) { return _mm256_fnmadd_pd(a, b, c); } // c - a * b, rounded once
JOSIM_INLINE V mul(V a, V b) { return _mm256_mul_pd(a, b); }
JOSIM_INLINE V plus(V a, V b) { return _mm256_add_pd(a, b); }
JOSIM_INLINE V minus(V a, V b) { return _mm256_sub_pd(a, b); }
JOSIM_INLINE V magnitude(V a) { return _mm256_andnot_pd(_mm256_set1_pd(-0.0), a); }
JOSIM_INLINE V larger(V a, V b) { return _mm256_max_pd(a, b); }         // a > b ? a : b
JOSIM_INLINE V smaller(V a, V b) { return _mm256_min_pd(a, b); }        // a < b ? a : b
// Masks: every bit of a lane is set, or none.
JOSIM_INLINE V above(V a, V b) { return _mm256_cmp_pd(a, b, _CMP_NLE_UQ); }     // !(a <= b), so also true for NaN
JOSIM_INLINE V differs(V a, V b) { return _mm256_cmp_pd(a, b, _CMP_NEQ_UQ); }   // !(a == b)
JOSIM_INLINE V not_below(V a, V b) { return _mm256_cmp_pd(a, b, _CMP_NLT_UQ); } // !(a < b)
JOSIM_INLINE V both(V a, V b) { return _mm256_and_pd(a, b); }
JOSIM_INLINE V either(V a, V b) { return _mm256_or_pd(a, b); }
JOSIM_INLINE bool any(V mask) { return !_mm256_testz_pd(mask, mask); }
JOSIM_INLINE int lanes_of(V mask) { return _mm256_movemask_pd(mask); }          // one bit per lane
// v with its sign flipped where the integer in the last bits of n is odd.
JOSIM_INLINE V flip_if_odd(V v, V n) { return _mm256_xor_pd(v, _mm256_castsi256_pd(_mm256_slli_epi64(_mm256_castpd_si256(n), 63))); }
// (a0 + a1) + (a2 + a3), the same for b, c and d.
JOSIM_INLINE V sums(V a, V b, V c, V d) {
    const V p = _mm256_hadd_pd(a, b), q = _mm256_hadd_pd(c, d);
    return plus(_mm256_permute2f128_pd(p, q, 0x20), _mm256_permute2f128_pd(p, q, 0x31));
}
JOSIM_INLINE V collect(const double* a, const double* b, const double* c, const double* d) {
    const __m128d lo = _mm_loadh_pd(_mm_load_sd(a), b), hi = _mm_loadh_pd(_mm_load_sd(c), d);
    return _mm256_insertf128_pd(_mm256_castpd128_pd256(lo), hi, 1);
}
JOSIM_INLINE void scatter(V v, double* a, double* b, double* c, double* d) {
    const __m128d lo = _mm256_castpd256_pd128(v), hi = _mm256_extractf128_pd(v, 1);
    _mm_storel_pd(a, lo);
    _mm_storeh_pd(b, lo);
    _mm_storel_pd(c, hi);
    _mm_storeh_pd(d, hi);
}

// While it lives, results too small for a normal number become zero, because numbers of that size are slow.
class FlushToZero {
    unsigned saved = _mm_getcsr();
  public:
    FlushToZero() { _mm_setcsr(saved | 0x8040); }
    ~FlushToZero() { _mm_setcsr(saved); }
    FlushToZero(const FlushToZero&) = delete;
    FlushToZero& operator=(const FlushToZero&) = delete;
};

#else // 64-bit ARM
inline bool processor_suits() { return true; }

struct V { float64x2_t lo, hi; };
JOSIM_INLINE V load(const double* p) { return {vld1q_f64(p), vld1q_f64(p + 2)}; }
JOSIM_INLINE void store(double* p, V v) { vst1q_f64(p, v.lo); vst1q_f64(p + 2, v.hi); }
JOSIM_INLINE V all(double x) { const float64x2_t v = vdupq_n_f64(x); return {v, v}; }
JOSIM_INLINE V zero() { return all(0); }
JOSIM_INLINE V mla(V a, V b, V c) { return {vfmaq_f64(c.lo, a.lo, b.lo), vfmaq_f64(c.hi, a.hi, b.hi)}; } // a * b + c, rounded once
JOSIM_INLINE V mls(V a, V b, V c) { return {vfmsq_f64(c.lo, a.lo, b.lo), vfmsq_f64(c.hi, a.hi, b.hi)}; } // c - a * b, rounded once
JOSIM_INLINE V mul(V a, V b) { return {vmulq_f64(a.lo, b.lo), vmulq_f64(a.hi, b.hi)}; }
JOSIM_INLINE V plus(V a, V b) { return {vaddq_f64(a.lo, b.lo), vaddq_f64(a.hi, b.hi)}; }
JOSIM_INLINE V minus(V a, V b) { return {vsubq_f64(a.lo, b.lo), vsubq_f64(a.hi, b.hi)}; }
JOSIM_INLINE V magnitude(V a) { return {vabsq_f64(a.lo), vabsq_f64(a.hi)}; }
JOSIM_INLINE V larger(V a, V b) { return {vbslq_f64(vcgtq_f64(a.lo, b.lo), a.lo, b.lo), vbslq_f64(vcgtq_f64(a.hi, b.hi), a.hi, b.hi)}; }  // a > b ? a : b
JOSIM_INLINE V smaller(V a, V b) { return {vbslq_f64(vcltq_f64(a.lo, b.lo), a.lo, b.lo), vbslq_f64(vcltq_f64(a.hi, b.hi), a.hi, b.hi)}; } // a < b ? a : b
// Masks: every bit of a lane is set, or none.
JOSIM_INLINE V as_packet(uint64x2_t lo, uint64x2_t hi) { return {vreinterpretq_f64_u64(lo), vreinterpretq_f64_u64(hi)}; }
JOSIM_INLINE uint64x2_t bits(float64x2_t x) { return vreinterpretq_u64_f64(x); }
JOSIM_INLINE uint64x2_t inverted(uint64x2_t x) { return vreinterpretq_u64_u32(vmvnq_u32(vreinterpretq_u32_u64(x))); }
JOSIM_INLINE V above(V a, V b) { return as_packet(inverted(vcleq_f64(a.lo, b.lo)), inverted(vcleq_f64(a.hi, b.hi))); }     // !(a <= b), so also true for NaN
JOSIM_INLINE V differs(V a, V b) { return as_packet(inverted(vceqq_f64(a.lo, b.lo)), inverted(vceqq_f64(a.hi, b.hi))); }   // !(a == b)
JOSIM_INLINE V not_below(V a, V b) { return as_packet(inverted(vcltq_f64(a.lo, b.lo)), inverted(vcltq_f64(a.hi, b.hi))); } // !(a < b)
JOSIM_INLINE V both(V a, V b) { return as_packet(vandq_u64(bits(a.lo), bits(b.lo)), vandq_u64(bits(a.hi), bits(b.hi))); }
JOSIM_INLINE V either(V a, V b) { return as_packet(vorrq_u64(bits(a.lo), bits(b.lo)), vorrq_u64(bits(a.hi), bits(b.hi))); }
JOSIM_INLINE bool any(V mask) { return vmaxvq_u32(vreinterpretq_u32_u64(vorrq_u64(bits(mask.lo), bits(mask.hi)))) != 0; }
JOSIM_INLINE int lanes_of(V mask) { // one bit per lane
    const uint64x2_t lo = vshrq_n_u64(bits(mask.lo), 63), hi = vshrq_n_u64(bits(mask.hi), 63);
    return static_cast<int>(vgetq_lane_u64(lo, 0) | vgetq_lane_u64(lo, 1) << 1 | vgetq_lane_u64(hi, 0) << 2 | vgetq_lane_u64(hi, 1) << 3);
}
// v with its sign flipped where the integer in the last bits of n is odd.
JOSIM_INLINE V flip_if_odd(V v, V n) { return as_packet(veorq_u64(bits(v.lo), vshlq_n_u64(bits(n.lo), 63)), veorq_u64(bits(v.hi), vshlq_n_u64(bits(n.hi), 63))); }
// (a0 + a1) + (a2 + a3), the same for b, c and d.
JOSIM_INLINE V sums(V a, V b, V c, V d) {
    return {vaddq_f64(vpaddq_f64(a.lo, b.lo), vpaddq_f64(a.hi, b.hi)), vaddq_f64(vpaddq_f64(c.lo, d.lo), vpaddq_f64(c.hi, d.hi))};
}
JOSIM_INLINE V collect(const double* a, const double* b, const double* c, const double* d) {
    return {vcombine_f64(vld1_f64(a), vld1_f64(b)), vcombine_f64(vld1_f64(c), vld1_f64(d))};
}
JOSIM_INLINE void scatter(V v, double* a, double* b, double* c, double* d) {
    vst1_f64(a, vget_low_f64(v.lo));
    vst1_f64(b, vget_high_f64(v.lo));
    vst1_f64(c, vget_low_f64(v.hi));
    vst1_f64(d, vget_high_f64(v.hi));
}

// While it lives, results too small for a normal number become zero, as in the version for x86-64.
class FlushToZero {
    static uint64_t control() {
#ifdef __clang__
        return __builtin_arm_rsr64("fpcr");
#else
        return __builtin_aarch64_get_fpcr();
#endif
    }
    static void control(uint64_t value) {
#ifdef __clang__
        __builtin_arm_wsr64("fpcr", value);
#else
        __builtin_aarch64_set_fpcr(static_cast<unsigned>(value));
#endif
    }
    uint64_t saved = control();
  public:
    FlushToZero() { control(saved | uint64_t(1) << 24); }
    ~FlushToZero() { control(saved); }
    FlushToZero(const FlushToZero&) = delete;
    FlushToZero& operator=(const FlushToZero&) = delete;
};
#endif

// ---- memory for packets: zeroed, on a cache line; large buffers on large pages where Linux offers them
#ifdef _WIN32
struct Free { void operator()(double* p) const { _aligned_free(p); } };
inline void* aligned_memory(size_t unit, size_t size) { return _aligned_malloc(size, unit); }
#else
struct Free { void operator()(double* p) const { std::free(p); } };
inline void* aligned_memory(size_t unit, size_t size) { void* p = nullptr; return posix_memalign(&p, unit, size) ? nullptr : p; } // older than aligned_alloc
#endif
using Buffer = std::unique_ptr<double[], Free>;
inline Buffer make_buffer(size_t count) {
    const size_t bytes = (count < 8 ? 8 : count) * sizeof(double);
#ifdef MADV_HUGEPAGE
    const bool large = bytes >= size_t(1) << 20;
#else
    constexpr bool large = false;
#endif
    const size_t unit = large ? size_t(1) << 21 : 64, size = (bytes + unit - 1) / unit * unit;
    auto* p = static_cast<double*>(aligned_memory(unit, size));
    if (!p) { throw std::bad_alloc(); }
#ifdef MADV_HUGEPAGE
    if (large) { madvise(p, size, MADV_HUGEPAGE); }
#endif
    std::memset(p, 0, size);
    return Buffer(p);
}

} // namespace JoSIM::domains
#endif // JOSIM_DOMAIN_ENGINE
#endif // JOSIM_DOMAIN_PACKET_HPP
