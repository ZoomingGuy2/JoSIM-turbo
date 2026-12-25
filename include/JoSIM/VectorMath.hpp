// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSIM_VECTORMATH_HPP
#define JOSIM_VECTORMATH_HPP
#include <cstddef>
#include <cstdint>
namespace JoSIM::detail {
bool vector_sine_available();
// Accurate system vector math, guarded by CPU/runtime availability. Tails and
// unsupported input ranges use std::sin; no global fast-math flags are required.
void sine_batch(const double* input,double* output,size_t count,bool vectorize);
// Box-Muller transform of raw 64-bit random numbers u1 u2 u1 u2 ... to normal
// deviates in the order in which the scalar code returns them. raw is aligned
// to 32 bytes and count is a multiple of 8. Requires normal_pairs_available().
bool normal_pairs_available();
void normal_pairs(const uint64_t* raw,double* output,size_t count);
}
#endif
