// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSIM_VECTORMATH_HPP
#define JOSIM_VECTORMATH_HPP
#include <cstddef>
namespace JoSIM::detail {
bool vector_sine_available();
// Accurate system vector math, guarded by CPU/runtime availability. Tails and
// unsupported input ranges use std::sin; no global fast-math flags are required.
void sine_batch(const double* input,double* output,size_t count,bool vectorize);
}
#endif
