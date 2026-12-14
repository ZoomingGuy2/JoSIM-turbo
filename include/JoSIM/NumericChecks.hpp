// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSIM_NUMERICCHECKS_HPP
#define JOSIM_NUMERICCHECKS_HPP

#include <cstddef>
#include <limits>

namespace JoSIM::detail {
// Accepts finite numbers in [-limit, limit]. Infinities and NaNs fail even
// when the caller has no stricter magnitude limit.
bool bounded_values(const double* values, size_t count,
                    double limit = std::numeric_limits<double>::max());
}

#endif
