// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSIM_STABLEFACTOR_HPP
#define JOSIM_STABLEFACTOR_HPP

#include <suitesparse/klu.h>

#include <cstdint>
#include <vector>

namespace JoSIM::detail {

// KLU keeps a pivot on the diagonal unless it is 1000 times smaller than the
// largest entry of its column. Along a long chain of such pivots the entries
// can grow beyond any bound, and the solution is lost without an error.
// Factorize again with stricter pivoting where that has happened. The stricter
// threshold stays in place for later factorizations of the same matrix.
inline klu_l_numeric* factor_stable(std::vector<int64_t>& rp, std::vector<int64_t>& ci,
                                    std::vector<double>& nz, klu_l_symbolic* symbolic,
                                    klu_l_common& common) {
    constexpr double smallest = 1e-6;
    auto* numeric = klu_l_factor(rp.data(), ci.data(), nz.data(), symbolic, &common);
    while (numeric && common.tol < 1.0
           && klu_l_rgrowth(rp.data(), ci.data(), nz.data(), symbolic, numeric, &common)
           && !(common.rgrowth >= smallest)) {
        klu_l_free_numeric(&numeric, &common);
        common.tol = common.tol < 0.1 ? 0.1 : 1.0;
        numeric = klu_l_factor(rp.data(), ci.data(), nz.data(), symbolic, &common);
    }
    return numeric;
}

} // namespace JoSIM::detail

#endif // JOSIM_STABLEFACTOR_HPP
