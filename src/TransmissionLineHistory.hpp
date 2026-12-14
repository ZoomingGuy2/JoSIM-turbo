// SPDX-License-Identifier: MIT
#ifndef JOSIM_TRANSMISSION_LINE_HISTORY_HPP
#define JOSIM_TRANSMISSION_LINE_HISTORY_HPP

#include <array>
#include <cstdint>

namespace JoSIM::detail {

// Both runtimes use the same phase-mode history and RHS arithmetic. The
// incoming wave depends only on already accepted samples at each port.
template<class History, class PhaseAt, class CurrentAt>
std::array<double, 2> stamp_phase_line(History& line, int64_t sample, int64_t delay,
                                      double currentScale, PhaseAt phase, CurrentAt current) {
    if (sample > 0) {
        line.n2_1_ = line.n1_1_;
        line.n2_2_ = line.n1_2_;
        line.n1_1_ = phase(0, sample - 1);
        line.n1_2_ = phase(1, sample - 1);
    }
    if (sample < delay) {
        return {(4.0 / 3.0) * line.n1_1_ - (1.0 / 3.0) * line.n2_1_,
                (4.0 / 3.0) * line.n1_2_ - (1.0 / 3.0) * line.n2_2_};
    }
    const auto delayed = sample - delay;
    line.nk_1_ = phase(0, delayed);
    line.nk_2_ = phase(1, delayed);
    std::array<double, 2> rhs{
        currentScale * current(1, delayed) + (4.0 / 3.0) * line.n1_1_
            - (1.0 / 3.0) * line.n2_1_ + line.nk_2_,
        currentScale * current(0, delayed) + (4.0 / 3.0) * line.n1_2_
            - (1.0 / 3.0) * line.n2_2_ + line.nk_1_};
    if (delayed >= 1) {
        line.nk1_1_ = phase(0, delayed - 1);
        line.nk1_2_ = phase(1, delayed - 1);
        rhs[0] -= (4.0 / 3.0) * line.nk1_2_;
        rhs[1] -= (4.0 / 3.0) * line.nk1_1_;
    }
    if (delayed >= 2) {
        line.nk2_1_ = phase(0, delayed - 2);
        line.nk2_2_ = phase(1, delayed - 2);
        rhs[0] += (1.0 / 3.0) * line.nk2_2_;
        rhs[1] += (1.0 / 3.0) * line.nk2_1_;
    }
    return rhs;
}

} // namespace JoSIM::detail

#endif
