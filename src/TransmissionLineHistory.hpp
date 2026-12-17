// SPDX-License-Identifier: MIT
#ifndef JOSIM_TRANSMISSION_LINE_HISTORY_HPP
#define JOSIM_TRANSMISSION_LINE_HISTORY_HPP

#include <array>
#include <cmath>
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

// Fractional-delay companion to stamp_phase_line. Integer delays keep the
// original path; this path is used only for non-integer multiples of the step.
template<class History, class PhaseAt, class CurrentAt>
std::array<double, 2> stamp_phase_line_fractional(History& line, int64_t sample, double delay,
                                                 double currentScale, PhaseAt phase, CurrentAt current) {
    if (sample > 0) {
        line.n2_1_ = line.n1_1_;
        line.n2_2_ = line.n1_2_;
        line.n1_1_ = phase(0, sample - 1);
        line.n1_2_ = phase(1, sample - 1);
    }
    const double h1 = (4.0 / 3.0) * line.n1_1_ - (1.0 / 3.0) * line.n2_1_;
    const double h2 = (4.0 / 3.0) * line.n1_2_ - (1.0 / 3.0) * line.n2_2_;
    if (!(delay > 0.0)) { return {h1, h2}; }
    const auto at = [](auto&& fetch, int64_t index) {
        return index >= 0 ? fetch(index) : 0.0;
    };
    const auto interpolate = [&](auto&& fetch, double position) {
        if (position < 0.0) { return 0.0; }
        const auto index = static_cast<int64_t>(std::floor(position));
        const double fraction = position - static_cast<double>(index);
        if (fraction == 0.0) { return fetch(index); }
        return (1.0 - fraction) * fetch(index) + fraction * fetch(index + 1);
    };
    if (delay < 1.0) {
        const double alpha = delay;
        const double beta = 1.0 - alpha;
        const double denominator = 1.0 - beta * beta;
        const auto p0m1 = at([&](int64_t s) { return phase(0, s); }, sample - 1);
        const auto p0m2 = at([&](int64_t s) { return phase(0, s); }, sample - 2);
        const auto p0m3 = at([&](int64_t s) { return phase(0, s); }, sample - 3);
        const auto p1m1 = at([&](int64_t s) { return phase(1, s); }, sample - 1);
        const auto p1m2 = at([&](int64_t s) { return phase(1, s); }, sample - 2);
        const auto p1m3 = at([&](int64_t s) { return phase(1, s); }, sample - 3);
        const auto i0m1 = at([&](int64_t s) { return current(0, s); }, sample - 1);
        const auto i1m1 = at([&](int64_t s) { return current(1, s); }, sample - 1);
        const auto previous0 = currentScale * i0m1 + p0m1 - (4.0 / 3.0) * p0m2 + (1.0 / 3.0) * p0m3;
        const auto previous1 = currentScale * i1m1 + p1m1 - (4.0 / 3.0) * p1m2 + (1.0 / 3.0) * p1m3;
        return {h1 + (alpha / denominator) * (previous1 + beta * previous0),
                h2 + (alpha / denominator) * (previous0 + beta * previous1)};
    }
    const double position = static_cast<double>(sample) - delay;
    if (position < 0.0) { return {h1, h2}; }
    const auto p0 = interpolate([&](int64_t s) { return phase(0, s); }, position);
    const auto p1 = interpolate([&](int64_t s) { return phase(1, s); }, position);
    const auto p0m1 = interpolate([&](int64_t s) { return phase(0, s); }, position - 1.0);
    const auto p0m2 = interpolate([&](int64_t s) { return phase(0, s); }, position - 2.0);
    const auto p1m1 = interpolate([&](int64_t s) { return phase(1, s); }, position - 1.0);
    const auto p1m2 = interpolate([&](int64_t s) { return phase(1, s); }, position - 2.0);
    const auto i0 = interpolate([&](int64_t s) { return current(0, s); }, position);
    const auto i1 = interpolate([&](int64_t s) { return current(1, s); }, position);
    line.nk_1_ = p0;
    line.nk_2_ = p1;
    if (position >= 1.0) { line.nk1_1_ = p0m1; line.nk1_2_ = p1m1; }
    if (position >= 2.0) { line.nk2_1_ = p0m2; line.nk2_2_ = p1m2; }
    return {currentScale * i1 + h1 + p1 - (4.0 / 3.0) * p1m1 + (1.0 / 3.0) * p1m2,
            currentScale * i0 + h2 + p0 - (4.0 / 3.0) * p0m1 + (1.0 / 3.0) * p0m2};
}

template<class History, class VoltageAt, class CurrentAt>
std::array<double, 2> stamp_voltage_line_fractional(History& line, int64_t sample, double delay,
                                                   double impedance, VoltageAt voltage, CurrentAt current) {
    if (!(delay > 0.0)) { return {0.0, 0.0}; }
    const auto interpolate = [&](auto&& fetch, double position) {
        if (position < 0.0) { return 0.0; }
        const auto index = static_cast<int64_t>(std::floor(position));
        const double fraction = position - static_cast<double>(index);
        if (fraction == 0.0) { return fetch(index); }
        return (1.0 - fraction) * fetch(index) + fraction * fetch(index + 1);
    };
    if (delay < 1.0) {
        const double alpha = delay;
        const double beta = 1.0 - alpha;
        const double denominator = 1.0 - beta * beta;
        const auto v0m1 = sample >= 1 ? voltage(0, sample - 1) : 0.0;
        const auto v1m1 = sample >= 1 ? voltage(1, sample - 1) : 0.0;
        const auto i0m1 = sample >= 1 ? current(0, sample - 1) : 0.0;
        const auto i1m1 = sample >= 1 ? current(1, sample - 1) : 0.0;
        const auto previous0 = impedance * i0m1 + v0m1;
        const auto previous1 = impedance * i1m1 + v1m1;
        return {(alpha / denominator) * (previous1 + beta * previous0),
                (alpha / denominator) * (previous0 + beta * previous1)};
    }
    const double position = static_cast<double>(sample) - delay;
    if (position < 0.0) { return {0.0, 0.0}; }
    const auto v0 = interpolate([&](int64_t s) { return voltage(0, s); }, position);
    const auto v1 = interpolate([&](int64_t s) { return voltage(1, s); }, position);
    const auto i0 = interpolate([&](int64_t s) { return current(0, s); }, position);
    const auto i1 = interpolate([&](int64_t s) { return current(1, s); }, position);
    line.nk_1_ = v0;
    line.nk_2_ = v1;
    return {impedance * i1 + v1, impedance * i0 + v0};
}

} // namespace JoSIM::detail

#endif
