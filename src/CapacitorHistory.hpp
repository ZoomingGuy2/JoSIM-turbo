// SPDX-License-Identifier: MIT
#ifndef JOSIM_CAPACITORHISTORY_HPP
#define JOSIM_CAPACITORHISTORY_HPP

namespace JoSIM::detail {

// Advance the phase-mode BDF history in the same order in both runtimes.
template<class History>
double stamp_phase_capacitor(History& history, double phase) {
    const double rhs = (8.0 / 3.0) * phase - (22.0 / 9.0) * history.pn2_
                     + (8.0 / 9.0) * history.pn3_ - (1.0 / 9.0) * history.pn4_;
    history.pn7_ = history.pn6_;
    history.pn6_ = history.pn5_;
    history.pn5_ = history.pn4_;
    history.pn4_ = history.pn3_;
    history.pn3_ = history.pn2_;
    history.pn2_ = phase;
    history.pn1_ = phase;
    return rhs;
}

} // namespace JoSIM::detail

#endif
