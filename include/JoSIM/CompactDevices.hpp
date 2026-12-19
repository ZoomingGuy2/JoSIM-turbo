// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSIM_COMPACTDEVICES_HPP
#define JOSIM_COMPACTDEVICES_HPP
#include <cstdint>
namespace JoSIM {
class Function;
struct ThermalJunction {
    Function* function;
    double* amplitude;
    double* publicAmplitude;
    double subgap, transition, normal;
};
// Only numeric indices, coefficients and histories used during timestepping.
// Names, parser objects, optional waveforms and general CPR models stay cold.
struct CompactResistor {
    int64_t device, positive, negative, current;
    double pn1, pn2, pn3, pn4;
    Function* thermal = nullptr;
};
struct CompactJunction {
    int64_t device, positive, negative, variable, current;
    bool variableResistance;
    double critical, harmonic, offset, capacitance;
    double lower, upper, transitionCurrent, subgap, transition, normal, stamp;
    double pn1, pn2, pn3, pn4, phi0;
    double vn1, vn2, vn3, vn4, vn5, vn6, it, predicted;
    ThermalJunction* thermal = nullptr;
};
}
#endif
