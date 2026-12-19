// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#include "JoSIM/Simulation.hpp"
#include "JoSIM/Constants.hpp"
#include "JoSIM/Noise.hpp"
#include <cmath>

using namespace JoSIM;

void Simulation::prepare_compact(Matrix& matrix, bool thermal) {
    compactJunctions_.clear(); compactResistors_.clear();
    genericJunctions_.clear(); genericResistors_.clear();
    thermalJunctions_.clear();
    compactJunctions_.reserve(matrix.components.junctionIndices.size());
    compactResistors_.reserve(matrix.components.resistorIndices.size());
    genericJunctions_.reserve(matrix.components.junctionIndices.size());
    genericResistors_.reserve(matrix.components.resistorIndices.size());
    thermalJunctions_.reserve(matrix.components.junctionIndices.size());
    const auto ground = matrix.branchIndex;
    for (auto index : matrix.components.resistorIndices) {
        auto& d = std::get<Resistor>(matrix.components.devices[index]);
        if (options_.compactDevices && (!d.thermalNoise || thermal)) {
            compactResistors_.push_back({index, d.indexInfo.posIndex_.value_or(ground),
                d.indexInfo.negIndex_.value_or(ground), *d.indexInfo.currentIndex_, d.pn1_, d.pn2_, d.pn3_, d.pn4_,
                d.thermalNoise ? &*d.thermalNoise : nullptr});
        } else { genericResistors_.push_back(index); }
    }
    for (auto index : matrix.components.junctionIndices) {
        auto& d = std::get<JJ>(matrix.components.devices[index]);
        const auto& m = d.model_;
        if (!options_.compactDevices || (d.thermalNoise && !thermal) || d.icNoise || d.gateIndex_
            || m.tDep() || m.cpr_view().size() != 1) {
            genericJunctions_.push_back(index); continue;
        }
        ThermalJunction* noise=nullptr;
        if(d.thermalNoise) {
            // All eligible model parameters are fixed. Compute the identical
            // three local-equilibrium ASDs once, rather than repeating square
            // roots and walking the full model on every timestep.
            const auto amplitude=[&](double resistance) {
                return Noise::determine_spectral_amplitude(resistance,*d.temp_);
            };
            const double subgap=amplitude(m.r0());
            thermalJunctions_.push_back({&*d.thermalNoise,&d.thermalNoise->ampValuesRef()[0],
                d.spAmp_ ? &*d.spAmp_ : nullptr, subgap,
                m.rtype()==1 ? amplitude(d.gLarge_==0 ? INFINITY : 1.0/d.gLarge_) : subgap,
                amplitude(m.rn())});
            noise=&thermalJunctions_.back();
        }
        compactJunctions_.push_back({index, d.indexInfo.posIndex_.value_or(ground),
            d.indexInfo.negIndex_.value_or(ground), d.variableIndex_, *d.indexInfo.currentIndex_,
            m.rtype() == 1, m.ic(), m.cpr_view().front(), m.phiOff(), m.c(),
            d.lowerB_, d.upperB_, d.lowerB_ * ((1 / m.r0()) - d.gLarge_),
            -1 / d.subgap_impedance(), -1 / d.transient_impedance(), -1 / d.normal_impedance(),
            d.matrixInfo.nonZeros_.back(), d.pn1_, d.pn2_, d.pn3_, d.pn4_, d.phi0_,
            d.vn1_, d.vn2_, d.vn3_, d.vn4_, d.vn5_, d.vn6_, d.it_, 0.0,
            noise});
    }
    statistics_.compactJunctions = compactJunctions_.size();
    statistics_.compactResistors = compactResistors_.size();
}

void Simulation::handle_compact_resistors() {
    if (atyp_ == AnalysisType::Phase) {
        for (auto& d : compactResistors_) {
            d.pn1 = x_[d.positive] - x_[d.negative];
            b_[d.current] = (4.0 / 3.0) * d.pn1 - (1.0 / 3.0) * d.pn2;
            d.pn4 = d.pn3; d.pn3 = d.pn2; d.pn2 = d.pn1;
        }
    } else {
        for (auto& d : compactResistors_) { d.pn1 = x_[d.positive] - x_[d.negative]; }
    }
}

void Simulation::handle_compact_junctions(Matrix& matrix, int64_t i) {
    const bool phase = atyp_ == AnalysisType::Phase;
    const bool checkAdvance = (double)i / (double)simSize_ > 0.01;
    const double advanceScale = (1.0 / Constants::SIGMA) * ((2.0 * stepSize_) / 3.0);
    for (auto& d : compactJunctions_) {
        const double node = x_[d.positive] - x_[d.negative];
        d.pn1 = phase ? node : x_[d.variable];
        d.vn1 = phase ? x_[d.variable] : node;
        const double v0 = (5.0 / 2.0) * d.vn1 - 2.0 * d.vn2 + (1.0 / 2.0) * d.vn3;
        d.predicted = v0;
        d.phi0 = (4.0 / 3.0) * d.pn1 - (1.0 / 3.0) * d.pn2 + advanceScale * v0;
        if (checkAdvance && std::abs(d.phi0 - d.pn1) > 0.20 * Constants::TWO_PI) {
            needsTR_ = true; return;
        }
        b_[d.variable] = phase ? (4.0 / 3.0) * d.pn1 - (1.0 / 3.0) * d.pn2
            : Constants::SIGMA * (-(2.0 / stepSize_) * d.pn1 + (1.0 / (2.0 * stepSize_)) * d.pn2);
        d.pn4 = d.pn3; d.pn3 = d.pn2; d.pn2 = d.pn1;
        d.vn6 = d.vn5; d.vn5 = d.vn4; d.vn4 = d.vn3; d.vn3 = d.vn2;
        if (d.variableResistance) {
            double stamp;
            if (std::abs(v0) < d.lower) { stamp = d.subgap; d.it = 0.0; }
            else if (std::abs(v0) < d.upper) {
                stamp = d.transition;
                d.it = v0 < 0 ? -d.transitionCurrent : d.transitionCurrent;
            } else { stamp = d.normal; d.it = 0.0; }
            if (stamp != d.stamp) {
                // Region transitions are uncommon: update the authoritative
                // stamp/state only here, rather than touching the cold object
                // for every junction on every timestep.
                auto& cold = std::get<JJ>(matrix.components.devices[d.device]);
                cold.update_value(v0);
                d.stamp = cold.matrixInfo.nonZeros_.back();
                matrix.update_coefficient(d.device, cold.matrixInfo.nonZeros_.size() - 1, d.stamp);
                needsLU_ = true;
            }
        }
        const double supercurrent = d.critical * (d.harmonic * std::sin(d.phi0 - d.offset));
        b_[d.current] = d.stamp * (supercurrent - ((2.0 * d.capacitance) / stepSize_) * d.vn1
                                + (d.capacitance / (2.0 * stepSize_)) * d.vn2 + d.it);
        d.vn2 = d.vn1;
    }
}

void Simulation::sync_compact(Matrix& matrix) {
    for (const auto& d : compactResistors_) {
        auto& cold = std::get<Resistor>(matrix.components.devices[d.device]);
        cold.pn1_ = d.pn1; cold.pn2_ = d.pn2; cold.pn3_ = d.pn3; cold.pn4_ = d.pn4;
    }
    for (const auto& d : compactJunctions_) {
        auto& cold = std::get<JJ>(matrix.components.devices[d.device]);
        if (d.variableResistance) { cold.update_value(d.predicted); }
        cold.pn1_ = d.pn1; cold.pn2_ = d.pn2; cold.pn3_ = d.pn3; cold.pn4_ = d.pn4; cold.phi0_ = d.phi0;
        cold.vn1_ = d.vn1; cold.vn2_ = d.vn2; cold.vn3_ = d.vn3;
        cold.vn4_ = d.vn4; cold.vn5_ = d.vn5; cold.vn6_ = d.vn6; cold.it_ = d.it;
    }
}
