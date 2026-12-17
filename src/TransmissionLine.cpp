// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

#include "JoSIM/TransmissionLine.hpp"

#include "JoSIM/Constants.hpp"
#include "JoSIM/Errors.hpp"
#include "JoSIM/Misc.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring> // for memcmp
#include <functional>
#include <iostream>
#include <locale>
#include <string>

using namespace JoSIM;

/*
  Tlabel Vi+ Vi- Vo+ Vo- td=value z0=value

  V1 - Z I1 = Z I2n-k + V2n-k
  V2 - Z I2 = Z I1n-k + V1n-k

  k = td/h

  [ 0  0  0  0  1  0 ] [ V1+ ]   [              0 ]
  | 0  0  0  0 -1  0 | | V1- |   |              0 |
  | 0  0  0  0  0  1 | | V2+ | = |              0 |
  | 0  0  0  0  0 -1 | | V2- |   |              0 |
  | 1 -1  0  0 -Z  0 | |  I1 |   | ZI2n-k + V2n-k |
  [ 0  0  1 -1  0 -Z ] [  I2 ]   [ ZI1n-k + V1n-k ]

  (PHASE)
  phi1 - Z(2e/hbar)(2h/3)I1 = Z(2e/hbar)(2h/3)I2n-k + (4/3)phi1n-1 - (1/3)phi1n-2 +
                              phi2n-k - (4/3)phi2n-k-1 + (1/3)phi2n-k-2
  phi2 - Z(2e/hbar)(2h/3)I2 = Z(2e/hbar)(2h/3)I1n-k + (4/3)phi2n-1 - (1/3)phi2n-2 +
                              phi1n-k - (4/3)phi1n-k-1 + (1/3)phi1n-k-2

  [ 0  0  0  0                -1                  0 ] [ phio+ ]   [    0 ]
  | 0  0  0  0                 1                  0 | | phio- |   |    0 |
  | 0  0  0  0                 0                  1 | | phic+ | = |    0 |
  | 0  0  0  0                 0                 -1 | | phic- |   |    0 |
  | 1 -1  0  0 -Z(2e/hbar)(2h/3)                  0 | |  Ic   |   |  RHS1|
  [ 0  0  1 -1                 0  -Z(2e/hbar)(2h/3) ] [  Io   ]   [  RHS2]

  RHS1 = Z(2e/hbar)(2h/3)I2n-k + (4/3)phi1n-1 - (1/3)phi1n-2 +
         phi2n-k - (4/3)phi2n-k-1 + (1/3)phi2n-k-2
  RHS2 = Z(2e/hbar)(2h/3)I1n-k + (4/3)phi2n-1 - (1/3)phi2n-2 +
         phi1n-k - (4/3)phi1n-k-1 + (1/3)phi1n-k-2
*/

TransmissionLine::TransmissionLine(const std::pair<tokens_t, string_o>& s,
                                   const NodeConfig&                    ncon,
                                   const std::optional<NodeConfig>&     ncon2,
                                   const nodemap&                       nm,
                                   std::unordered_set<std::string>&     lm,
                                   nodeconnections&                     nc,
                                   const param_map&                     pm,
                                   const AnalysisType&                  at,
                                   const double&                        h,
                                   int64_t&                             bi,
                                   bool                                 accurateDelays) {
    at_ = at;
    // Check if the label has already been defined
    if (lm.count(s.first.at(0)) != 0) {
        Errors::invalid_component_errors(ComponentErrors::DUPLICATE_LABEL, s.first.at(0));
    }
    // Set the label
    netlistInfo.label_ = s.first.at(0);
    // Add the label to the known labels list
    lm.emplace(s.first.at(0));
    // Find the parts that contain the impedance and time delay
    for (auto i = 5; i < s.first.size(); ++i) {
        // Impedance
        if (::memcmp(s.first.at(i).c_str(), "Z0=", 3) == 0) {
            // If impedance keyword is specified but no value given
            if (s.first.at(i).length() < 4) {
                // Complain
                Errors::invalid_component_errors(ComponentErrors::INVALID_TX_DEFINED, Misc::vector_to_string(s.first));
            }
            // Set the value (Z0), this should be a value
            netlistInfo.value_ = parse_param(s.first.at(i).substr(3), pm, s.second);
        }
        // Time Delay
        if (::memcmp(s.first.at(i).c_str(), "TD=", 3) == 0) {
            // If impedance keyword is specified but no value given
            if (s.first.at(i).length() < 4) {
                // Complain
                Errors::invalid_component_errors(ComponentErrors::INVALID_TX_DEFINED, Misc::vector_to_string(s.first));
            }
            // Set the time delay (TD), this should be a value
            timeDelay_ = parse_param(s.first.at(i).substr(3), pm, s.second);
            delaySteps_ = timeDelay_ / h;
            timestepDelay_ = static_cast<int64_t>(std::round(delaySteps_));
            fractionalDelay_ = accurateDelays
                            && std::abs(delaySteps_ - static_cast<double>(timestepDelay_)) > 1e-9;
            subStepDelay_ = fractionalDelay_ && delaySteps_ > 0.0 && delaySteps_ < 1.0;
        }
    }
    // Set the node configuration type
    indexInfo.nodeConfig_   = ncon;
    // Set current index and increment it
    indexInfo.currentIndex_ = bi++;
    // Set second current index and increment it
    currentIndex2_          = bi++;
    // Set te node indices, using token 2 and 3
    set_node_indices(tokens_t(s.first.begin() + 1, s.first.begin() + 3), nm, nc);
    // Set the node configuration type for secondary nodes
    nodeConfig2_ = ncon2.value();
    // Set te node indices, using token 4 and 5
    set_secondary_node_indices(tokens_t(s.first.begin() + 3, s.first.begin() + 5), nm, nc);
    // Set the non zero, column index and row pointer vectors
    set_matrix_info();
    // Append the value to the non zero vector
    if (at == AnalysisType::Voltage) {
        // If voltage mode analysis then append -Z0
        matrixInfo.nonZeros_.emplace_back(-netlistInfo.value_);
    } else if (at == AnalysisType::Phase) {
        // If phase mdoe analysis then append -(2*h/3) * (Z0/σ)
        matrixInfo.nonZeros_.emplace_back(-(2.0 * h / 3.0) * (netlistInfo.value_ / Constants::SIGMA));
    }
    hDepPos_ = matrixInfo.nonZeros_.size() - 1;
    // Set the non zero, column index and row pointer vectors
    set_secondary_matrix_info();
    // Append the value to the non zero vector
    if (at == AnalysisType::Voltage) {
        // If voltage mode analysis then append -Z0
        matrixInfo.nonZeros_.emplace_back(-netlistInfo.value_);
    } else if (at == AnalysisType::Phase) {
        // If phase mdoe analysis then append -(2*h/3) * (Z0/σ)
        matrixInfo.nonZeros_.emplace_back(-(2.0 * h / 3.0) * (netlistInfo.value_ / Constants::SIGMA));
    }
    if (subStepDelay_) {
        // Linear interpolation across the previous and current samples couples
        // the two branch voltages. Eliminate that coupling by multiplying the
        // two branch rows with the inverse of [[1,-beta],[-beta,1]]. The
        // remaining effective impedance is symmetric, so block reduction and
        // the reciprocal line stamp remain usable.
        const double beta = 1.0 - delaySteps_;
        const double denominator = 1.0 - beta * beta;
        const double diagonalScale = (1.0 + beta * beta) / denominator;
        const double crossScale = (2.0 * beta) / denominator;
        const size_t row1Entries = static_cast<size_t>(matrixInfo.rowPointer_.at(0));
        const double current1 = matrixInfo.nonZeros_.at(hDepPos_);
        const double current2 = matrixInfo.nonZeros_.back();
        matrixInfo.nonZeros_.at(hDepPos_) = current1 * diagonalScale;
        matrixInfo.nonZeros_.back() = current2 * diagonalScale;
        const std::array<double, 1> row1Values{current1 * crossScale};
        const std::array<int64_t, 1> row1Columns{currentIndex2_};
        const std::array<double, 1> row2Values{current2 * crossScale};
        const std::array<int64_t, 1> row2Columns{indexInfo.currentIndex_.value()};
        matrixInfo.nonZeros_.insert(matrixInfo.nonZeros_.begin() + row1Entries, row1Values.begin(), row1Values.end());
        matrixInfo.columnIndex_.insert(matrixInfo.columnIndex_.begin() + row1Entries, row1Columns.begin(), row1Columns.end());
        matrixInfo.rowPointer_[0] += 1;
        matrixInfo.nonZeros_.insert(matrixInfo.nonZeros_.end(), row2Values.begin(), row2Values.end());
        matrixInfo.columnIndex_.insert(matrixInfo.columnIndex_.end(), row2Columns.begin(), row2Columns.end());
        matrixInfo.rowPointer_[1] += 1;
    }
}

void TransmissionLine::set_secondary_node_indices(const tokens_t& t, const nodemap& nm, nodeconnections& nc) {
    nodes.insert(nodes.end(), t.begin(), t.end());
    // Transmission lines have 4 nodes, this sets the 2nd pair of the 4
    switch (nodeConfig2_) {
        case NodeConfig::POSGND:
            posIndex2_ = nm.at(t.at(0));
            nc.at(nm.at(t.at(0))).emplace_back(std::make_pair(1, currentIndex2_));
            break;
        case NodeConfig::GNDNEG:
            negIndex2_ = nm.at(t.at(1));
            nc.at(nm.at(t.at(1))).emplace_back(std::make_pair(-1, currentIndex2_));
            break;
        case NodeConfig::POSNEG:
            posIndex2_ = nm.at(t.at(0));
            negIndex2_ = nm.at(t.at(1));
            if (posIndex2_.value() != negIndex2_.value()) {
                nc.at(nm.at(t.at(0))).emplace_back(std::make_pair(1, currentIndex2_));
                nc.at(nm.at(t.at(1))).emplace_back(std::make_pair(-1, currentIndex2_));
            }
            break;
        case NodeConfig::GND: break;
    }
}

void TransmissionLine::set_secondary_matrix_info() {
    // Tranmission lines have two current branches, this sets the second branch
    switch (nodeConfig2_) {
        case NodeConfig::POSGND:
            matrixInfo.nonZeros_.emplace_back(1);
            matrixInfo.columnIndex_.emplace_back(posIndex2_.value());
            matrixInfo.rowPointer_.emplace_back(2);
            break;
        case NodeConfig::GNDNEG:
            matrixInfo.nonZeros_.emplace_back(-1);
            matrixInfo.columnIndex_.emplace_back(negIndex2_.value());
            matrixInfo.rowPointer_.emplace_back(2);
            break;
        case NodeConfig::POSNEG:
            if (posIndex2_.value() != negIndex2_.value()) {
                matrixInfo.nonZeros_.emplace_back(1);
                matrixInfo.nonZeros_.emplace_back(-1);
                matrixInfo.columnIndex_.emplace_back(posIndex2_.value());
                matrixInfo.columnIndex_.emplace_back(negIndex2_.value());
                matrixInfo.rowPointer_.emplace_back(3);
            } else {
                matrixInfo.rowPointer_.emplace_back(1);
            }
            break;
        case NodeConfig::GND: matrixInfo.rowPointer_.emplace_back(1); break;
    }
    matrixInfo.columnIndex_.emplace_back(currentIndex2_);
}

// Update timestep based on a scalar factor i.e 0.5 for half the timestep
void TransmissionLine::update_timestep(const double& factor) {
    if (at_ == AnalysisType::Phase) {
        const auto current1 = indexInfo.currentIndex_.value();
        const auto current2 = currentIndex2_;
        for (size_t i = 0; i < matrixInfo.nonZeros_.size(); ++i) {
            if (matrixInfo.columnIndex_[i] == current1 || matrixInfo.columnIndex_[i] == current2) {
                matrixInfo.nonZeros_[i] *= factor;
            }
        }
    }
}
