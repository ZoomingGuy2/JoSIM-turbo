// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

#include "CapacitorHistory.hpp"
#include "OutputSamples.hpp"
#include "StableFactor.hpp"
#include "TransmissionLineHistory.hpp"
#include "JoSIM/Simulation.hpp"

#include "JoSIM/AnalysisType.hpp"
#include "JoSIM/Components.hpp"
#include "JoSIM/Constants.hpp"
#include "JoSIM/Matrix.hpp"
#include "JoSIM/Model.hpp"
#include "JoSIM/ProgressBar.hpp"
#include "JoSIM/Rng.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <new>
#include <stdexcept>

using namespace JoSIM;

namespace {
// Local ownership also covers exceptions and retries during construction.
struct KluResources {
    klu_l_symbolic*& symbolic;
    klu_l_numeric*& numeric;
    klu_l_common& common;
    ~KluResources() {
        klu_l_free_numeric(&numeric, &common);
        klu_l_free_symbolic(&symbolic, &common);
    }
};

[[noreturn]] void solver_failure(const klu_l_common& common) {
    if (common.status == KLU_SINGULAR) {
        Errors::simulation_errors(SimulationErrors::MATRIX_SINGULAR);
    }
    Errors::simulation_errors(SimulationErrors::SOLVER_FAILURE,
                              "Status " + std::to_string(common.status));
}

void validate_matrix(const Matrix& matrix) {
    const auto n = matrix.branchIndex;
    if (n <= 0 || matrix.rp.size() != static_cast<size_t>(n) + 1
        || matrix.ci.empty() || matrix.ci.size() != matrix.nz.size()
        || matrix.rp.front() != 0 || matrix.rp.back() != static_cast<int64_t>(matrix.nz.size())) {
        Errors::simulation_errors(SimulationErrors::INVALID_MATRIX, "Inconsistent dimensions or empty circuit.");
    }
    for (size_t i = 1; i < matrix.rp.size(); ++i) {
        if (matrix.rp[i] < matrix.rp[i - 1] || matrix.rp[i] > matrix.rp.back()) {
            Errors::simulation_errors(SimulationErrors::INVALID_MATRIX, "Invalid row offsets.");
        }
    }
    for (size_t i = 0; i < matrix.ci.size(); ++i) {
        if (matrix.ci[i] < 0 || matrix.ci[i] >= n || !std::isfinite(matrix.nz[i])) {
            Errors::simulation_errors(SimulationErrors::INVALID_MATRIX, "Invalid column index or non-finite coefficient.");
        }
    }
}

} // namespace

Simulation::Simulation(Input& iObj, Matrix& mObj, SimulationOptions options) : options_(options) {
    if (options_.autoCoupledReduction && iObj.transSim.tstop() > 0.0
        && iObj.transSim.tstop() <= options_.coupledReductionHorizon) {
        options_.reduceCoupledInductors = true;
    } else if (options_.autoCoupledReduction && iObj.transSim.tstop() > options_.coupledReductionHorizon
               && !options_.reduceCoupledInductors) {
        longRunReference_ = true;
    }
    if (options_.referenceMode) {
        options_.reduceCoupledInductors = false;
        options_.reduceDrivenInductors = false;
    }
    while (needsTR_) {
        validate_matrix(mObj);
        // Do generic simulation setup for given step size
        setup(iObj, mObj);
        if (domainsAllowed_) {
            const auto outcome = run_domains(mObj);
            if (outcome == DomainRun::Complete) { break; }
            if (outcome == DomainRun::StepTooLarge) { needsTR_ = true; reduce_step(iObj, mObj); continue; }
            if (outcome == DomainRun::Abandoned) { // start again with a solver that covers this
                domainsAllowed_ = false;
                needsTR_ = true;
                rebuild(iObj, mObj);
                continue;
            }
        }
        driven_.build(mObj, retainedIndices_, options_.reduceDrivenInductors && nonlinearInductors_.empty());
        statistics_.originalUnknowns = mObj.branchIndex;
        statistics_.solverUnknowns = driven_.active() ? driven_.rp.size() - 1 : mObj.branchIndex;
        statistics_.eliminatedBranches = driven_.branches();
        auto& rp = driven_.active() ? driven_.rp : mObj.rp;
        auto& ci = driven_.active() ? driven_.ci : mObj.ci;
        auto& nz = driven_.active() ? driven_.nz : mObj.nz;
        // This path owns a reduced layout and an independent solver per block.
        // Unsupported models retain the general simulation path below.
        if (run_blocks(mObj)) {
            if (!options_.releaseComponentsAfterPrepare || !mObj.components.devices.empty()) { sync_compact(mObj); }
            if (!needsTR_) { break; }
            reduce_step(iObj, mObj);
            continue;
        }
        // Do solver setup
        // KLU setup
        simOK_ = klu_l_defaults(&Common_);
        if (!simOK_) { solver_failure(Common_); }
        KluResources resources{Symbolic_, Numeric_, Common_};
        Symbolic_ = klu_l_analyze(rp.size() - 1, rp.data(), ci.data(), &Common_);
        if (!Symbolic_) { solver_failure(Common_); }
        Numeric_  = detail::factor_stable(rp, ci, nz, Symbolic_, Common_);
        if (!Numeric_) { solver_failure(Common_); }

        // Run transient simulation
        trans_sim(mObj);
        sync_compact(mObj);
        // If step size is too large, reduce and try again
        if (needsTR_) {
            if (!nonlinearInductors_.empty() && nonlinearRetries_++ >= 8) {
                Errors::simulation_errors(SimulationErrors::SOLVER_FAILURE,
                    "Nonlinear inductor timestep retry limit reached (8 reductions): " + nonlinearFailure_);
            }
            reduce_step(iObj, mObj);
        }

    }
}

void Simulation::release_runtime_storage() {
    if (Numeric_) { klu_l_free_numeric(&Numeric_, &Common_); Numeric_ = nullptr; }
    if (Symbolic_) { klu_l_free_symbolic(&Symbolic_, &Common_); Symbolic_ = nullptr; }
    driven_ = DrivenInductors{};
    std::vector<double>().swap(x_);
    std::vector<double>().swap(b_);
    std::vector<double>().swap(trial_);
    std::vector<double>().swap(candidate_);
    std::vector<double>().swap(next_);
    std::vector<double>().swap(residuals_);
    std::vector<double>().swap(tolerances_);
    std::vector<double>().swap(nextResiduals_);
    std::vector<CompactJunction>().swap(compactJunctions_);
    std::vector<CompactResistor>().swap(compactResistors_);
    std::vector<ThermalJunction>().swap(thermalJunctions_);
    std::vector<int64_t>().swap(genericJunctions_);
    std::vector<int64_t>().swap(genericResistors_);
    std::vector<int64_t>().swap(nonlinearInductors_);
}

void Simulation::factorize(Matrix& mObj) {
    if (driven_.active()) { driven_.refresh(mObj); }
    auto& rp = driven_.active() ? driven_.rp : mObj.rp;
    auto& ci = driven_.active() ? driven_.ci : mObj.ci;
    auto& nz = driven_.active() ? driven_.nz : mObj.nz;
    // Topology is fixed and validated at setup. Changed coefficients are
    // patched and checked at their known offsets before reaching this point.
    if (klu_l_refactor(rp.data(), ci.data(), nz.data(), Symbolic_, Numeric_, &Common_)
        && klu_l_rgrowth(rp.data(), ci.data(), nz.data(), Symbolic_, Numeric_, &Common_)
        && std::isfinite(Common_.rgrowth) && Common_.rgrowth >= 1e-3
        && klu_l_rcond(Symbolic_, Numeric_, &Common_)
        && std::isfinite(Common_.rcond) && Common_.rcond >= 1e-12) {
        needsLU_ = false;
        return;
    }
    // Fixed pivots can become unsuitable after a junction transition. Restore
    // numerical pivoting whenever refactorization fails or loses quality.
    klu_l_free_numeric(&Numeric_, &Common_);
    Numeric_ = detail::factor_stable(rp, ci, nz, Symbolic_, Common_);
    if (!Numeric_) { solver_failure(Common_); }
    needsLU_ = false;
}

void Simulation::setup(Input& iObj, Matrix& mObj) {
    // Simulation setup
    simSize_  = iObj.transSim.simsize();
    atyp_     = iObj.argAnal;
    minOut_   = iObj.argMin;
    needsLU_  = false;
    needsTR_  = false;
    stepSize_ = iObj.transSim.tstep();
    prstep_   = iObj.transSim.prstep();
    prstart_  = iObj.transSim.prstart();
    startup_  = iObj.transSim.startup();
    x_.clear();
    x_.resize(mObj.branchIndex, 0.0);
    nonlinearInductors_.clear();
    nonlinearFailure_ = "junction phase advance or nonlinear convergence";
    for (auto index : mObj.components.inductorIndices) {
        if (std::get<Inductor>(mObj.components.devices[index]).alpha_ > 0) { nonlinearInductors_.push_back(index); }
    }
    results.sourceCurrents.clear();
    results.phaseBefore.clear();
    const auto capture_source = [&](const RelevantTrace& trace) {
        if (trace.storageType == StorageType::Current && trace.sourceIndex) {
            if (results.sourceCurrents.empty()) { results.sourceCurrents.resize(mObj.sourcegen.size()); }
            results.sourceCurrents.at(trace.sourceIndex.value()).emplace();
        }
    };
    for (const auto& trace : mObj.relevantTraces) {
        capture_source(trace);
        if (trace.subtract) { capture_source(*trace.subtract); }
    }
    {
        const auto converted = atyp_ == AnalysisType::Phase ? StorageType::Voltage : StorageType::Phase;
        const auto capture_phase = [&](const RelevantTrace& trace) {
            if (trace.storageType == converted && !trace.variableIndex) {
                if (trace.index1) { results.phaseBefore.emplace(trace.index1.value(), std::array<double, 2>{}); }
                if (trace.index2) { results.phaseBefore.emplace(trace.index2.value(), std::array<double, 2>{}); }
            }
        };
        if (mObj.relevantTraces.empty()) {
            // Preserve all nodal history with the default all-unknown result set.
            for (const auto& node : mObj.nm) { results.phaseBefore.emplace(node.second, std::array<double, 2>{}); }
        } else {
            for (const auto& trace : mObj.relevantTraces) {
                capture_phase(trace);
                if (trace.subtract) { capture_phase(*trace.subtract); }
            }
        }
    }
    if (!mObj.relevantTraces.empty()) {
        results.xVector.resize(mObj.branchIndex);
        for (const auto& i : mObj.relevantIndices) { results.xVector.at(i).emplace(); }
    } else {
        results.xVector.resize(mObj.branchIndex);
        for (auto& history : results.xVector) { history.emplace(); }
    }
    retainedIndices_.clear();
    for (size_t index = 0; index < results.xVector.size(); ++index) {
        if (results.xVector[index]) { retainedIndices_.push_back(index); }
    }
    candidate_.clear();
    next_.clear();
    residuals_.reserve(nonlinearInductors_.size());
    tolerances_.reserve(nonlinearInductors_.size());
    nextResiduals_.reserve(nonlinearInductors_.size());
    // Library callers get the complete internal grid, even if output is decimated.
    results.simulatedSteps = simSize_;
    results.storedSteps.clear();
    // Reserve only histories that are actually requested (or the default full set).
    try {
        if (options_.outputSamplesOnly && atyp_ == AnalysisType::Phase && !mObj.relevantTraces.empty()) {
            results.storedSteps = detail::output_steps(iObj.transSim, simSize_, mObj.relevantTraces);
        }
        const auto samples = results.storedSteps.empty() ? static_cast<size_t>(simSize_) : results.storedSteps.size();
        results.timeAxis.reserve(samples);
        for (auto& history : results.xVector) {
            if (history) { history.value().reserve(samples); }
        }
        for (auto& history : results.sourceCurrents) {
            if (history) { history.value().reserve(samples); }
        }
    } catch (const std::bad_alloc&) {
        Errors::simulation_errors(SimulationErrors::STORAGE_ALLOCATION_FAILED, std::to_string(simSize_));
    } catch (const std::length_error&) {
        Errors::simulation_errors(SimulationErrors::STORAGE_ALLOCATION_FAILED, std::to_string(simSize_));
    }
}

int64_t Simulation::startup_steps() const {
    const double proposed = 2 * pow(10, (abs(log10(stepSize_)) - 12) * 2 + 1);
    const int64_t startup = proposed >= 1000 ? 1000 : static_cast<int64_t>(proposed);
    if (!std::isfinite(static_cast<double>(startup) * stepSize_)) {
        Errors::control_errors(ControlErrors::TRANS_ERROR, "Startup interval exceeds the supported range");
    }
    return startup;
}

void Simulation::select_step(int64_t step) {
    const auto& stored = results.storedSteps;
    storing_ = stored.empty() || (nextStored_ < stored.size() && stored[nextStored_] == step);
    nextStored_ += storing_;
}

void Simulation::trans_sim(Matrix& mObj) {
    // Ensure time axis is cleared
    results.timeAxis.clear();
    // Lines read their past from the histories.
    if (!mObj.components.txIndices.empty()) { results.storedSteps.clear(); }
    nextStored_ = 0;
    ProgressBar bar;
    if (!minOut_) {
        bar.set_bar_width(30);
        bar.fill_bar_progress_with("O");
        bar.fill_bar_remainder_with(" ");
        bar.set_status_text("Simulating");
        bar.set_total((float) simSize_);
        bar.create_thread();
    }
    // Initialize the b matrix
    b_.resize(mObj.rp.size(), 0.0);
    capacitorIC_ = initialize_capacitors(mObj);
    if (capacitorIC_) { mObj.create_nz(); }
    x_.resize(static_cast<size_t>(mObj.branchIndex) + 1, 0.0); // permanent ground sentinel
    prepare_compact(mObj);
    if (startup_) {
        // Stabilize the simulation before starting at t=0
        for (int64_t i = -startup_steps(); i < 0; ++i) {
            // Setup the b matrix
            setup_b(mObj, i, i * stepSize_);
            if (needsTR_) { return; }
            if (!solve_step(mObj)) { return; }
            for (auto& history : results.phaseBefore) {
                const auto node = x_.at(history.first);
                const double phase = atyp_ == AnalysisType::Phase ? node
                    : (2.0 * stepSize_ / (3.0 * Constants::SIGMA)) * node
                      + (4.0 / 3.0) * history.second[0] - (1.0 / 3.0) * history.second[1];
                history.second[1] = history.second[0];
                history.second[0] = phase;
            }
        }
    }
    if (capacitorIC_) {
        // The consistent state at t=0 has been stored already.
        select_step(0);
        if (!storing_) {
            results.timeAxis.clear();
            for (auto& history : results.xVector) { if (history) { history->clear(); } }
            for (auto& history : results.sourceCurrents) { if (history) { history->clear(); } }
        }
    }
    // Start the simulation loop
    for (int64_t i = capacitorIC_ ? 1 : 0; i < simSize_; ++i) {
        double step = i * stepSize_;
        // If not minimal printing report progress
        if (!minOut_) { bar.update(static_cast<float>(i)); }
        select_step(i);
        // Setup the b matrix
        setup_b(mObj, i, i * stepSize_);
        if (needsTR_) { return; }
        if (!solve_step(mObj)) { return; }
        // Store results (only requested, to prevent massive memory usage)
        if (!storing_) { continue; }
        for (const auto index : retainedIndices_) {
            results.xVector[index]->emplace_back(x_[index]);
        }
        // Store the time step
        results.timeAxis.emplace_back(step);
    }
    if (!minOut_) {
        bar.complete();
        std::cout << "\n";
    }
}

void Simulation::reduce_step(Input& iObj, Matrix& mObj) {
    iObj.transSim.tstep(iObj.transSim.tstep() / 2);
    rebuild(iObj, mObj);
}

// Back to the beginning, with the same random numbers.
void Simulation::rebuild(Input& iObj, Matrix& mObj) {
    if (options_.reloadRetryData) { options_.reloadRetryData(iObj); }
    Rng::rewind();
    bool tempMinOut = iObj.argMin;
    if (!iObj.argMin) { iObj.argMin = true; }
    Matrix newmObj;
    mObj = newmObj;
    // Create the matrix in csr format
    for (auto& i : mObj.sourcegen) { i.clearMisc(); }
    mObj.create_matrix(iObj);
    find_relevant_traces(iObj, mObj);
    //// Dump expanded Netlist since it is no longer needed
    // iObj.netlist.expNetlist.clear();
    // iObj.netlist.expNetlist.shrink_to_fit();
    if (!tempMinOut) { iObj.argMin = tempMinOut; }
    results.xVector.clear();
    results.sourceCurrents.clear();
    results.phaseBefore.clear();
    results.timeAxis.clear();
}

void Simulation::setup_b(Matrix& mObj, int64_t i, double step, double factor) {
    // Clear b matrix and reset
    b_.clear();
    b_.resize(mObj.rp.size(), 0.0);
    // Assemble flux histories before shifting any device state.
    handle_inductors(mObj, factor);
    if (needsTR_) { return; }
    // Handle jj
    handle_jj(mObj, i, step, factor);
    if (needsTR_) { return; }
    if (needsLU_) { factorize(mObj); }
    // Handle current sources
    handle_cs(mObj, step, i);
    // Handle resistors
    handle_resistors(mObj, step);
    // Handle capacitors
    handle_capacitors(mObj);
    // Handle voltage sources
    handle_vs(mObj, i, step, factor);
    // Handle phase sources
    handle_ps(mObj, i, step, factor);
    // Handle ccvs
    handle_ccvs(mObj);
    // Handle vccs
    handle_vccs(mObj);
    // Handle transmission lines
    handle_tx(mObj, i, step);
}

void Simulation::handle_cs(Matrix& mObj, double& step, const int64_t& i) {
    for (const auto& j : mObj.components.currentsources) {
        const double value = mObj.sourcegen.at(j.sourceIndex_).value(step);
        if (i >= 0 && storing_ && !results.sourceCurrents.empty() && results.sourceCurrents.at(j.sourceIndex_)) {
            results.sourceCurrents.at(j.sourceIndex_).value().emplace_back(value);
        }
        if (j.indexInfo.nodeConfig_ == NodeConfig::POSGND) {
            b_.at(j.indexInfo.posIndex_.value()) -= value;
        } else if (j.indexInfo.nodeConfig_ == NodeConfig::GNDNEG) {
            b_.at(j.indexInfo.negIndex_.value()) += value;
        } else if (j.indexInfo.nodeConfig_ == NodeConfig::POSNEG) {
            b_.at(j.indexInfo.posIndex_.value()) -= value;
            b_.at(j.indexInfo.negIndex_.value()) += value;
        }
    }
}

void Simulation::handle_resistors(Matrix& mObj, double& step) {
    double noiseVal;
    handle_compact_resistors();
    for (const auto& j : genericResistors_) {
        auto&       temp = std::get<Resistor>(mObj.components.devices.at(j));
        if (temp.thermalNoise) {
            noiseVal = temp.thermalNoise.value().value(step);
        } else {
            noiseVal = 0.0;
        }
        NodeConfig& nc   = temp.indexInfo.nodeConfig_;
        if (nc == NodeConfig::POSGND) {
            b_.at(temp.indexInfo.posIndex_.value()) -= noiseVal;
            temp.pn1_ = (x_.at(temp.indexInfo.posIndex_.value()));
        } else if (nc == NodeConfig::GNDNEG) {
            b_.at(temp.indexInfo.negIndex_.value()) += noiseVal;
            temp.pn1_ = (-x_.at(temp.indexInfo.negIndex_.value()));
        } else if (nc == NodeConfig::POSNEG) {
            b_.at(temp.indexInfo.posIndex_.value()) -= noiseVal;
            b_.at(temp.indexInfo.negIndex_.value()) += noiseVal;
            temp.pn1_ = (x_.at(temp.indexInfo.posIndex_.value()) - x_.at(temp.indexInfo.negIndex_.value()));
        } else {
            temp.pn1_ = 0.0;
        }
        if (atyp_ == AnalysisType::Phase) {
            // 4/3 φp1 - 1/3 φp2
            b_.at(temp.indexInfo.currentIndex_.value()) = (4.0 / 3.0) * temp.pn1_ - (1.0 / 3.0) * temp.pn2_;
            temp.pn4_                                   = temp.pn3_;
            temp.pn3_                                   = temp.pn2_;
            temp.pn2_                                   = temp.pn1_;
        }
    }
}

void Simulation::handle_inductors(Matrix& mObj, double factor) {
    if (options_.compactDevices && nonlinearInductors_.empty() && atyp_ == AnalysisType::Phase) { return; }
    for (const auto& j : mObj.components.inductorIndices) {
        auto& temp = std::get<Inductor>(mObj.components.devices.at(j));
        if (!nonlinearInductors_.empty()) {
            const double current = x_.at(*temp.indexInfo.currentIndex_);
            const double flux = temp.flux(current), slope = temp.differential_inductance(current);
            temp.fluxHistory_ = 0.0;
            if (atyp_ == AnalysisType::Voltage) {
                double totalFlux = flux;
                for (const auto& mutual : temp.mutualInductances_) {
                    const auto& other = std::get<Inductor>(mObj.components.devices.at(mutual.first));
                    totalFlux += mutual.second * x_.at(*other.indexInfo.currentIndex_);
                }
                temp.fluxHistory_ = -(4.0 / 3.0) * totalFlux + (1.0 / 3.0) * temp.previousFlux_;
                temp.previousFlux_ = totalFlux;
            }
            const double scale = atyp_ == AnalysisType::Voltage ? 1.5 / (stepSize_ * factor) : 1.0 / Constants::SIGMA;
            const double rhs = scale * (temp.fluxHistory_ + (temp.alpha_ > 0 ? flux - slope * current : 0.0));
            if (!std::isfinite(rhs) || !std::isfinite(slope) || !std::isfinite(scale * slope)) {
                nonlinearFailure_ = temp.netlistInfo.label_ + ": flux or differential inductance exceeds the numerical range";
                needsTR_ = true;
                return;
            }
            if (temp.alpha_ > 0 && temp.linearize(current, stepSize_ * factor)) {
                mObj.update_coefficient(j, temp.self_coefficient_index(), temp.matrixInfo.nonZeros_[temp.self_coefficient_index()]);
                needsLU_ = true;
            }
            b_.at(*temp.indexInfo.currentIndex_) = rhs;
        } else if (atyp_ == AnalysisType::Voltage) {
            // -2L/h Ip + L/2h Ip2
            b_.at(temp.indexInfo.currentIndex_.value())
                    = -(2.0 * temp.netlistInfo.value_ / (stepSize_ * factor))
                              * x_.at(temp.indexInfo.currentIndex_.value())
                      + ((temp.netlistInfo.value_ / (2.0 * (stepSize_ * factor))) * temp.In2_);
            // -2M/h Im + M/2h Im2
            for (const auto& m : temp.mutualInductances_) {
                Inductor& mi = std::get<Inductor>(mObj.components.devices.at(m.first));
                b_.at(temp.indexInfo.currentIndex_.value())
                        += (-((2 * m.second) / (stepSize_ * factor)) * x_.at(mi.indexInfo.currentIndex_.value())
                            + (m.second / (2.0 * (stepSize_ * factor))) * mi.In2_);
            }
        }
    }
    if (atyp_ == AnalysisType::Voltage) {
        // Every coupled branch must read the same preceding current histories.
        for (const auto& j : mObj.components.inductorIndices) {
            auto& temp = std::get<Inductor>(mObj.components.devices.at(j));
            temp.In4_ = temp.In3_;
            temp.In3_ = temp.In2_;
            temp.In2_ = x_.at(temp.indexInfo.currentIndex_.value());
        }
    }
}

void Simulation::handle_capacitors(Matrix& mObj) {
    for (const auto& j : mObj.components.capacitorIndices) {
        auto& temp = std::get<Capacitor>(mObj.components.devices.at(j));
        if (temp.indexInfo.posIndex_ && !temp.indexInfo.negIndex_) {
            temp.pn1_ = (x_.at(temp.indexInfo.posIndex_.value()));
        } else if (!temp.indexInfo.posIndex_ && temp.indexInfo.negIndex_) {
            temp.pn1_ = (-x_.at(temp.indexInfo.negIndex_.value()));
        } else if (temp.indexInfo.posIndex_ && temp.indexInfo.negIndex_) {
            temp.pn1_ = (x_.at(temp.indexInfo.posIndex_.value()) - x_.at(temp.indexInfo.negIndex_.value()));
        } else {
            temp.pn1_ = 0.0;
        }
        if (atyp_ == AnalysisType::Voltage) {
            // 4/3 Vp1 - 1/3 Vp2
            b_.at(temp.indexInfo.currentIndex_.value()) = (4.0 / 3.0) * temp.pn1_ - (1.0 / 3.0) * temp.pn2_;
            temp.pn2_ = temp.pn1_;
        } else if (atyp_ == AnalysisType::Phase) {
            b_.at(temp.indexInfo.currentIndex_.value()) = detail::stamp_phase_capacitor(temp, temp.pn1_);
        }
    }
}

void Simulation::handle_jj(Matrix& mObj, int64_t& i, double& step, double factor) {
    handle_compact_junctions(mObj, i);
    if (needsTR_) { return; }
    for (const auto& j : genericJunctions_) {
        auto&       temp  = std::get<JJ>(mObj.components.devices.at(j));
        const auto& model = temp.model_;

        // ---- Node voltage/phase "pn1_" and add thermal noise (as current injection) ----
        if (temp.indexInfo.posIndex_ && !temp.indexInfo.negIndex_) {
            temp.pn1_ = (x_.at(temp.indexInfo.posIndex_.value()));
        } else if (!temp.indexInfo.posIndex_ && temp.indexInfo.negIndex_) {
            temp.pn1_ = (-x_.at(temp.indexInfo.negIndex_.value()));
        } else if (temp.indexInfo.posIndex_ && temp.indexInfo.negIndex_) {
            temp.pn1_ = (x_.at(temp.indexInfo.posIndex_.value()) - x_.at(temp.indexInfo.negIndex_.value()));
        } else {
            temp.pn1_ = 0.0;
        }

        // Use the previous solved phase/voltage during startup and at t=0,
        // as well as later samples. Zero-state runs already start with x_=0.
        if (atyp_ == AnalysisType::Voltage) {
            temp.vn1_ = temp.pn1_;
            temp.pn1_ = x_.at(temp.variableIndex_);
        } else if (atyp_ == AnalysisType::Phase) {
            temp.vn1_ = x_.at(temp.variableIndex_);
            // temp.pn1_ already holds the node phase difference
        }

        // ---- Guess voltage (V0) and phase (phi0) ----
        double v0  = (5.0 / 2.0) * temp.vn1_ - 2.0 * temp.vn2_ + (1.0 / 2.0) * temp.vn3_;
        temp.phi0_ = (4.0 / 3.0) * temp.pn1_ - (1.0 / 3.0) * temp.pn2_
                     + ((1.0 / Constants::SIGMA) * ((2.0 * (stepSize_)) / 3.0)) * v0;

        // ---- Timestep stability check ----
        const double dphi = temp.phi0_ - temp.pn1_;
        if ((double) i / (double) simSize_ > 0.01) {
            if (std::abs(dphi) > (0.20 * Constants::TWO_PI)) {
                needsTR_ = true;
                return;
            }
        }

        // ---- RHS1 (phase/voltage equation row) ----
        if (atyp_ == AnalysisType::Voltage) {
            b_.at(temp.variableIndex_)
                    = (Constants::SIGMA) * (-(2.0 / (stepSize_)) * temp.pn1_ + (1.0 / (2.0 * (stepSize_))) * temp.pn2_);
        } else if (atyp_ == AnalysisType::Phase) {
            b_.at(temp.variableIndex_) = (4.0 / 3.0) * temp.pn1_ - (1.0 / 3.0) * temp.pn2_;
        }

        // ---- Shift history (phase + voltage) ----
        temp.pn4_ = temp.pn3_;
        temp.pn3_ = temp.pn2_;
        temp.pn2_ = temp.pn1_;

        temp.vn6_ = temp.vn5_;
        temp.vn5_ = temp.vn4_;
        temp.vn4_ = temp.vn3_;
        temp.vn3_ = temp.vn2_;

        // ---- Update junction transition (may trigger LU refactor) ----
        if (model.rtype() == 1) {
            const bool testLU = temp.update_value(v0);
            if (testLU) {
                mObj.update_coefficient(j, temp.matrixInfo.nonZeros_.size() - 1, temp.matrixInfo.nonZeros_.back());
                needsLU_ = true;
            }
        }
        // Apply one sample using the conductance selected for this step.
        if (temp.thermalNoise) {
            const double noise = temp.thermalNoise.value().value(step);
            if (temp.indexInfo.posIndex_) { b_.at(*temp.indexInfo.posIndex_) -= noise; }
            if (temp.indexInfo.negIndex_) { b_.at(*temp.indexInfo.negIndex_) += noise; }
        }
        double gateFactor = 1.0;
        if (temp.gateIndex_) {
            const double signal = x_.at(temp.gateIndex_.value());
            double voltage = signal;
            if (atyp_ == AnalysisType::Phase) {
                voltage = Constants::SIGMA * (3.0 * signal - 4.0 * temp.gatePn1_ + temp.gatePn2_)
                          / (2.0 * stepSize_);
                temp.gatePn2_ = temp.gatePn1_;
                temp.gatePn1_ = signal;
            }
            gateFactor = std::clamp(1.0 - std::abs(voltage) / model.gwidth(), 0.0, 1.0);
        }

        // Fractional critical-current noise: δ(t) dimensionless, generated by ICNOISE(...)
        double dIc = 0.0;
        if (temp.icNoise) { dIc = temp.icNoise.value().value(step); }
        if (dIc < -0.99) { dIc = -0.99; }

        // ---- RHS2 (junction current equation row) ----
        b_.at(temp.indexInfo.currentIndex_.value())
                = temp.matrixInfo.nonZeros_.back()
                  * (temp.supercurrent(temp.phi0_, gateFactor * (1.0 + dIc))
                     - ((2.0 * model.c()) / stepSize_) * temp.vn1_
                     + (model.c() / (2.0 * stepSize_)) * temp.vn2_ + temp.it_);

        // ---- Final history update (as in your original code) ----
        temp.vn2_ = temp.vn1_;
    }
}

void Simulation::handle_vs(Matrix& mObj, const int64_t& i, double& step, double factor) {
    for (const auto& j : mObj.components.vsIndices) {
        auto&              temp = std::get<VoltageSource>(mObj.components.devices.at(j));
        JoSIM::NodeConfig& nc   = temp.indexInfo.nodeConfig_;
        if (atyp_ == AnalysisType::Voltage) {
            // Vn
            b_.at(temp.indexInfo.currentIndex_.value()) = (mObj.sourcegen.at(temp.sourceIndex_).value(step));
        } else if (atyp_ == AnalysisType::Phase) {
            if (nc == NodeConfig::POSGND) {
                temp.pn1_ = (x_.at(temp.indexInfo.posIndex_.value()));
            } else if (nc == NodeConfig::GNDNEG) {
                temp.pn1_ = (-x_.at(temp.indexInfo.negIndex_.value()));
            } else if (nc == NodeConfig::POSNEG) {
                temp.pn1_ = (x_.at(temp.indexInfo.posIndex_.value()) - x_.at(temp.indexInfo.negIndex_.value()));
            } else {
                // This branch is only taken as a result of a GND-GND short-circuited voltage source.
                // In this case, the matrix is singular and the program will throw an error.
                // Without this branch, the program could crash due to std::bad_optional_access.
                temp.pn1_ = 0.0;
            }
            // (2e/hbar)(2h/3)Vn + (4/3)φn-1 - (1/3)φn-2
            b_.at(temp.indexInfo.currentIndex_.value()) = ((2 * stepSize_ * factor) / (3 * Constants::SIGMA))
                                                                  * (mObj.sourcegen.at(temp.sourceIndex_).value(step))
                                                          + (4.0 / 3.0) * temp.pn1_ - (1.0 / 3.0) * temp.pn2_;
            temp.pn4_ = temp.pn3_;
            temp.pn3_ = temp.pn2_;
            temp.pn2_ = temp.pn1_;
        }
    }
}

void Simulation::handle_ps(Matrix& mObj, const int64_t& i, double& step, double factor) {
    for (const auto& j : mObj.components.psIndices) {
        auto& temp = std::get<PhaseSource>(mObj.components.devices.at(j));
        const double phase = mObj.sourcegen.at(temp.sourceIndex_).value(step);
        if (atyp_ == AnalysisType::Phase) {
            // φn
            b_.at(temp.indexInfo.currentIndex_.value()) = phase;
        } else if (atyp_ == AnalysisType::Voltage) {
            b_.at(temp.indexInfo.currentIndex_.value()) = (Constants::SIGMA / (stepSize_ * factor))
                * (1.5 * phase - 2.0 * temp.pn1_ + 0.5 * temp.pn2_);
        }
        temp.pn2_ = temp.pn1_;
        temp.pn1_ = phase;
    }
}

void Simulation::handle_ccvs(Matrix& mObj) {
    for (const auto& j : mObj.components.ccvsIndices) {
        auto& temp = std::get<CCVS>(mObj.components.devices.at(j));
        if (atyp_ == AnalysisType::Phase) {
            if (temp.indexInfo.posIndex_ && !temp.indexInfo.negIndex_) {
                temp.pn1_ = (x_.at(temp.indexInfo.posIndex_.value()));
            } else if (!temp.indexInfo.posIndex_ && temp.indexInfo.negIndex_) {
                temp.pn1_ = (-x_.at(temp.indexInfo.negIndex_.value()));
            } else if (temp.indexInfo.posIndex_ && temp.indexInfo.negIndex_) {
                temp.pn1_ = (x_.at(temp.indexInfo.posIndex_.value()) - x_.at(temp.indexInfo.negIndex_.value()));
            } else {
                temp.pn1_ = 0.0;
            }
            b_.at(temp.indexInfo.currentIndex_.value()) = (4.0 / 3.0) * temp.pn1_ - (1.0 / 3.0) * temp.pn2_;
            temp.pn4_                                   = temp.pn3_;
            temp.pn3_                                   = temp.pn2_;
            temp.pn2_                                   = temp.pn1_;
        }
    }
}

void Simulation::handle_vccs(Matrix& mObj) {
    for (const auto& j : mObj.components.vccsIndices) {
        auto& temp = std::get<VCCS>(mObj.components.devices.at(j));
        if (atyp_ == AnalysisType::Phase) {
            if (temp.posIndex2_ && !temp.negIndex2_) {
                temp.pn1_ = (x_.at(temp.posIndex2_.value()));
            } else if (!temp.posIndex2_ && temp.negIndex2_) {
                temp.pn1_ = (-x_.at(temp.negIndex2_.value()));
            } else if (temp.posIndex2_ && temp.negIndex2_) {
                temp.pn1_ = (x_.at(temp.posIndex2_.value()) - x_.at(temp.negIndex2_.value()));
            } else {
                temp.pn1_ = 0.0;
            }
            b_.at(temp.indexInfo.currentIndex_.value()) = (4.0 / 3.0) * temp.pn1_ - (1.0 / 3.0) * temp.pn2_;
            temp.pn4_                                   = temp.pn3_;
            temp.pn3_                                   = temp.pn2_;
            temp.pn2_                                   = temp.pn1_;
        }
    }
}

void Simulation::handle_tx(Matrix& mObj, const int64_t& i, double& step, double factor) {
    for (const auto& j : mObj.components.txIndices) {
        auto&              temp = std::get<TransmissionLine>(mObj.components.devices.at(j));
        // Z0
        double&            Z    = temp.netlistInfo.value_;
        // Td == k
        int64_t&           k    = temp.timestepDelay_;
        // Shorthands
        JoSIM::NodeConfig &nc = temp.indexInfo.nodeConfig_, &nc2 = temp.nodeConfig2_;
        int_o &posInd = temp.indexInfo.posIndex_, &negInd = temp.indexInfo.negIndex_, &posInd2 = temp.posIndex2_,
              &negInd2  = temp.negIndex2_;
        int64_t &curInd = temp.indexInfo.currentIndex_.value(), &curInd2 = temp.currentIndex2_;
        if (atyp_ == AnalysisType::Voltage) {
            if (temp.fractionalDelay_) {
                const auto voltage = [&](size_t port, int64_t sample) -> double {
                    if (sample < 0) { return 0.0; }
                    const auto& positive = port == 0 ? posInd : posInd2;
                    const auto& negative = port == 0 ? negInd : negInd2;
                    if (positive) {
                        const double value = results.xVector.at(*positive).value().at(sample);
                        return negative ? value - results.xVector.at(*negative).value().at(sample) : value;
                    }
                    return negative ? -results.xVector.at(*negative).value().at(sample) : 0.0;
                };
                const auto current = [&](size_t port, int64_t sample) -> double {
                    if (sample < 0) { return 0.0; }
                    return results.xVector.at(port == 0 ? curInd : curInd2).value().at(sample);
                };
                const auto rhs = detail::stamp_voltage_line_fractional(
                        temp, i, temp.delaySteps_, Z, voltage, current);
                b_.at(curInd)  = rhs[0];
                b_.at(curInd2) = rhs[1];
            } else if (i >= k) {
                // φ1n-k
                if (nc == NodeConfig::POSGND) {
                    temp.nk_1_ = results.xVector.at(posInd.value()).value().at(i - k);
                } else if (nc == NodeConfig::GNDNEG) {
                    temp.nk_1_ = -results.xVector.at(negInd.value()).value().at(i - k);
                } else if (nc == NodeConfig::POSNEG) {
                    temp.nk_1_ = results.xVector.at(posInd.value()).value().at(i - k)
                                 - results.xVector.at(negInd.value()).value().at(i - k);
                } else {
                    temp.nk_1_ = 0.0;
                }
                // φ2n-k
                if (nc2 == NodeConfig::POSGND) {
                    temp.nk_2_ = results.xVector.at(posInd2.value()).value().at(i - k);
                } else if (nc2 == NodeConfig::GNDNEG) {
                    temp.nk_2_ = -results.xVector.at(negInd2.value()).value().at(i - k);
                } else if (nc2 == NodeConfig::POSNEG) {
                    temp.nk_2_ = results.xVector.at(posInd2.value()).value().at(i - k)
                                 - results.xVector.at(negInd2.value()).value().at(i - k);
                } else {
                    temp.nk_2_ = 0.0;
                }
                // I1n-k
                double& I1nk   = results.xVector.at(curInd).value().at(i - k);
                // I2n-k
                double& I2nk   = results.xVector.at(curInd2).value().at(i - k);
                // I1 = ZI2n-k + V2n-k
                b_.at(curInd)  = Z * I2nk + temp.nk_2_;
                // I2 = ZI1n-k + V1n-k
                b_.at(curInd2) = Z * I1nk + temp.nk_1_;
            }
        } else if (atyp_ == AnalysisType::Phase) {
            const auto phase = [&](size_t port, int64_t sample) {
                if (sample < 0) { return 0.0; }
                const auto& positive = port == 0 ? posInd : posInd2;
                const auto& negative = port == 0 ? negInd : negInd2;
                if (positive) {
                    const double value = results.xVector.at(*positive).value().at(sample);
                    return negative ? value - results.xVector.at(*negative).value().at(sample) : value;
                }
                return negative ? -results.xVector.at(*negative).value().at(sample) : 0.0;
            };
            const auto current = [&](size_t port, int64_t sample) {
                if (sample < 0) { return 0.0; }
                return results.xVector.at(port == 0 ? curInd : curInd2).value().at(sample);
            };
            const double currentScale = (Z / Constants::SIGMA) * ((2.0 * stepSize_ * factor) / 3.0);
            auto rhs = temp.fractionalDelay_
                               ? detail::stamp_phase_line_fractional(
                                         temp, i, temp.delaySteps_, currentScale, phase, current)
                               : detail::stamp_phase_line(temp, i, k, currentScale, phase, current);
            if (!temp.fractionalDelay_ && capacitorIC_ && i >= k && i - k <= 1) {
                const auto before = [&](int_o positive, int_o negative, size_t sample) {
                    return (positive ? results.phaseBefore.at(*positive).at(sample) : 0.0)
                         - (negative ? results.phaseBefore.at(*negative).at(sample) : 0.0);
                };
                // Recover the launch voltage at t=0 from its consistent
                // phase history, while retaining zero incoming waves for t<TD.
                const auto correction = [&](int_o positive, int_o negative) {
                    return i == k ? -(4.0 / 3.0) * before(positive, negative, 0)
                                      + (1.0 / 3.0) * before(positive, negative, 1)
                                  : (1.0 / 3.0) * before(positive, negative, 0);
                };
                rhs[0] += correction(posInd2, negInd2);
                rhs[1] += correction(posInd, negInd);
            }
            b_.at(curInd) = rhs[0];
            b_.at(curInd2) = rhs[1];
        }
    }
}
