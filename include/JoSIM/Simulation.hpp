// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSIM_SIMULATION_HPP
#define JOSIM_SIMULATION_HPP

#include "JoSIM/Errors.hpp"
#include "JoSIM/CompactDevices.hpp"
#include "JoSIM/DrivenInductors.hpp"
#include "JoSIM/LUSolve.hpp"
#include "JoSIM/Matrix.hpp"
#include "JoSIM/Misc.hpp"

#include <cassert>
#include <array>
#include <limits>
#include <functional>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <suitesparse/klu.h>

namespace JoSIM {

#define TRANSIENT      0
#define DC             1
#define AC             2
#define PHASE          3
#define NONE_SPECIFIED 4

// A requested history. The vector is heap-owned so an unused slot costs a
// pointer rather than an inline std::vector object; most matrix unknowns are
// not retained when explicit traces are selected.
class History {
    std::unique_ptr<std::vector<double>> data_;
  public:
    History() = default;
    History(const History& other)
        : data_(other.data_ ? std::make_unique<std::vector<double>>(*other.data_) : nullptr) {}
    History& operator=(const History& other) {
        if (this != &other) {
            if (other.data_) {
                if (data_) { *data_ = *other.data_; }
                else { data_ = std::make_unique<std::vector<double>>(*other.data_); }
            } else { data_.reset(); }
        }
        return *this;
    }
    History(History&&) noexcept = default;
    History& operator=(History&&) noexcept = default;

    bool has_value() const noexcept { return data_ != nullptr; }
    explicit operator bool() const noexcept { return has_value(); }
    std::vector<double>& value() {
        if (!data_) { throw std::runtime_error("History is not engaged"); }
        return *data_;
    }
    const std::vector<double>& value() const {
        if (!data_) { throw std::runtime_error("History is not engaged"); }
        return *data_;
    }
    std::vector<double>& operator*() { return value(); }
    const std::vector<double>& operator*() const { return value(); }
    std::vector<double>* operator->() { return data_.get(); }
    const std::vector<double>* operator->() const { return data_.get(); }
    template <class... Args>
    std::vector<double>& emplace(Args&&... args) {
        data_ = std::make_unique<std::vector<double>>(std::forward<Args>(args)...);
        return *data_;
    }
    void reset() noexcept { data_.reset(); }
    friend bool operator==(const History& a, const History& b) {
        if (a.has_value() != b.has_value()) { return false; }
        return !a.data_ || *a.data_ == *b.data_;
    }
    friend bool operator!=(const History& a, const History& b) { return !(a == b); }
};

class Results {
  public:
    std::vector<History> xVector;
    std::vector<double>  timeAxis;
    // Requested applied current-source samples, indexed by sourcegen index.
    std::vector<History> sourceCurrents;
    // Nodal phase at -h and -2h for BDF2 output conversion in either mode.
    std::unordered_map<int64_t, std::array<double, 2>> phaseBefore;
    // Steps the histories hold, in ascending order; empty if they hold every
    // step. timeAxis then has the times of these steps only.
    std::vector<int64_t> storedSteps;
    int64_t              simulatedSteps = 0;
};

struct SimulationOptions {
    bool reduceDrivenInductors = true;
    bool compactDevices = true;
    bool directLayout = true;
    bool parallelBlocks = true;
    // Zero selects the available CPU count; workers are bounded by block count.
    unsigned maxWorkers = 0;
    bool tuneKlu = true;
    bool condenseNodes = true;
    bool symmetricSolve = true;
    bool vectorJunctions = true;
    // Transformation overhead dominates tiny blocks.
    size_t minNodalUnknowns = 16;
    // Reduced lines keep their own delay buffers. CLI output can omit unrequested histories.
    bool retainLineHistories = true;
    // Coupled-inductor Schur reduction enables the fastest path. Automatic
    // mode uses it for all positive stop times by default; a finite horizon
    // keeps the stock reference path for longer runs.
    bool reduceCoupledInductors = false;
    bool autoCoupledReduction = true;
    double coupledReductionHorizon = std::numeric_limits<double>::infinity();
    // Use the full scalar reference path (no reduced block layout).
    bool referenceMode = false;
    // CLI ownership: drop generic device objects after compact block setup.
    bool releaseComponentsAfterPrepare = false;
    // CLI ownership: reparse the original input if a timestep retry needs the
    // expanded netlist after it has been released.
    std::function<void(Input&)> reloadRetryData;
    // Divide the circuit into small domains that are solved in advance. Falls
    // back to the solvers above for circuits it does not cover. Devices keep
    // their initial state; only the requested histories are results.
    bool domains = false;
    // Domains whose phases have settled to within this many radians are skipped
    // until something reaches them. Zero: every domain takes part in every step.
    double restTolerance = 1e-12;
    // Keep only the steps that the output files of a phase-mode run need.
    bool outputSamplesOnly = false;
};

struct SimulationStatistics {
    size_t originalUnknowns = 0, solverUnknowns = 0, eliminatedBranches = 0;
    size_t compactJunctions = 0, compactResistors = 0;
    bool directLayout = false;
    size_t independentBlocks = 0, workers = 1;
    size_t condensedBlocks = 0, symmetricBlocks = 0, symmetricFallbacks = 0;
    size_t vectorizedJunctions = 0, nodalFallbacks = 0;
    // Domain solver: number of domains, of groups processed together, of unknowns
    // between domains, and the average share of groups that took part in a step.
    size_t domains = 0, domainGroups = 0, separators = 0;
    double awakeShare = 1;
    int64_t gapSteps = 0;        // steps in which some junction was beyond its subgap region
    std::string domainsDeclined; // why another solver was used
};

class Simulation {
  private:
    // Preserve the existing class layout while retiring the unused selection.
    [[maybe_unused]] bool SLU = false;
    std::vector<double> x_, b_;
    // Workspaces survive steps and Newton/backtracking iterations.
    std::vector<double> trial_, candidate_, next_, residuals_, tolerances_, nextResiduals_;
    std::vector<size_t> retainedIndices_;
    SimulationOptions options_;
    SimulationStatistics statistics_;
    DrivenInductors driven_;
    std::vector<CompactJunction> compactJunctions_;
    std::vector<CompactResistor> compactResistors_;
    std::vector<ThermalJunction> thermalJunctions_;
    std::vector<int64_t> genericJunctions_, genericResistors_;
    void prepare_compact(Matrix& matrix, bool thermal = false);
    void sync_compact(Matrix& matrix);
    void handle_compact_junctions(Matrix& matrix, int64_t i);
    void handle_compact_resistors();
    int64_t             simSize_;
    JoSIM::AnalysisType atyp_;
    bool                minOut_;
    bool                needsLU_;
    bool                needsTR_ = true;
    bool                startup_;
    bool                capacitorIC_ = false;
    bool                longRunReference_ = false;
    std::vector<int64_t> nonlinearInductors_;
    int                 nonlinearRetries_ = 0;
    std::string         nonlinearFailure_;
    double              stepSize_, prstep_, prstart_;
    int64_t         simOK_;
    klu_l_symbolic* Symbolic_ = nullptr;
    klu_l_common    Common_{};
    klu_l_numeric*  Numeric_ = nullptr;

    bool initialize_capacitors(Matrix& mObj);
    void factorize(Matrix& mObj);
    bool solve_step(Matrix& mObj);
    bool run_blocks(Matrix& mObj);
    enum class DomainRun { NotUsed, Complete, StepTooLarge, Abandoned };
    DomainRun run_domains(Matrix& mObj);
    bool    domainsAllowed_ = true; // until an attempt had to be abandoned
    int64_t startup_steps() const;
    size_t  nextStored_ = 0; // position in results.storedSteps
    bool    storing_ = true; // the step at hand belongs to the stored ones
    void    select_step(int64_t step);
    void setup(Input& iObj, Matrix& mObj);
    void trans_sim(Matrix& mObj);
    void setup_b(Matrix& mObj, int64_t i, double step, double factor = 1);
    void reduce_step(Input& iObj, Matrix& mObj);
    void rebuild(Input& iObj, Matrix& mObj);

    void handle_cs(Matrix& mObj, double& step, const int64_t& i);
    void handle_resistors(Matrix& mObj, double& step);
    void handle_inductors(Matrix& mObj, double factor = 1);
    void handle_capacitors(Matrix& mObj);
    void handle_jj(Matrix& mObj, int64_t& i, double& step, double factor = 1);
    void handle_vs(Matrix& mObj, const int64_t& i, double& step, double factor = 1);
    void handle_ps(Matrix& mObj, const int64_t& i, double& step, double factor = 1);
    void handle_ccvs(Matrix& mObj);
    void handle_vccs(Matrix& mObj);
    void handle_tx(Matrix& mObj, const int64_t& i, double& step, double factor = 1);

  public:
    Results results;

    Simulation(Input& iObj, Matrix& mObj, SimulationOptions options = {});
    const SimulationStatistics& statistics() const { return statistics_; }
    // The CLI calls this once output histories are the only state it needs.
    // Library callers can continue to inspect solver-adjacent internals.
    void release_runtime_storage();
};
} // namespace JoSIM
#endif // JOSIM_SIMULATION_HPP
