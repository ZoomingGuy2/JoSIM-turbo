// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#include <JoSIM/Input.hpp>
#include <JoSIM/Matrix.hpp>
#include <JoSIM/Rng.hpp>
#include <JoSIM/Simulation.hpp>
#include <JoSIM/Transient.hpp>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

// Linker wrappers exercise the production recovery path without adding test
// switches or counters to the simulator's public API.
namespace {
enum class Policy { Reuse, FailRefactor, PoorGrowth };
Policy policy = Policy::Reuse;
int factors = 0, refactors = 0;
bool pendingFallback = false;
}
extern "C" {
klu_l_numeric* __real_klu_l_factor(SuiteSparse_long*, SuiteSparse_long*, double*, klu_l_symbolic*, klu_l_common*);
int __real_klu_l_refactor(SuiteSparse_long*, SuiteSparse_long*, double*, klu_l_symbolic*, klu_l_numeric*, klu_l_common*);
int __real_klu_l_rgrowth(SuiteSparse_long*, SuiteSparse_long*, double*, klu_l_symbolic*, klu_l_numeric*, klu_l_common*);
klu_l_numeric* __wrap_klu_l_factor(SuiteSparse_long* rp, SuiteSparse_long* ci, double* nz, klu_l_symbolic* s, klu_l_common* c) {
    ++factors;
    pendingFallback = false;
    return __real_klu_l_factor(rp, ci, nz, s, c);
}
int __wrap_klu_l_refactor(SuiteSparse_long* rp, SuiteSparse_long* ci, double* nz, klu_l_symbolic* s, klu_l_numeric* n, klu_l_common* c) {
    if (pendingFallback) { throw std::runtime_error("Missing fresh factorization before next update"); }
    ++refactors;
    if (policy == Policy::FailRefactor) { pendingFallback = true; return 0; }
    return __real_klu_l_refactor(rp, ci, nz, s, n, c);
}
int __wrap_klu_l_rgrowth(SuiteSparse_long* rp, SuiteSparse_long* ci, double* nz, klu_l_symbolic* s, klu_l_numeric* n, klu_l_common* c) {
    const auto status = __real_klu_l_rgrowth(rp, ci, nz, s, n, c);
    if (policy == Policy::PoorGrowth) { c->rgrowth = 0; pendingFallback = true; }
    return status;
}
}

JoSIM::Results run(const std::string& file, JoSIM::AnalysisType mode, Policy selected) {
    policy = selected;
    factors = refactors = 0;
    pendingFallback = false;
    JoSIM::Rng::start_run(123);
    JoSIM::Input input(mode, 0, true);
    input.parse_input(file);
    input.netlist.expand_maindesign(input.parameters);
    JoSIM::Transient::identify_simulation(input.controls, input.transSim, input.parameters);
    JoSIM::Matrix matrix;
    matrix.create_matrix(input);
    JoSIM::find_relevant_traces(input, matrix);
    JoSIM::Simulation simulation(input, matrix);
    if (!refactors) { throw std::runtime_error("Fixture did not exercise numeric updates"); }
    if (selected == Policy::Reuse && factors >= refactors + 1) {
        throw std::runtime_error("All refactorizations fell back; reuse was not exercised");
    }
    if (selected != Policy::Reuse && (pendingFallback || factors < refactors + 1)) {
        throw std::runtime_error("An unsuccessful/poor refactorization did not get fresh factors: " + file
                + " factors=" + std::to_string(factors) + " refactors=" + std::to_string(refactors));
    }
    // Incremental patches must agree with a full rebuild after all transitions.
    const auto patched = matrix.nz;
    matrix.create_nz();
    if (matrix.nz != patched) { throw std::runtime_error("Stale numeric coefficient after simulation"); }
    return std::move(simulation.results);
}

int main(int argc, char** argv) {
    try {
        for (int fixture = 1; fixture < argc; ++fixture) {
            for (auto mode : {JoSIM::AnalysisType::Voltage, JoSIM::AnalysisType::Phase}) {
                const auto expected = run(argv[fixture], mode, Policy::Reuse);
                for (auto selected : {Policy::FailRefactor, Policy::PoorGrowth}) {
                    const auto actual = run(argv[fixture], mode, selected);
                    if (expected.timeAxis != actual.timeAxis || expected.xVector.size() != actual.xVector.size()) {
                        throw std::runtime_error("Recovery changed the time grid or trace selection");
                    }
                    for (size_t i = 0; i < expected.xVector.size(); ++i) {
                        const auto& a = expected.xVector[i];
                        const auto& b = actual.xVector[i];
                        if (a.has_value() != b.has_value() || (a && a->size() != b->size())) {
                            throw std::runtime_error("Recovery changed retained histories");
                        }
                        if (!a) { continue; }
                        for (size_t j = 0; j < a->size(); ++j) {
                            if (!std::isfinite((*b)[j]) || std::abs((*a)[j] - (*b)[j]) > 1e-10 + 1e-8*std::abs((*a)[j])) {
                                throw std::runtime_error("Recovery changed the waveform beyond tolerance");
                            }
                        }
                    }
                }
            }
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
