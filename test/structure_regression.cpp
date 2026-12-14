// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#include <JoSIM/Input.hpp>
#include <JoSIM/Matrix.hpp>
#include <JoSIM/Rng.hpp>
#include <JoSIM/Simulation.hpp>
#include <JoSIM/Transient.hpp>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>

using namespace JoSIM;

void close(double a, double b, const std::string& label) {
    if (!std::isfinite(a) || !std::isfinite(b) || std::abs(a-b) > 1e-10 + 1e-8*std::max(std::abs(a),std::abs(b))) {
        throw std::runtime_error(label + ": " + std::to_string(a) + " vs " + std::to_string(b));
    }
}

void algebra(AnalysisType mode) {
    Input input(mode,0,true);
    input.transSim.tstep(1e-13); input.transSim.tstop(1e-12); input.transSim.startup(false);
    input.netlist.expNetlist = {
        {{"I1","0","P","DC","100U"},{}}, {{"I2","Q","0","DC","20U"},{}},
        {{"I3","0","T","DC","30U"},{}}, {{"I4","0","U","DC","40U"},{}},
        {{"L1","P","Q","30P"},{}}, {{"L2","0","Q","40P"},{}},
        {{"L3","T","0","20P"},{}}, {{"L4","U","Q","25P"},{}}, {{"LS","S","0","100P"},{}},
        {{"R1","S","0","10"},{}}, {{"K1","L1","LS","-.2"},{}}, {{"K2","L3","L2",".1"},{}}};
    Matrix matrix; matrix.create_matrix(input);
    std::vector<size_t> requested(matrix.branchIndex); std::iota(requested.begin(),requested.end(),0);
    DrivenInductors reduced; reduced.build(matrix,requested,true);
    if (!reduced.active() || reduced.branches()!=4 || reduced.rp.size()-1 != matrix.branchIndex-8) {
        throw std::runtime_error("Expected four driven branches and eight eliminated unknowns");
    }
    for (int iteration=0; iteration<12; ++iteration) {
        std::vector<double> b(matrix.branchIndex), full, actual;
        for (size_t k=0;k<b.size();++k) { b[k]=((iteration+3)*(k+5)%17-8.0)*(k<matrix.nm.size()?1e-5:1e-2); }
        full=b; actual=b;
        klu_l_common common; klu_l_defaults(&common);
        auto* symbolic=klu_l_analyze(matrix.branchIndex,matrix.rp.data(),matrix.ci.data(),&common);
        auto* numeric=klu_l_factor(matrix.rp.data(),matrix.ci.data(),matrix.nz.data(),symbolic,&common);
        if (!numeric || !klu_l_tsolve(symbolic,numeric,matrix.branchIndex,1,full.data(),&common)) {
            throw std::runtime_error("Full reference solve failed");
        }
        klu_l_free_numeric(&numeric,&common); klu_l_free_symbolic(&symbolic,&common);
        reduced.project(b,actual);
        symbolic=klu_l_analyze(reduced.rp.size()-1,reduced.rp.data(),reduced.ci.data(),&common);
        numeric=klu_l_factor(reduced.rp.data(),reduced.ci.data(),reduced.nz.data(),symbolic,&common);
        if (!numeric || !klu_l_tsolve(symbolic,numeric,reduced.rp.size()-1,1,reduced.rhs.data(),&common)) {
            throw std::runtime_error("Reduced solve failed");
        }
        klu_l_free_numeric(&numeric,&common); klu_l_free_symbolic(&symbolic,&common);
        reduced.expand(b,actual);
        for (size_t k=0;k<full.size();++k) { close(actual[k],full[k],"Reconstructed full solution"); }
        for (int64_t row=0;row<matrix.branchIndex;++row) {
            double residual=-b[row], magnitude=std::abs(b[row]);
            for (auto k=matrix.rp[row]; k<matrix.rp[row+1]; ++k) {
                const double product=matrix.nz[k]*actual[matrix.ci[k]];
                residual+=product; magnitude+=std::abs(product);
            }
            if (std::abs(residual)>1e-12*magnitude+1e-14) {
                throw std::runtime_error("Reconstructed solution violates original matrix row");
            }
        }
    }
    // A resistive load invalidates the P/Q tree. A second ground path invalidates T.
    input.netlist.expNetlist.push_back({{"RLOAD","P","0","1K"},{}});
    input.netlist.expNetlist.push_back({{"LPAR","T","0","21P"},{}});
    Matrix loaded; loaded.create_matrix(input);
    requested.resize(loaded.branchIndex); std::iota(requested.begin(),requested.end(),0);
    reduced.build(loaded,requested,true);
    if (reduced.active()) { throw std::runtime_error("Loaded/cyclic clock network was reduced"); }
}

struct Run { Results results; SimulationStatistics statistics; std::vector<double> state; };
Run run(const std::string& file, AnalysisType mode, SimulationOptions options) {
    Rng::start_run(123);
    Input input(mode,0,true); input.parse_input(file); Rng::start_run(123); input.netlist.expand_maindesign(input.parameters);
    Transient::identify_simulation(input.controls,input.transSim,input.parameters);
    Matrix matrix; matrix.create_matrix(input); find_relevant_traces(input,matrix);
    Simulation sim(input,matrix,options);
    // Public device histories and stamps remain coherent after compact execution.
    std::vector<double> state;
    for(auto index:matrix.components.junctionIndices) {
        const auto& d=std::get<JJ>(matrix.components.devices[index]);
        for(double v:{d.pn1_,d.pn2_,d.pn3_,d.pn4_,d.phi0_,d.vn1_,d.vn2_,d.vn3_,d.vn4_,d.vn5_,d.vn6_,d.it_}) {
            state.push_back(v);
        }
    }
    for(auto index:matrix.components.resistorIndices) {
        const auto& d=std::get<Resistor>(matrix.components.devices[index]);
        for(double v:{d.pn1_,d.pn2_,d.pn3_,d.pn4_}) { state.push_back(v); }
    }
    const auto numeric=matrix.nz; matrix.create_nz();
    if(numeric!=matrix.nz) { throw std::runtime_error("Public matrix has a stale device stamp"); }
    return {std::move(sim.results),sim.statistics(),std::move(state)};
}

void compare(const Run& a,const Run& b,const std::string& label) {
    if (a.results.timeAxis!=b.results.timeAxis || a.results.xVector.size()!=b.results.xVector.size()) {
        throw std::runtime_error(label+": changed time grid/unknown count");
    }
    for(size_t i=0;i<a.results.xVector.size();++i) {
        const auto& x=a.results.xVector[i]; const auto& y=b.results.xVector[i];
        if(x.has_value()!=y.has_value() || (x && x->size()!=y->size())) {
            throw std::runtime_error(label+": changed trace capture");
        }
        if(x) { for(size_t k=0;k<x->size();++k) { close((*x)[k],(*y)[k],label+" sample "+std::to_string(k)); } }
    }
    if(a.state.size()!=b.state.size()) { throw std::runtime_error("Changed cold-state layout"); }
    for(size_t k=0;k<a.state.size();++k) { close(a.state[k],b.state[k],label+" device history"); }
}

int main(int argc,char**argv) {
    try {
        algebra(AnalysisType::Phase); algebra(AnalysisType::Voltage);
        for(int fixture=1;fixture<argc;++fixture) {
            for(auto mode:{AnalysisType::Voltage,AnalysisType::Phase}) {
                if (std::filesystem::path(argv[fixture]).filename() == "driven_clock_initial.cir") {
                    // This deck contradicts the existing zero-current initializer.
                    // Preserve its rejection rather than silently overriding ICs.
                    std::string diagnostic;
                    for (auto options : {SimulationOptions{false,false}, SimulationOptions{true,false},
                                         SimulationOptions{false,true}, SimulationOptions{true,true}}) {
                        bool rejected = false;
                        try { run(argv[fixture],mode,options); }
                        catch (const std::runtime_error& error) {
                            rejected = true;
                            if (diagnostic.empty()) { diagnostic = error.what(); }
                            if (diagnostic != error.what() || diagnostic.find("Capacitor IC:") == std::string::npos) {
                                throw std::runtime_error("Incompatible IC rejection changed");
                            }
                        }
                        if (!rejected) { throw std::runtime_error("Incompatible IC was silently accepted"); }
                    }
                    continue;
                }
                const auto reference=run(argv[fixture],mode,{false,false});
                for(auto options:{SimulationOptions{true,false},SimulationOptions{false,true},SimulationOptions{true,true}}) {
                    compare(reference,run(argv[fixture],mode,options),argv[fixture]);
                }
            }
        }
    } catch(const std::exception& e) { std::cerr<<e.what()<<'\n';return 1; }
}
