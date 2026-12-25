// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#include <JoSIM/Input.hpp>
#include <JoSIM/Matrix.hpp>
#include <JoSIM/Output.hpp>
#include <JoSIM/Rng.hpp>
#include <JoSIM/Simulation.hpp>
#include <JoSIM/Transient.hpp>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
using namespace JoSIM;
namespace fs=std::filesystem;

void require(bool condition,const std::string& message) { if(!condition) {throw std::runtime_error(message);} }
void close(double a,double b,const std::string& label) {
    require(std::isfinite(a) && std::isfinite(b) && std::abs(a-b)<=1e-10+1e-8*std::max(std::abs(a),std::abs(b)),
            label+": "+std::to_string(a)+" versus "+std::to_string(b));
}
std::string format_amplitude(double value) {
    std::ostringstream stream;stream<<std::setprecision(17)<<value;return stream.str();
}
void close_amplitude(double a,double b,const std::string& label) {
    require(std::isfinite(a) && std::isfinite(b) && std::abs(a-b)<=1e-20+1e-8*std::max(std::abs(a),std::abs(b)),
            label+": "+format_amplitude(a)+" versus "+format_amplitude(b));
}
struct Run {
    Results results;
    SimulationStatistics stats;
    std::vector<double> state;
    double timestep;
    double nextNoise;
    std::vector<double> thermalAmplitudes;
};
Run run(const fs::path& file,SimulationOptions options,AnalysisType mode=AnalysisType::Phase,uint64_t seed=123) {
    Rng::start_run(seed);
    Input input(mode,0,true); input.parse_input(file.string()); Rng::start_run(seed);
    input.netlist.expand_maindesign(input.parameters);
    Transient::identify_simulation(input.controls,input.transSim,input.parameters);
    Matrix matrix;matrix.create_matrix(input);find_relevant_traces(input,matrix);
    Simulation simulation(input,matrix,options);
    std::vector<double> state;
    std::vector<double> thermalAmplitudes;
    for(const auto& component:matrix.components.devices) {
        std::visit([&](const auto& d) {
            using T=std::decay_t<decltype(d)>;
            if constexpr(std::is_same_v<T,JJ>) {
                for(double x:{d.pn1_,d.pn2_,d.pn3_,d.pn4_,d.phi0_,d.vn1_,d.vn2_,d.vn3_,d.vn4_,d.vn5_,d.vn6_,d.it_}) {state.push_back(x);}
                if(d.thermalNoise) {thermalAmplitudes.push_back(*d.spAmp_);thermalAmplitudes.push_back(d.thermalNoise->ampValues()[0]);}
            } else if constexpr(std::is_same_v<T,Resistor> || std::is_same_v<T,VoltageSource>) {
                for(double x:{d.pn1_,d.pn2_,d.pn3_,d.pn4_}) {state.push_back(x);}
                if constexpr(std::is_same_v<T,Resistor>) {
                    if(d.thermalNoise) {thermalAmplitudes.push_back(d.thermalNoise->ampValues()[0]);}
                }
            } else if constexpr(std::is_same_v<T,PhaseSource>) {
                state.push_back(d.pn1_);state.push_back(d.pn2_);
            } else if constexpr(std::is_same_v<T,Capacitor>) {
                for(double x:{d.pn1_,d.pn2_,d.pn3_,d.pn4_,d.pn5_,d.pn6_,d.pn7_}) { state.push_back(x); }
            } else if constexpr(std::is_same_v<T,TransmissionLine>) {
                for(double x:{d.n1_1_,d.n1_2_,d.n2_1_,d.n2_2_,d.nk_1_,d.nk_2_,
                              d.nk1_1_,d.nk1_2_,d.nk2_1_,d.nk2_2_}) { state.push_back(x); }
            }
        },component);
    }
    const auto nz=matrix.nz;matrix.create_nz();require(matrix.nz==nz,"Stale public matrix stamp");
    return {std::move(simulation.results),simulation.statistics(),std::move(state),input.transSim.tstep(),Rng::normal01_noise(),std::move(thermalAmplitudes)};
}
void histories(const std::vector<JoSIM::History>& a,
               const std::vector<JoSIM::History>& b,const std::string& label) {
    require(a.size()==b.size(),label+" history count");
    for(size_t k=0;k<a.size();++k) {
        require(a[k].has_value()==b[k].has_value(),label+" capture selection");
        if(!a[k]) {continue;}
        require(a[k]->size()==b[k]->size(),label+" sample count");
        for(size_t i=0;i<a[k]->size();++i) {close((*a[k])[i],(*b[k])[i],label+" unknown "+std::to_string(k)+" sample "+std::to_string(i));}
    }
}
void compare(const Run& a,const Run& b) {
    require(a.timestep==b.timestep && a.results.timeAxis==b.results.timeAxis,"Changed internal time grid");
    histories(a.results.xVector,b.results.xVector,"Unknown history");
    histories(a.results.sourceCurrents,b.results.sourceCurrents,"Source history");
    require(a.results.phaseBefore.size()==b.results.phaseBefore.size(),"Startup phase capture count");
    for(const auto& history:a.results.phaseBefore) {
        const auto& actual=b.results.phaseBefore.at(history.first);
        close(history.second[0],actual[0],"Startup phase -h");close(history.second[1],actual[1],"Startup phase -2h");
    }
    require(a.state.size()==b.state.size(),"Device state count");
    for(size_t k=0;k<a.state.size();++k) {close(a.state[k],b.state[k],"Device state");}
    require(a.nextNoise==b.nextNoise,"Changed Gaussian draw count or generator state");
    require(a.thermalAmplitudes.size()==b.thermalAmplitudes.size(),"Changed public final thermal amplitude count");
    for(size_t i=0;i<a.thermalAmplitudes.size();++i) {
        close_amplitude(a.thermalAmplitudes[i],b.thermalAmplitudes[i],
                        "Changed public final thermal amplitudes["+std::to_string(i)+"]");
    }
}
struct Temp {
    fs::path directory=fs::temp_directory_path()/("josim-block-regression-"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    Temp() {fs::create_directory(directory);}
    ~Temp() {std::error_code ec;fs::remove_all(directory,ec);}
    fs::path write(const std::string& name,const std::string& body) {auto file=directory/name;std::ofstream(file)<<body;return file;}
};
int main(int argc,char** argv) {
    try {
        require(argc==4,"Expected block, nodal and parallel-nodal fixtures");
        const SimulationOptions legacy{true,true,false,false};
        Temp temp;
        for(bool startup:{false,true}) {
            std::ifstream stream(argv[1]);std::string text((std::istreambuf_iterator<char>(stream)),{});
            if(!startup) {const auto at=text.find(".TRAN .05p 25p");require(at!=std::string::npos,"Missing timestep");text.replace(at,14,".TRAN .05p 25p DST");}
            auto file=temp.write(startup?"startup.cir":"no-startup.cir",text);
            const auto expected=run(file,legacy);
            for(unsigned workers:{1u,2u,4u}) {
                std::cerr<<"startup="<<startup<<" workers="<<workers<<"\n";
                const auto actual=run(file,{true,true,true,true,workers});
                require(actual.stats.directLayout && actual.stats.independentBlocks==4,"Four-block direct path was not exercised");
                require(actual.stats.workers==workers,"Worker count changed");compare(expected,actual);
                compare(actual,run(file,{true,true,true,true,workers}));
            }
            // A finite automatic-reduction horizon must fall back consistently
            // for coupled inductors once the stop time exceeds that horizon.
            SimulationOptions longRun{true,true,true,true,1};
            longRun.coupledReductionHorizon=1.0e-12;
            std::cerr<<"long-run horizon\n";compare(expected,run(file,longRun));
            std::cerr<<"serial layout\n"; compare(expected,run(file,{true,true,true,false}));
            // Disabling the driven reduction keeps the clock tree in one large
            // block. The detector must preserve those actual dependencies.
            std::cerr<<"unreduced layout\n"; compare(expected,run(file,{false,true,true,true,4}));
            // Voltage-mode dynamics retain the original implementation.
            std::cerr<<"voltage fallback\n"; const auto voltage=run(file,{true,true,true,true,4},AnalysisType::Voltage);
            require(!voltage.stats.directLayout,"Voltage-mode specialization was incorrectly enabled");
            compare(run(file,legacy,AnalysisType::Voltage),voltage);
        }
        // Exercise every new switch independently on a connected circuit
        // with actual SIMD groups and current/voltage reconstruction requests.
        const auto chainReference=run(argv[2],legacy);
        for(unsigned mask=0;mask<16;++mask) {
            SimulationOptions options{true,true,true,false,1,bool(mask&1),bool(mask&2),bool(mask&4),bool(mask&8),0};
            const auto actual=run(argv[2],options);
            require(actual.stats.directLayout,"Connected nodal fixture did not use direct runtime");
            if(mask&2) {require(actual.stats.condensedBlocks==1,"Connected fixture was not condensed");}
            if((mask&6)==6) {require(actual.stats.symmetricBlocks==1,"Connected fixture did not use LDL");}
            compare(chainReference,actual);
        }
        for(unsigned workers:{1u,2u,4u}) {
            SimulationOptions options{true,true,true,true,workers,true,true,true,true,0};
            const auto actual=run(argv[1],options);require(actual.stats.condensedBlocks==4,"Forced small-block reduction not exercised");
            compare(run(argv[1],legacy),actual);
        }
        const auto parallelReference=run(argv[3],legacy);
        for(unsigned workers:{1u,2u,4u}) {
            const auto actual=run(argv[3],{true,true,true,true,workers});
            require(actual.stats.condensedBlocks==4 && actual.stats.symmetricBlocks==4,"Parallel nodal/LDL path was not exercised");
            compare(parallelReference,actual);
        }
        const std::string model=".MODEL JM JJ(RTYPE=1 VG=2.8m DELV=.1m CAP=.07p R0=160 RN=16 ICRIT=.1m)\n";
        // A forced 6mV junction exceeds the phase-advance limit at .2ps. Only
        // that block requests a retry; all blocks must restart on its final grid.
        auto retry=temp.write("retry.cir",model+"V1 A 0 DC 6m\nB1 A 0 JM\nR2 B 0 10\nI2 0 B DC 1u\n.PRINT NODEP A\n.PRINT NODEP B\n.TRAN .2p 10p DST\n.END\n");
        std::cerr<<"retry\n"; const auto reference=run(retry,legacy), retried=run(retry,{true,true,true,true,2});
        require(retried.stats.directLayout && retried.stats.workers==2 && retried.timestep<.2e-12,"Global timestep retry was not exercised");
        compare(reference,retried);
        // Observation of an eliminated primary needs the general reconstruction.
        auto observed=temp.write("observed.cir","I1 0 P DC 100u\nLP P 0 20p\nLS A 0 30p\nK1 LP LS -.2\nR1 A 0 10\n.PRINT NODEP P\n.TRAN .1p 2p\n.END\n");
        std::cerr<<"primary fallback\n"; const auto primary=run(observed,{true,true,true,true,2});require(!primary.stats.directLayout,"Observed primary should use reconstruction fallback");compare(run(observed,legacy),primary);
        const auto stochastic=temp.write("stochastic.cir",
            "I1 0 A NOISE(1u 0 .1p)\nR1 A 0 10\n.PRINT NODEP A\n.TRAN .1p 2p\n.END\n");
        const auto stochasticActual=run(stochastic,{true,true,true,true,2});
        require(!stochasticActual.stats.directLayout,"Stochastic source did not fall back");
        compare(run(stochastic,legacy),stochasticActual);

        const auto initializedCap=temp.write("initialized-capacitor.cir",
            "R1 A 0 10\nC1 A 0 1p IC=1m\n.PRINT NODEV A\n.TRAN .1p 2p DST\n.END\n");
        const auto initializedActual=run(initializedCap,{true,true,true,true,2});
        require(!initializedActual.stats.directLayout,"Capacitor initial state did not fall back");
        compare(run(initializedCap,legacy),initializedActual);

        // The printed current of a coil depends on that of a second one, which is
        // not printed, and through it on that of a third.
        const auto coupledChain=temp.write("coupled-chain.cir",
            "I1 0 A PULSE(0 100u 1p 1p 1p 3p 10p)\nR1 A 0 10\nL1 A 0 2p\nL2 B 0 4p\nR2 B 0 5\nL3 C 0 3p\nR3 C 0 5\n"
            "K1 L1 L2 .3\nK2 L2 L3 -.4\n.PRINT DEVI L1\n.TRAN .1p 20p\n.END\n");
        for(bool symmetric:{false,true}) {
            const auto actual=run(coupledChain,{true,true,true,false,1,true,true,symmetric,true,0});
            require(actual.stats.condensedBlocks==1,"Coupled chain was not condensed");
            compare(run(coupledChain,legacy),actual);
        }

        // Include grounded, floating and reverse-oriented capacitors, and
        // compare reconstructed currents as well as all seven history slots.
        const auto capacitorFixture=temp.write("capacitor-reduction.cir",model+
            "I1 0 A PWL(0 0 1p 1u 10p 1u 11p 0)\n"
            "R1 A 0 20\nL1 A B 3p\nB1 B 0 JM\nR2 B 0 10\n"
            "C1 A 0 1p\nC2 A B .25p\nC3 0 B .3p\n"
            ".PRINT NODEV A\n.PRINT NODEP B\n.PRINT DEVI C1\n.PRINT DEVI C2\n.PRINT DEVI C3\n"
            ".TRAN .1p 40p\n.END\n");
        const auto capacitorReference=run(capacitorFixture,legacy);
        const auto fullBlock=run(capacitorFixture,{true,true,true,false,1,true,false});
        require(fullBlock.stats.directLayout && fullBlock.stats.condensedBlocks==0,
                "Uncondensed block did not handle capacitors");
        compare(capacitorReference,fullBlock);
        for(bool symmetric:{false,true}) {
            SimulationOptions options{true,true,true,false,1,true,true,symmetric,true,0};
            const auto actual=run(capacitorFixture,options);
            require(actual.stats.condensedBlocks==1 && actual.stats.solverUnknowns==2,
                    "Capacitors did not reduce to the two nodal unknowns");
            if(symmetric) { require(actual.stats.symmetricBlocks==1,"Reduced capacitor solve did not use LDL"); }
            compare(capacitorReference,actual);
        }

        // The ports must share a worker even when coupled only by history.
        // Exercise a one-sample delay and preserve all port-current captures.
        // Retain a DC bias through the final relative residual check.
        const auto lineFixture=temp.write("line-reduction.cir",model+
            "I1 0 A PWL(0 0 1p 5u 4p 5u 5p 1u)\n"
            "T1 A 0 0 B TD=.1p Z0=5\nT2 B C D 0 TD=.43p Z0=9\n"
            "R1 A 0 12\nR2 B 0 20\nR3 C 0 15\nR4 D 0 11\nB1 D 0 JM\n"
            ".PRINT NODEV A\n.PRINT NODEV D\n.PRINT DEVI T1\n.PRINT DEVI T2\n"
            ".TRAN .1p 20p\n.END\n");
        const auto lineReference=run(lineFixture,legacy);
        for(unsigned mask:{0u,1u,3u}) {
            SimulationOptions options{true,true,true,true,2,true,bool(mask&1),bool(mask&2),true,0};
            const auto actual=run(lineFixture,options);
            require(actual.stats.directLayout && actual.stats.independentBlocks==1 && actual.stats.workers==1,
                    "Delayed transmission-line ports did not use one direct block");
            if(mask&1) {
                require(actual.stats.condensedBlocks==1 && actual.stats.solverUnknowns==4,
                        "Transmission lines did not reduce to four nodal unknowns");
            }
            if(mask&2) { require(actual.stats.symmetricBlocks==1,"Reduced line solve did not use LDL"); }
            compare(lineReference,actual);
        }
        // Thermal currents preserve model/sampling semantics while retaining
        // the compact/nodal path for one connected circuit. Check every stored
        // unknown, public history and the next global Gaussian draw.
        std::ifstream thermalStream(argv[2]);
        const std::string chain((std::istreambuf_iterator<char>(thermalStream)),{});
        for(int selection:{1,2,3}) {
            std::istringstream lines(chain);std::string line,body;
            while(std::getline(lines,line)) {
                if(!line.empty() && ((line[0]=='B' && (selection&1)) || (line[0]=='R' && (selection&2)))) {
                    line+=" TEMP=4.2";
                    if(line.rfind("B0 ",0)==0) {line+=" NEB=1e11";}
                }
                body+=line+'\n';
            }
            auto thermal=temp.write("thermal-chain.cir",body);
            for(uint64_t seed:{42u,43u,123u}) {
                const auto expected=run(thermal,legacy,AnalysisType::Phase,seed);
                for(unsigned mask:{0u,2u,6u,14u}) {
                    SimulationOptions options{true,true,true,true,4,true,bool(mask&2),bool(mask&4),bool(mask&8),0};
                    const auto actual=run(thermal,options,AnalysisType::Phase,seed);
                    require(actual.stats.directLayout && actual.stats.workers==1,"Thermal single-block runtime not exercised");
                    require(actual.stats.compactJunctions==8 && actual.stats.compactResistors==8,"Thermal devices not compact");
                    compare(expected,actual);
                }
            }
            if(selection==3) {
                auto normal=body;normal.replace(normal.find("RTYPE=1"),7,"RTYPE=0");
                auto file=temp.write("thermal-rtype0.cir",normal);
                compare(run(file,legacy),run(file,{true,true,true,false,1}));
                const auto voltage=run(thermal,{true,true,true,false,1},AnalysisType::Voltage);
                require(!voltage.stats.directLayout,"Thermal voltage mode should remain general");
                compare(run(thermal,legacy,AnalysisType::Voltage),voltage);
            }
        }
        auto thermalResistor=temp.write("thermal-resistor.cir","I1 0 A DC 1u\nR1 A 0 10 TEMP=4.2\n.PRINT NODEP A\n.TRAN .1p 2p DST\n.END\n");
        const auto thermalResistorActual=run(thermalResistor,{true,true,true,false,1});
        require(thermalResistorActual.stats.directLayout,"Noisy resistor should use direct runtime");
        compare(run(thermalResistor,legacy),thermalResistorActual);
        auto noisyIslands=temp.write("thermal-islands.cir",model+"B1 A 0 JM TEMP=4.2\nR1 A 0 10 TEMP=4.2\nI1 0 A DC 100u\nB2 B 0 JM TEMP=4.2\nR2 B 0 10 TEMP=4.2\nI2 0 B DC 100u\n.PRINT NODEP A\n.PRINT NODEP B\n.TRAN .1p 2p DST\n.END\n");
        const auto islands=run(noisyIslands,{true,true,true,true,4});
        require(!islands.stats.directLayout,"Independent thermal blocks must preserve the global RNG order");
        compare(run(noisyIslands,legacy),islands);
        auto noisyRetry=temp.write("thermal-retry.cir",model+"V1 A 0 DC 6m\nB1 A 0 JM TEMP=4.2\nR1 A 0 10 TEMP=4.2\n.PRINT DEVP B1\n.PRINT DEVI V1\n.TRAN .2p 10p DST\n.END\n");
        const auto thermalRetry=run(noisyRetry,{true,true,true,false,1});
        require(thermalRetry.stats.directLayout && thermalRetry.timestep<.2e-12,"Thermal grid retry was not exercised");
        compare(run(noisyRetry,legacy),thermalRetry);
        auto equal=temp.write("equal-terminals.cir",model+"I1 0 A DC 1u\nR1 A 0 10\nB1 A A JM\nI2 0 B DC 1u\nR2 B 0 20\n.PRINT NODEP A\n.PRINT NODEP B\n.TRAN .1p 2p DST\n.END\n");
        const auto equalActual=run(equal,{true,true,true,true,2});
        require(equalActual.stats.directLayout && equalActual.stats.independentBlocks==2,"Cancelled matrix entries lost a history dependency");
        compare(run(equal,legacy),equalActual);
        // Weak grounding makes the symmetric pivots unsuitable; keep the
        // original KLU system rather than silently accepting an unstable LDL.
        auto weak=temp.write("weak.cir","R1 A 0 1e10\nR2 A B .001\nI1 0 B DC 1e-20\n.PRINT NODEP A\n.PRINT NODEP B\n.TRAN .1p 2p DST\n.END\n");
        const auto weakActual=run(weak,{true,true,true,false,1,true,true,true,true,0});
        require(weakActual.stats.symmetricFallbacks>0 && weakActual.stats.condensedBlocks==0,"Weak-matrix fallback not exercised");
        compare(run(weak,legacy),weakActual);
        // A worker failure must propagate after all threads are joined, without
        // std::terminate or an output object being created from partial traces.
        auto failure=temp.write("failure.cir","I1 0 A DC 1e300\nR1 A 0 1e100\nI2 0 B DC 1u\nR2 B 0 10\n.PRINT NODEP A\n.PRINT NODEP B\n.TRAN .1p 2p DST\n.END\n");
        bool rejected=false;
        try {run(failure,{true,true,true,true,2});}catch(const std::runtime_error& e) {rejected=std::string(e.what()).find("Non-finite solution")!=std::string::npos;}
        require(rejected,"Worker failure did not propagate");
        std::cout<<"Block runtime: layout, 1/2/4 workers, startup, sources, switching, retry, fallback and failure checks passed\n";
    }catch(const std::exception& error) {std::cerr<<error.what()<<'\n';return 1;}
}
