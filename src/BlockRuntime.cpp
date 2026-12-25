// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#include "BlockJunction.hpp"
#include "CapacitorHistory.hpp"
#include "StableFactor.hpp"
#include "JoSIM/Simulation.hpp"
#include "JoSIM/Constants.hpp"
#include "JoSIM/NodalReduction.hpp"
#include "JoSIM/NumericChecks.hpp"
#include "JoSIM/ProgressBar.hpp"
#include "JoSIM/SymmetricSolve.hpp"
#include "JoSIM/SymbolicCache.hpp"
#include "JoSIM/VectorMath.hpp"
#include <algorithm>
#include <atomic>
#include <cfenv>
#include <cmath>
#include <cstring>
#include <map>
#include <exception>
#include <initializer_list>
#include <iostream>
#include <numeric>
#include <thread>
#include <limits>
#ifdef __linux__
#include <sched.h>
#endif

#ifdef _MSC_VER
#define JOSIM_BLOCK_NOINLINE __declspec(noinline)
#else
#define JOSIM_BLOCK_NOINLINE __attribute__((noinline))
#endif

using namespace JoSIM;

namespace {
struct Solver {
    klu_l_common common{};
    klu_l_symbolic* symbolic = nullptr;
    klu_l_numeric* numeric = nullptr;
    std::shared_ptr<detail::SymbolicLease> symbolicOwner;
    std::vector<int64_t> patternRows,patternColumns;
    explicit Solver(bool tune) { klu_l_defaults(&common);common.btf=tune?0:1; }
    ~Solver() {
        klu_l_free_numeric(&numeric, &common);
    }
    Solver(const Solver&) = delete;
    Solver& operator=(const Solver&) = delete;
    [[noreturn]] void fail() const {
        Errors::simulation_errors(common.status == KLU_SINGULAR ? SimulationErrors::MATRIX_SINGULAR
                                                                : SimulationErrors::SOLVER_FAILURE,
                                  "Block solver status " + std::to_string(common.status));
    }
    void factor(std::vector<int64_t>& rp, std::vector<int64_t>& ci, std::vector<double>& nz) {
        if(patternRows!=rp || patternColumns!=ci) {
            klu_l_free_numeric(&numeric,&common);symbolic=nullptr;symbolicOwner.reset();
            patternRows=rp;patternColumns=ci;
        }
        if (!symbolic) { symbolicOwner=detail::cached_symbolic(rp,ci,common);symbolic=symbolicOwner?&symbolicOwner->value:nullptr; }
        if (!symbolic) { fail(); }
        if (numeric && klu_l_refactor(rp.data(), ci.data(), nz.data(), symbolic, numeric, &common)
            && klu_l_rgrowth(rp.data(), ci.data(), nz.data(), symbolic, numeric, &common)
            && std::isfinite(common.rgrowth) && common.rgrowth >= 1e-3
            && klu_l_rcond(symbolic, numeric, &common)
            && std::isfinite(common.rcond) && common.rcond >= 1e-12) { return; }
        klu_l_free_numeric(&numeric, &common);
        numeric = detail::factor_stable(rp, ci, nz, symbolic, common);
        if (!numeric) { fail(); }
    }
};
struct ResistorState { size_t original; CompactResistor d; };
#ifdef JOSIM_AVX2_DEVICES
struct ResistorPacket {
    std::array<int32_t,4> positive,negative,current;
    std::array<double,4> pn2;
    detail::FourLaneRead positiveRead,negativeRead;
    bool currentContiguous=false;

    __attribute__((target("avx2")))
    void stamp(const double* x,double* rhs) {
        const auto phase=_mm256_sub_pd(detail::read_four(x,positive,positiveRead),
                                       detail::read_four(x,negative,negativeRead));
        const auto previous=_mm256_loadu_pd(pn2.data());
        const auto values=_mm256_sub_pd(_mm256_mul_pd(_mm256_set1_pd(4.0/3.0),phase),
                                       _mm256_mul_pd(_mm256_set1_pd(1.0/3.0),previous));
        _mm256_storeu_pd(pn2.data(),phase);
        if (currentContiguous) {
            _mm256_storeu_pd(rhs+current[0],values);
        } else {
            alignas(32) double lanes[4];
            _mm256_store_pd(lanes,values);
            for (size_t lane=0;lane<4;++lane) { rhs[current[lane]]=lanes[lane]; }
        }
    }
};
#endif
struct CapacitorState {
    size_t device, positive, negative, current;
    double pn1_, pn2_, pn3_, pn4_, pn5_, pn6_, pn7_;
};
#ifdef JOSIM_AVX2_DEVICES
struct CapacitorPacket {
    std::array<int32_t,4> positive,negative,current;
    std::array<double,4> pn2,pn3,pn4;
    detail::FourLaneRead positiveRead,negativeRead;
    bool currentContiguous=false;
    __attribute__((target("avx2")))
    void stamp(const double* x,double* rhs) {
        const auto phase=_mm256_sub_pd(detail::read_four(x,positive,positiveRead),
                                       detail::read_four(x,negative,negativeRead));
        const auto old2=_mm256_loadu_pd(pn2.data());
        const auto old3=_mm256_loadu_pd(pn3.data());
        const auto old4=_mm256_loadu_pd(pn4.data());
        const auto alpha=_mm256_set1_pd(8.0/3.0);
        const auto beta=_mm256_set1_pd(22.0/9.0);
        const auto gamma=_mm256_set1_pd(8.0/9.0);
        const auto delta=_mm256_set1_pd(1.0/9.0);
        auto value=_mm256_sub_pd(_mm256_mul_pd(alpha,phase),_mm256_mul_pd(beta,old2));
        value=_mm256_add_pd(value,_mm256_mul_pd(gamma,old3));
        value=_mm256_sub_pd(value,_mm256_mul_pd(delta,old4));
        _mm256_storeu_pd(pn4.data(),old3);
        _mm256_storeu_pd(pn3.data(),old2);
        _mm256_storeu_pd(pn2.data(),phase);
        if (currentContiguous) {
            _mm256_storeu_pd(rhs+current[0],value);
        } else {
            alignas(32) double results[4];
            _mm256_store_pd(results,value);
            for (size_t lane=0;lane<4;++lane) { rhs[current[lane]]=results[lane]; }
        }
    }
};
#endif
struct LinePort {
    size_t row,positiveNode,negativeNode;

    double phase(const double* x,size_t ground) const {
        if (positiveNode!=ground) {
            return negativeNode==ground ? x[positiveNode] : x[positiveNode]-x[negativeNode];
        }
        return negativeNode==ground ? 0.0 : -x[negativeNode];
    }
};
struct LineState {
    using Wave = std::array<double,2>;
    size_t device;
    std::array<LinePort, 2> ports;
    int64_t delay;
    double delaySteps;
    bool fractional;
    bool subStep;
    double currentScale;
    double n1_1_, n1_2_, n2_1_, n2_2_;
    double nk_1_, nk_2_, nk1_1_, nk1_2_, nk2_1_, nk2_2_;
    void stamp(int64_t sample,const double* x,double* rhs,size_t ground,
               Wave* outgoing,const Wave* incoming,bool lastLaunch) {
        if (sample > 0) {
            const auto previous=static_cast<size_t>(sample-1);
            const double phase1=ports[0].phase(x,ground),phase2=ports[1].phase(x,ground);
            if (lastLaunch) {
                nk_1_=phase1; nk_2_=phase2;
                if (previous>=1) { nk1_1_=n1_1_; nk1_2_=n1_2_; }
                if (previous>=2) { nk2_1_=n2_1_; nk2_2_=n2_2_; }
            }
            if (outgoing) {
                // Substitute the line equation for the solved port current:
                // Z' I + phi - history = 2 phi - 2 history - incoming.  The
                // old slot content is the incoming wave of the previous step.
                auto& wave=*outgoing;
                const double incoming0=wave[1];
                const double incoming1=wave[0];
                const double history0=(4.0/3.0)*n1_1_-(1.0/3.0)*n2_1_;
                const double history1=(4.0/3.0)*n1_2_-(1.0/3.0)*n2_2_;
                wave[0]=2.0*phase1-2.0*history0-incoming0;
                wave[1]=2.0*phase2-2.0*history1-incoming1;
            }
            n2_1_=n1_1_; n2_2_=n1_2_;
            n1_1_=phase1; n1_2_=phase2;
        }
        double first=(4.0/3.0)*n1_1_-(1.0/3.0)*n2_1_;
        double second=(4.0/3.0)*n1_2_-(1.0/3.0)*n2_2_;
        if (incoming) {
            first+=(*incoming)[1];
            second+=(*incoming)[0];
        }
        rhs[ports[0].row]=first;
        rhs[ports[1].row]=second;
    }

    void stamp_fractional(int64_t sample,const double* x,double* rhs,size_t ground,
                          Wave* outgoing,const Wave* incoming,const Wave* newer,
                          Wave* phaseSlot=nullptr) {
        if (sample <= 0) {
            rhs[ports[0].row]=(4.0/3.0)*n1_1_-(1.0/3.0)*n2_1_;
            rhs[ports[1].row]=(4.0/3.0)*n1_2_-(1.0/3.0)*n2_2_;
            return;
        }
        const double phase1=ports[0].phase(x,ground);
        const double phase2=ports[1].phase(x,ground);
        if (phaseSlot) {
            (*phaseSlot)[0]=phase1;
            (*phaseSlot)[1]=phase2;
        }
        const double previous1=(4.0/3.0)*n1_1_-(1.0/3.0)*n2_1_;
        const double previous2=(4.0/3.0)*n1_2_-(1.0/3.0)*n2_2_;
        const double target=static_cast<double>(sample-1)-delaySteps;
        double new0=0.0,new1=0.0;
        if (subStep) {
            if (target >= 0.0) {
                const double alpha=delaySteps;
                const double beta=1.0-alpha;
                const double old0=outgoing?(*outgoing)[0]:0.0;
                const double old1=outgoing?(*outgoing)[1]:0.0;
                const double u0=2.0*phase1-2.0*previous1-alpha*old1;
                const double u1=2.0*phase2-2.0*previous2-alpha*old0;
                const double denominator=1.0-beta*beta;
                new0=(u0-beta*u1)/denominator;
                new1=(u1-beta*u0)/denominator;
            } else {
                new0=2.0*phase1-2.0*previous1;
                new1=2.0*phase2-2.0*previous2;
            }
        } else if (target >= 0.0) {
            const double alpha=delaySteps-std::floor(delaySteps);
            const double old0=outgoing?(*outgoing)[0]:0.0;
            const double old1=outgoing?(*outgoing)[1]:0.0;
            const double in0=incoming?(*incoming)[0]:0.0;
            const double in1=incoming?(*incoming)[1]:0.0;
            new0=2.0*phase1-2.0*previous1-(alpha*old1+(1.0-alpha)*in1);
            new1=2.0*phase2-2.0*previous2-(alpha*old0+(1.0-alpha)*in0);
        } else {
            new0=2.0*phase1-2.0*previous1;
            new1=2.0*phase2-2.0*previous2;
        }
        if (outgoing) {
            (*outgoing)[0]=new0;
            (*outgoing)[1]=new1;
        }
        n2_1_=n1_1_; n2_2_=n1_2_;
        n1_1_=phase1; n1_2_=phase2;
        const double history1=(4.0/3.0)*n1_1_-(1.0/3.0)*n2_1_;
        const double history2=(4.0/3.0)*n1_2_-(1.0/3.0)*n2_2_;
        if (subStep) {
            const double alpha=delaySteps;
            const double beta=1.0-alpha;
            const double denominator=1.0-beta*beta;
            rhs[ports[0].row]=history1+(alpha/denominator)*(new1+beta*new0);
            rhs[ports[1].row]=history2+(alpha/denominator)*(new0+beta*new1);
        } else {
            double incoming0=0.0,incoming1=0.0;
            if (sample>=delay && incoming) {
                const double alpha=delaySteps-std::floor(delaySteps);
                incoming0=alpha*(*incoming)[1]+(1.0-alpha)*(newer?(*newer)[1]:0.0);
                incoming1=alpha*(*incoming)[0]+(1.0-alpha)*(newer?(*newer)[0]:0.0);
            }
            rhs[ports[0].row]=history1+incoming0;
            rhs[ports[1].row]=history2+incoming1;
        }
    }

};
struct LineGroup {
    size_t begin,end,next=0;
    int64_t delay;
    bool hasFractional=false;
    std::vector<LineState::Wave> waves;
    std::vector<LineState::Wave> phases;

    void stamp(int64_t sample,int64_t samples,LineState* lines,const double* x,double* rhs,size_t ground) {
        if (!hasFractional) {
            const auto count=end-begin;
            auto* outgoing=sample>0 && !waves.empty() ? waves.data()+next*count : nullptr;
            if (outgoing && ++next==static_cast<size_t>(delay)) { next=0; }
            const auto* incoming=sample>=delay && !waves.empty() ? waves.data()+next*count : nullptr;
            const bool lastLaunch=sample==samples-delay;
            for(size_t k=0;k<count;++k) {
                lines[begin+k].stamp(sample,x,rhs,ground,
                    outgoing?outgoing+k:nullptr,incoming?incoming+k:nullptr,lastLaunch);
            }
            return;
        }
        // Lines with equal delay advance together. Adjacent entries in the
        // ring hold different lines at the same time, so each step streams them.
        const auto count=end-begin;
        auto* outgoing=sample>0 && !waves.empty() ? waves.data()+next*count : nullptr;
        if (outgoing && ++next==static_cast<size_t>(delay)) { next=0; }
        const auto* incoming=sample>=delay && !waves.empty() ? waves.data()+next*count : nullptr;
        LineState::Wave* newer=nullptr;
        if (!waves.empty() && delay>0) {
            newer=waves.data()+((next+1)%static_cast<size_t>(delay))*count;
        }
        const bool phaseHistory=!phases.empty();
        const bool storePhases=phaseHistory && sample>0 && sample>=samples-delay-2;
        LineState::Wave* phaseSlot=storePhases
            ? phases.data()+static_cast<size_t>((sample-1)%(delay+2))*count : nullptr;
        const bool lastLaunch=sample==samples-delay;
        for(size_t k=0;k<count;++k) {
            auto& line=lines[begin+k];
            if (line.fractional) {
                line.stamp_fractional(sample,x,rhs,ground,
                    outgoing?outgoing+k:nullptr,incoming?incoming+k:nullptr,
                    newer?newer+k:nullptr,phaseSlot?phaseSlot+k:nullptr);
            } else {
                line.stamp(sample,x,rhs,ground,
                    outgoing?outgoing+k:nullptr,incoming?incoming+k:nullptr,lastLaunch);
            }
        }
        if (phaseHistory && sample==samples-1) {
            const size_t phaseDelay=static_cast<size_t>(delay+2);
            for(size_t k=0;k<count;++k) {
                auto& line=lines[begin+k];
                if (!line.fractional || line.subStep) { continue; }
                const double position=static_cast<double>(samples-1)-line.delaySteps;
                if (position<0.0) { continue; }
                const auto phaseAt=[&](size_t port,int64_t index) {
                    if (index<0) { return 0.0; }
                    return phases[(static_cast<size_t>(index)%phaseDelay)*count+k][port];
                };
                const auto interpolate=[&](size_t port,double at) {
                    if (at<0.0) { return 0.0; }
                    const auto index=static_cast<int64_t>(std::floor(at));
                    const double fraction=at-static_cast<double>(index);
                    if (fraction==0.0) { return phaseAt(port,index); }
                    return (1.0-fraction)*phaseAt(port,index)+fraction*phaseAt(port,index+1);
                };
                line.nk_1_=interpolate(0,position);
                line.nk_2_=interpolate(1,position);
                if (position>=1.0) {
                    line.nk1_1_=interpolate(0,position-1.0);
                    line.nk1_2_=interpolate(1,position-1.0);
                }
                if (position>=2.0) {
                    line.nk2_1_=interpolate(0,position-2.0);
                    line.nk2_2_=interpolate(1,position-2.0);
                }
            }
        }
    }
};
struct Voltage {
    size_t device, positive, negative, current, source;
    double pn1, pn2, pn3, pn4, nextPhase=0.0;
};
#ifdef JOSIM_AVX2_DEVICES
struct VoltagePacket {
    std::array<int32_t,4> positive,negative,current,sourceIndex;
    std::array<double,4> pn2,nextPhase;
    detail::FourLaneRead sourceRead;
    bool currentContiguous=false;
    __attribute__((target("avx2")))
    void stamp(const double* x,const double* sourceValues,double* rhs,double scale) {
        (void)x;
        const auto phase=_mm256_loadu_pd(nextPhase.data());
        const auto source=detail::read_four(sourceValues,sourceIndex,sourceRead);
        const auto prev2=_mm256_loadu_pd(pn2.data());
        auto value=_mm256_add_pd(_mm256_mul_pd(_mm256_set1_pd(scale),source),
                                 _mm256_mul_pd(_mm256_set1_pd(4.0/3.0),phase));
        value=_mm256_sub_pd(value,_mm256_mul_pd(_mm256_set1_pd(1.0/3.0),prev2));
        _mm256_storeu_pd(nextPhase.data(),value);
        _mm256_storeu_pd(pn2.data(),phase);
        if (currentContiguous) {
            _mm256_storeu_pd(rhs+current[0],value);
        } else {
            alignas(32) double lanes[4];
            _mm256_store_pd(lanes,value);
            for (size_t lane=0;lane<4;++lane) { rhs[current[lane]]=lanes[lane]; }
        }
    }
};
#endif
#ifdef JOSIM_AVX2_DEVICES
__attribute__((target("avx2")))
inline void advance_resistor_packets(ResistorPacket* packets,size_t count,const double* x,double* rhs) {
    for(size_t k=0;k<count;++k) { packets[k].stamp(x,rhs); }
}
__attribute__((target("avx2")))
inline void advance_capacitor_packets(CapacitorPacket* packets,size_t count,const double* x,double* rhs) {
    for(size_t k=0;k<count;++k) { packets[k].stamp(x,rhs); }
}
__attribute__((target("avx2")))
inline void advance_voltage_packets(VoltagePacket* packets,size_t count,const double* x,const double* sourceValues,
                                    double* rhs,double scale) {
    for(size_t k=0;k<count;++k) { packets[k].stamp(x,sourceValues,rhs,scale); }
}
#endif
struct Phase { size_t device, current, source; double pn1, pn2; };
struct Injection { size_t row, source; double coefficient; };
struct Capture { size_t original, local; std::vector<double>* history; };
struct Before { size_t original, local; std::array<double, 2> history{}; };
struct SourceCapture { size_t local; std::vector<double>* history; };
// How many steps all blocks have done together.
struct Progress {
    ProgressBar bar;
    std::atomic<int64_t> done{0};
    void add(int64_t steps) { bar.update(static_cast<float>(done.fetch_add(steps,std::memory_order_relaxed)+steps)); }
};
struct Block {
    std::vector<int64_t> rp{0}, ci, original;
    std::vector<double> nz, x, rhs;
    std::vector<uint8_t> kinds;
    std::vector<detail::Junction> junctions;
    std::vector<ResistorState> resistors;
    std::vector<CapacitorState> capacitors;
    std::vector<LineState> lines;
    std::vector<Voltage> voltages;
    std::vector<Phase> phases;
    std::vector<Injection> injections;
    std::vector<Capture> captures;
    std::vector<Before> before;
    std::vector<Function> sources;
    std::vector<size_t> sourceOriginal;
    std::vector<double> sourceValues;
    std::vector<SourceCapture> sourceCaptures;
    bool retry = false;
    bool condensed=false,symmetricUsed=false;
    size_t solveDimension=0,symmetricFallbacks=0,vectorized=0,nodalFallbacks=0;
    std::exception_ptr error;

    bool quiescent_startup() const {
        const auto zero=[](std::initializer_list<double> values) {
            return std::all_of(values.begin(),values.end(),[](double value) { return value==0.0; });
        };
        return std::fegetround()==FE_TONEAREST
            && std::all_of(sources.begin(),sources.end(),[](const Function& source) { return source.zero_before_start(); })
            && std::all_of(junctions.begin(),junctions.end(),[&](const detail::Junction& junction) {
                const auto& d=junction.d;
                return !d.thermal && (!d.variableResistance || (d.lower>0 && d.stamp==d.subgap))
                    && zero({d.offset,d.pn1,d.pn2,d.pn3,d.pn4,d.phi0,d.vn1,d.vn2,d.vn3,d.vn4,d.vn5,d.vn6,d.it,d.predicted});
            })
            && std::all_of(resistors.begin(),resistors.end(),[&](const ResistorState& resistor) {
                const auto& d=resistor.d;
                return !d.thermal && zero({d.pn1,d.pn2,d.pn3,d.pn4});
            })
            && std::all_of(capacitors.begin(),capacitors.end(),[&](const CapacitorState& d) {
                return zero({d.pn1_,d.pn2_,d.pn3_,d.pn4_,d.pn5_,d.pn6_,d.pn7_});
            })
            && std::all_of(lines.begin(),lines.end(),[&](const LineState& d) {
                return zero({d.n1_1_,d.n1_2_,d.n2_1_,d.n2_2_,d.nk_1_,d.nk_2_,d.nk1_1_,d.nk1_2_,d.nk2_1_,d.nk2_2_});
            })
            && std::all_of(voltages.begin(),voltages.end(),[&](const Voltage& d) {
                return zero({d.pn1,d.pn2,d.pn3,d.pn4,d.nextPhase});
            })
            && std::all_of(phases.begin(),phases.end(),[&](const Phase& d) { return zero({d.pn1,d.pn2}); });
    }

    JOSIM_BLOCK_NOINLINE
    static bool prepare_junction_scalar(detail::Junction& junction,
                                        const double* x,double* rhs,double* nz,
                                        double advance,bool checkAdvance,bool keepColdHistory,
                                        bool condensed,size_t originalSize,
                                        Function::NoiseInterpolation& interpolation,
                                        bool& changed,bool& retry) {
        auto& d = junction.d;
        const double newPn1 = x[d.positive] - x[d.negative];
        // Reduced blocks do not retain the junction-voltage variable; form it
        // from the phase recurrence. Uncondensed blocks solve it directly,
        // keeping compact trajectories stock-matching on small circuits.
        double newVn1;
        if(condensed) {
            newVn1 = (newPn1 - ((4.0 / 3.0) * d.pn2 - (1.0 / 3.0) * d.pn3)) * (1.0 / advance);
        } else {
            newVn1 = x[d.variable];
        }
        const double v0 = (5.0 / 2.0) * newVn1 - 2.0 * d.vn2 + (1.0 / 2.0) * d.vn3;
        const double phi0 = (4.0 / 3.0) * newPn1 - (1.0 / 3.0) * d.pn2 + advance * v0;
        // Match the packet kernel: a rejected timestep must leave the state
        // untouched before the caller retries with a smaller step.
        if (checkAdvance && std::abs(phi0 - newPn1) > 0.20 * Constants::TWO_PI) {
            retry = true; return false;
        }
        d.pn1=newPn1;
        d.vn1=newVn1;
        d.predicted=v0;
        d.phi0=phi0;
        rhs[d.variable] = (4.0 / 3.0) * newPn1 - (1.0 / 3.0) * d.pn2;
        if(keepColdHistory) {
            if(condensed) { d.pn4=d.pn3; }
            else { d.pn4=d.pn3; d.pn3=d.pn2; }
            d.vn6=d.vn5;d.vn5=d.vn4;d.vn4=d.vn3;
        }
        if(condensed) { d.pn3=d.pn2; }
        d.pn2=d.pn1;d.vn3=d.vn2;
        int noiseRegion=0;
        if (d.variableResistance) {
            double stamp;
            if (std::abs(v0) < d.lower) { stamp = d.subgap; d.it = 0.0; }
            else if (std::abs(v0) < d.upper) {
                stamp = d.transition;
                noiseRegion=1;
                d.it = v0 < 0 ? -d.transitionCurrent : d.transitionCurrent;
            } else { stamp = d.normal; d.it = 0.0;noiseRegion=2; }
            if (stamp != d.stamp) { d.stamp = stamp; nz[junction.coefficient] = stamp; changed = true; }
        }
        if (d.thermal) {
            // Match the general kernel: select this step's active
            // conductance before taking exactly one thermal sample.
            // Keep the original Function cursor and global draw order.
            auto& source=*d.thermal;
            *source.amplitude=noiseRegion==0 ? source.subgap :
                (noiseRegion==1 ? source.transition : source.normal);
            if (source.publicAmplitude) { *source.publicAmplitude=*source.amplitude; }
            const double noise=source.function->thermal_value(interpolation);
            if (d.positive<originalSize) { rhs[d.positive]-=noise; }
            if (d.negative<originalSize) { rhs[d.negative]+=noise; }
        }
        return true;
    }

    // stored: the steps that the captures hold, in ascending order; empty for all of them.
    void run(double h, int64_t samples, int64_t startup,const SimulationOptions& options,const std::vector<int64_t>& stored,Progress* progress) {
        size_t nextStored=0;
        Solver solver(options.tuneKlu && original.size()>=16),nodalKlu(options.tuneKlu && original.size()>=16);
        detail::NodalReduction reduction;
        detail::SymmetricSolve symmetric;
        std::vector<bool> needed(original.size(),false);
        const auto require=[&](size_t index) { if(index<needed.size()) { needed[index]=true; } };
        for(const auto& j:junctions) { require(j.d.positive);require(j.d.negative); }
        for(const auto& r:resistors) { require(r.d.positive);require(r.d.negative); }
        for(const auto& capacitor:capacitors) { require(capacitor.positive);require(capacitor.negative); }
        for (const auto& line:lines) {
            for (const auto& port:line.ports) { require(port.positiveNode);require(port.negativeNode); }
        }
        for(const auto& capture:captures) { require(capture.local); }
        for(const auto& capture:before) { require(capture.local); }
        std::vector<bool> rhsWritten(original.size(),false),accumulated(original.size(),false);
        const auto stamp_row=[&](size_t index) { if(index<rhsWritten.size()) { rhsWritten[index]=true; } };
        const auto add_row=[&](size_t index) {
            if(index<rhsWritten.size()) { rhsWritten[index]=true;accumulated[index]=true; }
        };
        for(const auto& j:junctions) {
            stamp_row(j.d.variable);stamp_row(j.d.current);
            if(j.d.thermal) { add_row(j.d.positive);add_row(j.d.negative); }
        }
        for(const auto& r:resistors) {
            stamp_row(r.d.current);
            if(r.d.thermal) { add_row(r.d.positive);add_row(r.d.negative); }
        }
        for(const auto& capacitor:capacitors) { stamp_row(capacitor.current); }
        for(const auto& line:lines) {
            for(const auto& port:line.ports) { stamp_row(port.row); }
        }
        for(const auto& v:voltages) { stamp_row(v.current); }
        for(const auto& p:phases) { stamp_row(p.current); }
        std::vector<size_t> injectionsPerRow(original.size());
        for (const auto& injection:injections) { ++injectionsPerRow[injection.row]; }
        std::vector<Injection> directInjections,additiveInjections;
        for (const auto& injection:injections) {
            if (injectionsPerRow[injection.row]==1 && !rhsWritten[injection.row]) {
                directInjections.push_back(injection);
                rhsWritten[injection.row]=true;
                continue;
            }
            additiveInjections.push_back(injection);
            add_row(injection.row);
        }
        std::vector<size_t> clearBeforeStamp;
        for(size_t row=0;row<accumulated.size();++row) {
            if(accumulated[row]) { clearBeforeStamp.push_back(row); }
        }
        struct SharedHistory { size_t junction,resistor;int64_t from,to; };
        std::vector<SharedHistory> sharedHistories;
        std::vector<size_t> ownResistors;
        if(!resistors.empty()) {
            std::map<std::pair<int64_t,int64_t>,size_t> terminalPairs;
            for(size_t k=0;k<junctions.size();++k) {
                const auto& d=junctions[k].d;
                if(!d.thermal && !accumulated[d.variable]) { terminalPairs.try_emplace({d.positive,d.negative},k); }
            }
            const auto same_bits=[](const double& a,const double& b) { return std::memcmp(&a,&b,sizeof(double))==0; };
            for(size_t k=0;k<resistors.size();++k) {
                const auto& r=resistors[k].d;
                const auto found=terminalPairs.find({r.positive,r.negative});
                if(!r.thermal && found!=terminalPairs.end()) {
                    const auto& j=junctions[found->second].d;
                    if(same_bits(j.pn1,r.pn1) && same_bits(j.pn2,r.pn2)
                        && same_bits(j.pn3,r.pn3) && same_bits(j.pn4,r.pn4)) {
                        sharedHistories.push_back({found->second,k,j.variable,r.current});
                        continue;
                    }
                }
                ownResistors.push_back(k);
            }
        }
        std::vector<size_t> rhsAliases;
        if (!sharedHistories.empty()) {
            rhsAliases.resize(original.size());
            std::iota(rhsAliases.begin(),rhsAliases.end(),0);
            for (const auto& share:sharedHistories) { rhsAliases[share.to]=share.from; }
        }
        bool rejectReduction=false;
        // Sub-step line delays add current-sample cross terms. The resulting
        // reduced matrix stays symmetric, but its symbolic LDL fill can exceed
        // the denser guard, so keep the reduction and solve it with KLU rather
        // than discarding the reduction and solving the full system.
        const bool hasSubStepLines=std::any_of(lines.begin(),lines.end(),[](const LineState& line) { return line.subStep; });
        size_t solves=0;
        const auto refactor=[&] {
            solves=0;
            const bool eligible=!rejectReduction && options.condenseNodes && original.size()>=options.minNodalUnknowns;
            const bool tryAlgebraic=options.symmetricSolve && original.size()>=512;
            condensed=eligible && reduction.build(rp,ci,nz,kinds,needed,rhsWritten,tryAlgebraic,rhsAliases,options.reduceCoupledInductors);
            if (eligible && tryAlgebraic && !condensed) {
                condensed=reduction.build(rp,ci,nz,kinds,needed,rhsWritten,false,rhsAliases,options.reduceCoupledInductors);
            }
            solveDimension=condensed?reduction.size():original.size();
            symmetricUsed=false;
            if(condensed && solveDimension==0) { return; }
            if(condensed && options.symmetricSolve && !hasSubStepLines) {
                symmetricUsed=symmetric.factor(reduction.rp,reduction.ci,reduction.nz);
                if (!symmetricUsed && reduction.algebraicNodes()) {
                    condensed=reduction.build(rp,ci,nz,kinds,needed,rhsWritten,false,rhsAliases,options.reduceCoupledInductors);
                    solveDimension=condensed?reduction.size():original.size();
                    if (condensed && !solveDimension) { return; }
                    symmetricUsed=condensed && symmetric.factor(reduction.rp,reduction.ci,reduction.nz);
                }
                if(symmetricUsed) { symmetric.pack_projection(reduction); }
                if(!symmetricUsed) {
                    ++symmetricFallbacks;++nodalFallbacks;
                    rejectReduction=true;condensed=false;solveDimension=original.size();
                }
            }
            if(!symmetricUsed) {
                if(condensed) { nodalKlu.factor(reduction.rp,reduction.ci,reduction.nz); }
                else { solver.factor(rp,ci,nz); }
            }
        };
        refactor();
        std::vector<double> angles(junctions.size()),sines(junctions.size()),unmodified,fullUnmodified;
        const bool lean=options.vectorJunctions && junctions.size()>=4;
        const bool vectors=lean && detail::vector_sine_available();
        vectorized=vectors?(junctions.size()/4)*4:0;
        for(auto& junction:junctions) {
            junction.cap1=(2.0*junction.d.capacitance)/h;
            junction.cap2=junction.d.capacitance/(2.0*h);
        }

        bool packetsActive=false;
        std::vector<size_t> scalarJunctions;
#ifdef JOSIM_AVX2_DEVICES
        std::vector<detail::JunctionPacket> packedJunctions;
        std::vector<detail::JunctionModel> junctionModels;
        std::vector<ResistorPacket> packedResistors;
        std::vector<CapacitorPacket> packedCapacitors;
        std::vector<VoltagePacket> packedVoltages;
        if(vectors && original.size()<static_cast<size_t>(std::numeric_limits<int32_t>::max())
            && junctions.size()<static_cast<size_t>(std::numeric_limits<int32_t>::max())
            && std::none_of(junctions.begin(),junctions.end(),[](const detail::Junction& j) { return j.d.thermal; })) {
            packedJunctions.reserve(junctions.size()/4);
            std::map<std::array<double,12>,size_t> modelIndex;
            std::vector<std::vector<size_t>> modelGroups;
            for(size_t k=0;k<junctions.size();++k) {
                const auto& junction=junctions[k];
                const auto& d=junction.d;
                std::array<double,12> key{d.critical,d.harmonic,d.offset,junction.cap1,junction.cap2,
                    d.lower,d.upper,d.transitionCurrent,d.subgap,d.transition,d.normal,
                    d.variableResistance?1.0:0.0};
                const auto found=modelIndex.find(key);
                size_t model;
                if(found==modelIndex.end()) {
                    model=junctionModels.size();
                    modelIndex.emplace(key,model);
                    junctionModels.push_back({d.critical,d.harmonic,d.offset,junction.cap1,junction.cap2,
                        d.lower,d.upper,d.transitionCurrent,d.subgap,d.transition,d.normal,d.variableResistance});
                    modelGroups.emplace_back();
                } else { model=found->second; }
                modelGroups[model].push_back(k);
            }
            for(size_t model=0;model<modelGroups.size();++model) {
                const auto& group=modelGroups[model];
                size_t i=0;
                for(;i+4<=group.size();i+=4) {
                    std::array<const detail::Junction*,4> sources{
                        &junctions[group[i]],&junctions[group[i+1]],&junctions[group[i+2]],&junctions[group[i+3]]};
                    std::array<int32_t,4> sourceIndices{
                        static_cast<int32_t>(group[i]),static_cast<int32_t>(group[i+1]),
                        static_cast<int32_t>(group[i+2]),static_cast<int32_t>(group[i+3])};
                    packedJunctions.emplace_back(sources,junctionModels[model],static_cast<int32_t>(model),sourceIndices);
                }
                for(;i<group.size();++i) { scalarJunctions.push_back(group[i]); }
            }
        }
        if(packedJunctions.empty()) {
            scalarJunctions.resize(junctions.size());
            std::iota(scalarJunctions.begin(),scalarJunctions.end(),size_t{0});
        }
        std::stable_sort(packedJunctions.begin(),packedJunctions.end(),
            [](const detail::JunctionPacket& a,const detail::JunctionPacket& b) {
                return a.source[0]<b.source[0];
            });
        std::sort(scalarJunctions.begin(),scalarJunctions.end());
        vectorized=packedJunctions.size()*4;

        if (vectors && original.size()<static_cast<size_t>(std::numeric_limits<int32_t>::max())
            && std::none_of(ownResistors.begin(),ownResistors.end(),[&](size_t i) { return resistors[i].d.thermal; })) {
            packedResistors.reserve(ownResistors.size()/4);
            for (size_t k=0;k+4<=ownResistors.size();k+=4) {
                ResistorPacket packet;
                for (size_t lane=0;lane<4;++lane) {
                    const auto& d=resistors[ownResistors[k+lane]].d;
                    packet.positive[lane]=d.positive; packet.negative[lane]=d.negative; packet.current[lane]=d.current;
                    packet.pn2[lane]=d.pn2;
                }
                packet.positiveRead=detail::read_layout(packet.positive);
                packet.negativeRead=detail::read_layout(packet.negative);
                packet.currentContiguous=packet.current[1]==packet.current[0]+1
                    && packet.current[2]==packet.current[0]+2 && packet.current[3]==packet.current[0]+3;
                packedResistors.push_back(packet);
            }
        }
        if (vectors && original.size()<static_cast<size_t>(std::numeric_limits<int32_t>::max())) {
            packedCapacitors.reserve(capacitors.size()/4);
            for (size_t k=0;k+4<=capacitors.size();k+=4) {
                CapacitorPacket packet;
                for (size_t lane=0;lane<4;++lane) {
                    const auto& c=capacitors[k+lane];
                    packet.positive[lane]=static_cast<int32_t>(c.positive);
                    packet.negative[lane]=static_cast<int32_t>(c.negative);
                    packet.current[lane]=static_cast<int32_t>(c.current);
                    packet.pn2[lane]=c.pn2_; packet.pn3[lane]=c.pn3_; packet.pn4[lane]=c.pn4_;
                }
                packet.positiveRead=detail::read_layout(packet.positive);
                packet.negativeRead=detail::read_layout(packet.negative);
                packet.currentContiguous=packet.current[1]==packet.current[0]+1
                    && packet.current[2]==packet.current[0]+2 && packet.current[3]==packet.current[0]+3;
                packedCapacitors.push_back(packet);
            }
        }
        if (vectors && original.size()<static_cast<size_t>(std::numeric_limits<int32_t>::max())) {
            packedVoltages.reserve(voltages.size()/4);
            for (size_t k=0;k+4<=voltages.size();k+=4) {
                VoltagePacket packet;
                for (size_t lane=0;lane<4;++lane) {
                    const auto& v=voltages[k+lane];
                    packet.positive[lane]=static_cast<int32_t>(v.positive);
                    packet.negative[lane]=static_cast<int32_t>(v.negative);
                    packet.current[lane]=static_cast<int32_t>(v.current);
                    packet.sourceIndex[lane]=static_cast<int32_t>(v.source);
                    packet.pn2[lane]=v.pn2;
                    packet.nextPhase[lane]=v.nextPhase;
                }
                packet.sourceRead=detail::read_layout(packet.sourceIndex);
                packet.currentContiguous=packet.current[1]==packet.current[0]+1
                    && packet.current[2]==packet.current[0]+2 && packet.current[3]==packet.current[0]+3;
                packedVoltages.push_back(packet);
            }
        }
        const size_t packedResistorCount=packedResistors.size()*4;
        const size_t packedCapacitorCount=packedCapacitors.size()*4;
        const size_t packedVoltageCount=packedVoltages.size()*4;
        packetsActive=samples>5 && (!packedJunctions.empty() || !packedResistors.empty()
            || !packedCapacitors.empty() || !packedVoltages.empty());
#else
        const size_t packedResistorCount=0;
        const size_t packedCapacitorCount=0;
        const size_t packedVoltageCount=0;
#endif
        const double advance = (1.0 / Constants::SIGMA) * ((2.0 * h) / 3.0);
        const double voltageScale = (2.0 * h) / (3.0 * Constants::SIGMA);
        std::stable_sort(lines.begin(),lines.end(),[](const LineState& a,const LineState& b) { return a.delay<b.delay; });
        std::vector<LineGroup> lineGroups;
        for(size_t begin=0;begin<lines.size();) {
            const auto delay=lines[begin].delay;
            size_t end=begin+1;
            while(end<lines.size() && lines[end].delay==delay) { ++end; }
            auto& group=lineGroups.emplace_back(LineGroup{begin,end,0,delay,false,{}, {}});
            const auto count=end-begin;
            if(delay<samples) {
                if(static_cast<size_t>(delay)>group.waves.max_size()/count) {
                    throw std::length_error("Transmission-line delay storage");
                }
                group.waves.resize(static_cast<size_t>(delay)*count);
            }
            group.hasFractional=std::any_of(lines.begin()+begin,lines.begin()+end,
                [](const LineState& line) { return line.fractional; });
            const bool needsPhaseHistory=std::any_of(lines.begin()+begin,lines.begin()+end,
                [](const LineState& line) { return line.fractional && !line.subStep; });
            // A line whose delay outlasts the run never reads its phase history.
            if(needsPhaseHistory && delay<samples) {
                const auto phaseDelay=static_cast<size_t>(delay+2);
                if(phaseDelay>group.phases.max_size()/count) {
                    throw std::length_error("Transmission-line phase history storage");
                }
                group.phases.resize(phaseDelay*count);
            }
            begin=end;
        }
        std::vector<size_t> varyingSources;
        std::vector<double> sourceEnd(sources.size());
        for (size_t k=0;k<sources.size();++k) {
            sourceEnd[k]=sources[k].constant_after().value_or(std::numeric_limits<double>::infinity());
            varyingSources.push_back(k);
        }
        std::sort(varyingSources.begin(),varyingSources.end(),[&](size_t a,size_t b) {
            return sourceEnd[a]>sourceEnd[b];
        });
        // A row driven only by one settled source keeps its RHS stamp until
        // the full solver clears the buffer or a fresh simulation starts.
        std::sort(directInjections.begin(),directInjections.end(),[&](const Injection& a,const Injection& b) {
            return sourceEnd[a.source]>sourceEnd[b.source];
        });
        size_t varyingInjections=directInjections.size();
        // With zero histories and forcing the homogeneous system stays at zero.
        // Count the skipped steps when scheduling periodic solver checks.
        const bool skipStartup=startup>0 && quiescent_startup();
        if (skipStartup) { solves=static_cast<size_t>(startup); }
        for (int64_t i=skipStartup?0:-startup; i<samples; ++i) {
            if (progress && i>0 && i%256==0) { progress->add(256); }
            // In the condensed path the stamps stay in this vector.
            // Assignment rows overwrite their entries and untouched rows stay zero.
            if(condensed) {
                for(const size_t row:clearBeforeStamp) { rhs[row]=0.0; }
            } else { std::fill(rhs.begin(),rhs.end(),0.0); }
            const double time=i*h;
            for (auto k:varyingSources) { sourceValues[k]=sources[k].value(time); }
            while (!varyingSources.empty() && time>=sourceEnd[varyingSources.back()]) {
                varyingSources.pop_back();
            }
            bool changed = false;
            Function::NoiseInterpolation interpolation{i*h};
            const bool checkAdvance = (double)i / (double)samples > 0.01;
            // These older slots are public final-state diagnostics only. Five
            // final updates recover them exactly, including very short runs.
            const bool keepColdHistory=!lean || i>=samples-5;
#ifdef JOSIM_AVX2_DEVICES
            if (packetsActive && keepColdHistory) {
                for (size_t packet=0;packet<packedJunctions.size();++packet) {
                    packedJunctions[packet].unpack(junctions.data());
                }
                for (size_t packet=0;packet<packedResistors.size();++packet) {
                    for (size_t lane=0;lane<4;++lane) {
                        resistors[ownResistors[packet*4+lane]].d.pn2=packedResistors[packet].pn2[lane];
                    }
                }
                for (size_t packet=0;packet<packedCapacitors.size();++packet) {
                    for (size_t lane=0;lane<4;++lane) {
                        auto& c=capacitors[packet*4+lane];
                        c.pn2_=packedCapacitors[packet].pn2[lane];
                        c.pn3_=packedCapacitors[packet].pn3[lane];
                        c.pn4_=packedCapacitors[packet].pn4[lane];
                    }
                }
                for (size_t packet=0;packet<packedVoltages.size();++packet) {
                    for (size_t lane=0;lane<4;++lane) {
                        auto& v=voltages[packet*4+lane];
                        v.pn2=packedVoltages[packet].pn2[lane];
                        v.nextPhase=packedVoltages[packet].nextPhase[lane];
                    }
                }
                packetsActive=false;
            }
#endif
            const size_t activePackedResistorCount=packetsActive?packedResistorCount:0;
            const size_t activePackedCapacitorCount=packetsActive?packedCapacitorCount:0;
            const size_t activePackedVoltageCount=packetsActive?packedVoltageCount:0;
            const auto prepare=[&](detail::Junction& junction) {
                return prepare_junction_scalar(junction,x.data(),rhs.data(),nz.data(),
                    advance,checkAdvance,keepColdHistory,condensed,original.size(),
                    interpolation,changed,retry);
            };
            const auto finish=[&](detail::Junction& junction,double sine) {
                auto& d=junction.d;
                const double supercurrent=d.critical*(d.harmonic*sine);
                const double cap1=lean?junction.cap1:((2.0*d.capacitance)/h);
                const double cap2=lean?junction.cap2:(d.capacitance/(2.0*h));
                rhs[d.current]=d.stamp*(supercurrent-cap1*d.vn1+cap2*d.vn2+d.it);
                d.vn2=d.vn1;
            };
            if(lean) {
#if defined(JOSIM_AVX2_DEVICES) && defined(JOSIM_HAVE_VECTOR_SINE)
                if (packetsActive && !packedJunctions.empty()
                    && !detail::advance_junction_packets(packedJunctions.data(),packedJunctions.size(),
                        x.data(),rhs.data(),nz.data(),advance,checkAdvance,changed,condensed,junctionModels.data())) {
                    retry=true;return;
                }
#endif
                if (packetsActive) {
                    for(size_t q=0;q<scalarJunctions.size();++q) {
                        auto& junction=junctions[scalarJunctions[q]];
                        if(!prepare(junction)) { return; }
                        angles[q]=junction.d.phi0-junction.d.offset;
                    }
                    if (!scalarJunctions.empty()) {
                        detail::sine_batch(angles.data(),sines.data(),scalarJunctions.size(),vectors);
                    }
                    for(size_t q=0;q<scalarJunctions.size();++q) {
                        finish(junctions[scalarJunctions[q]],sines[q]);
                    }
                } else {
                    for(size_t k=0;k<junctions.size();++k) {
                        auto& junction=junctions[k];if(!prepare(junction)) { return; }
                        angles[k]=junction.d.phi0-junction.d.offset;
                    }
                    if (!junctions.empty()) {
                        detail::sine_batch(angles.data(),sines.data(),junctions.size(),vectors);
                    }
                    for(size_t k=0;k<junctions.size();++k) { finish(junctions[k],sines[k]); }
                }
            } else {
                for(auto& junction:junctions) {
                    if(!prepare(junction)) { return; }
                    finish(junction,std::sin(junction.d.phi0-junction.d.offset));
                }
            }
            if(changed) { refactor(); }
            for (const auto& injection : additiveInjections) {
                rhs[injection.row] += injection.coefficient * sourceValues[injection.source];
            }
            const size_t updateCount=condensed?varyingInjections:directInjections.size();
            for (size_t k=0;k<updateCount;++k) {
                const auto& injection=directInjections[k];
                rhs[injection.row]=0.0+injection.coefficient*sourceValues[injection.source];
            }
            while (varyingInjections && time>=sourceEnd[directInjections[varyingInjections-1].source]) {
                --varyingInjections;
            }
#ifdef JOSIM_AVX2_DEVICES
            if (packetsActive) {
                advance_resistor_packets(packedResistors.data(),packedResistors.size(),x.data(),rhs.data());
            }
#endif
            for(size_t k=activePackedResistorCount;k<ownResistors.size();++k) {
                auto& d=resistors[ownResistors[k]].d;
                if (d.thermal) {
                    const double noise=d.thermal->thermal_value(interpolation);
                    if (d.positive<original.size()) { rhs[d.positive]-=noise; }
                    if (d.negative<original.size()) { rhs[d.negative]+=noise; }
                }
                d.pn1 = x[d.positive] - x[d.negative];
                rhs[d.current] = (4.0 / 3.0) * d.pn1 - (1.0 / 3.0) * d.pn2;
                if(keepColdHistory) { d.pn4=d.pn3;d.pn3=d.pn2; }
                d.pn2=d.pn1;
            }
            const auto ground=original.size();
#ifdef JOSIM_AVX2_DEVICES
            if (packetsActive) {
                advance_capacitor_packets(packedCapacitors.data(),packedCapacitors.size(),x.data(),rhs.data());
            }
#endif
            for(size_t capacitorIndex=activePackedCapacitorCount;capacitorIndex<capacitors.size();++capacitorIndex) {
                auto& capacitor=capacitors[capacitorIndex];
                const auto positive=capacitor.positive;
                const auto negative=capacitor.negative;
                double phase=0.0;
                if(positive!=ground) {
                    phase=negative==ground?x[positive]:x[positive]-x[negative];
                } else if(negative!=ground) {
                    phase=-x[negative];
                }
                rhs[capacitor.current]=detail::stamp_phase_capacitor(capacitor,phase);
            }
#ifdef JOSIM_AVX2_DEVICES
            if (packetsActive) {
                advance_voltage_packets(packedVoltages.data(),packedVoltages.size(),x.data(),sourceValues.data(),rhs.data(),voltageScale);
            }
#endif
            for (size_t voltageIndex=activePackedVoltageCount;voltageIndex<voltages.size();++voltageIndex) {
                auto& d=voltages[voltageIndex];
                const double phase = d.nextPhase;
                const double value = voltageScale * sourceValues[d.source]
                                  + (4.0 / 3.0) * phase - (1.0 / 3.0) * d.pn2;
                d.pn1 = phase;
                rhs[d.current] = value;
                d.nextPhase = value;
                d.pn4 = d.pn3; d.pn3 = d.pn2; d.pn2 = d.pn1;
            }
            for (auto& d : phases) {
                const double phase = sourceValues[d.source];
                rhs[d.current] = phase; d.pn2 = d.pn1; d.pn1 = phase;
            }
            for (auto& group:lineGroups) { group.stamp(i,samples,lines.data(),x.data(),rhs.data(),ground); }
            const bool checkOriginal=condensed && (solves<4 || solves%256==0 || i==samples-1);
            if (!condensed || checkOriginal) {
                for(const auto& share:sharedHistories) { rhs[share.to]=rhs[share.from]; }
            }
            if(checkOriginal) { fullUnmodified=rhs; }
            bool finiteSolution=false;
            if(condensed) {
                const bool checkSymmetric=solves<4 || solves%256==0;
                const std::vector<double>* permuted=nullptr;
                if(symmetricUsed && !checkSymmetric) {
                    permuted=&symmetric.solve_projected(reduction,rhs);
                } else {
                    reduction.project_from(rhs);
                    if(solveDimension) {
                        if(symmetricUsed) {
                            const bool check=checkSymmetric;
                            if(check) { unmodified=reduction.rhs; }
                            symmetric.solve(reduction.rhs);
                            if(check) {
                                bool accurate=true;
                                double maximum=0;
                                for(double value:reduction.rhs) { maximum=std::max(maximum,std::abs(value)); }
                                for(size_t row=0;row<solveDimension;++row) {
                                    double residual=-unmodified[row],scale=std::abs(unmodified[row]);
                                    for(auto k=reduction.rp[row];k<reduction.rp[row+1];++k) {
                                        const double term=reduction.nz[k]*reduction.rhs[reduction.ci[k]];
                                        residual+=term;scale+=std::abs(reduction.nz[k])*maximum;
                                    }
                                    accurate=accurate && std::isfinite(residual) && std::isfinite(scale) && std::abs(residual)<=1e-10*scale+1e-300;
                                }
                                if(!accurate) {
                                    symmetricUsed=false;++symmetricFallbacks;
                                    nodalKlu.factor(reduction.rp,reduction.ci,reduction.nz);
                                    reduction.rhs=unmodified;
                                }
                            }
                        }
                        if(!symmetricUsed && !klu_l_tsolve(nodalKlu.symbolic,nodalKlu.numeric,solveDimension,1,reduction.rhs.data(),&nodalKlu.common)) {
                            nodalKlu.fail();
                        }
                    }
                }
                // Device stamps have finished using the previous solution.
                // Leave unobserved slots alone except on complete reconstructions.
                finiteSolution=reduction.expand_into(rhs,x,checkOriginal || i==samples-1,permuted);
                if(checkOriginal) {
                    bool accurate=true;
                    // Backward error is normalized within physical units.
                    // A nearly zero row can inherit roundoff from nonzero
                    // neighboring phases/currents; its own tiny terms alone
                    // are not a meaningful error scale.
                    double maxima[3]={0,0,0};
                    const auto unit=[&](size_t column) { return kinds[column]==0?0:(kinds[column]==3?1:2); };
                    for(size_t k=0;k<original.size();++k) { maxima[unit(k)]=std::max(maxima[unit(k)],std::abs(x[k])); }
                    for(size_t row=0;row<original.size();++row) {
                        double residual=-fullUnmodified[row],scale=std::abs(fullUnmodified[row]);
                        for(auto k=rp[row];k<rp[row+1];++k) {
                            const double term=nz[k]*x[ci[k]];residual+=term;
                            scale+=std::abs(nz[k])*maxima[unit(ci[k])];
                        }
                        accurate=accurate && std::isfinite(residual) && std::isfinite(scale) && std::abs(residual)<=1e-10*scale+1e-300;
                    }
                    if(!accurate) {
                        rejectReduction=true;condensed=false;symmetricUsed=false;++nodalFallbacks;
                        solveDimension=original.size();solver.factor(rp,ci,nz);rhs=fullUnmodified;
                        if(!klu_l_tsolve(solver.symbolic,solver.numeric,original.size(),1,rhs.data(),&solver.common)) { solver.fail(); }
                    }
                }
            } else if(!klu_l_tsolve(solver.symbolic,solver.numeric,original.size(),1,rhs.data(),&solver.common)) {
                solver.fail();
            }
            ++solves;
            if (!condensed) { x.swap(rhs); }
            if (!finiteSolution && !detail::bounded_values(x.data(),x.size())) {
                Errors::simulation_errors(SimulationErrors::SOLVER_FAILURE, "Non-finite solution; model or numerical range exceeded");
            }
            if (i < 0) {
                for (auto& capture : before) {
                    capture.history[1] = capture.history[0]; capture.history[0] = x[capture.local];
                }
            } else if (stored.empty() || (nextStored<stored.size() && stored[nextStored]==i)) {
                ++nextStored;
                for (const auto& capture : captures) { capture.history->push_back(x[capture.local]); }
                for (const auto& capture : sourceCaptures) { capture.history->push_back(sourceValues[capture.local]); }
            }
        }
#ifdef JOSIM_AVX2_DEVICES
        if (packetsActive) {
            for (size_t k=0;k<packedResistors.size();++k) {
                const auto& packet=packedResistors[k];
                for (size_t lane=0;lane<4;++lane) {
                    resistors[ownResistors[k*4+lane]].d.pn2=packet.pn2[lane];
                }
            }
            for(size_t packet=0;packet<packedJunctions.size();++packet) {
                packedJunctions[packet].unpack(junctions.data());
            }
            for(size_t packet=0;packet<packedCapacitors.size();++packet) {
                const auto& state=packedCapacitors[packet];
                for(size_t lane=0;lane<4;++lane) {
                    auto& c=capacitors[packet*4+lane];
                    c.pn2_=state.pn2[lane]; c.pn3_=state.pn3[lane]; c.pn4_=state.pn4[lane];
                }
            }
            for(size_t packet=0;packet<packedVoltages.size();++packet) {
                const auto& state=packedVoltages[packet];
                for(size_t lane=0;lane<4;++lane) {
                    auto& v=voltages[packet*4+lane];
                    v.pn2=state.pn2[lane]; v.nextPhase=state.nextPhase[lane];
                }
            }
        }
#endif
        for(const auto& share:sharedHistories) {
            const auto& j=junctions[share.junction].d;
            auto& r=resistors[share.resistor].d;
            r.pn1=j.pn1;r.pn2=j.pn2;r.pn3=j.pn3;r.pn4=j.pn4;
        }
    }
};

unsigned available_cpus() {
#ifdef __linux__
    cpu_set_t allowed;
    if (sched_getaffinity(0, sizeof(allowed), &allowed) == 0) {
        return std::max(1, CPU_COUNT(&allowed));
    }
#endif
    return std::max(1u, std::thread::hardware_concurrency());
}
} // namespace

bool Simulation::run_blocks(Matrix& matrix) {
    // Conservative specialization: arbitrary models, stochastic sources,
    // capacitor initial conditions and voltage-mode dynamics use the general
    // path. Its full equation/trace semantics remain available without remapping.
    if (options_.referenceMode) { return false; }
    if (!options_.directLayout || !options_.compactDevices || atyp_ != AnalysisType::Phase
        || !nonlinearInductors_.empty()) { return false; }
    const auto& c = matrix.components;
    if (c.devices.size() != c.junctionIndices.size() + c.resistorIndices.size() + c.inductorIndices.size()
                            + c.capacitorIndices.size() + c.vsIndices.size() + c.psIndices.size()
                            + c.txIndices.size()) { return false; }
    for(auto k:c.capacitorIndices) {
        if(std::get<Capacitor>(c.devices[k]).initialVoltage_) { return false; }
    }
    for (const auto& source : matrix.sourcegen) { if (source.stochastic()) { return false; } }
    prepare_compact(matrix,true);
    if (!genericJunctions_.empty() || !genericResistors_.empty()) { return false; }
    const bool thermal=std::any_of(compactJunctions_.begin(),compactJunctions_.end(),
        [](const auto& d){return d.thermal!=nullptr;}) ||
        std::any_of(compactResistors_.begin(),compactResistors_.end(),[](const auto& d){return d.thermal!=nullptr;});
    bool keepComponents = true;
    const auto& rp = driven_.active() ? driven_.rp : matrix.rp;
    const auto& ci = driven_.active() ? driven_.ci : matrix.ci;
    const auto& nz = driven_.active() ? driven_.nz : matrix.nz;
    const size_t n = rp.size()-1;
    if (matrix.branchIndex > std::numeric_limits<int32_t>::max()
        || n > static_cast<size_t>(std::numeric_limits<int32_t>::max())) { return false; }
    std::vector<int32_t> retained;
    if (driven_.active()) {
        const auto activeRetained = driven_.retained();
        retained.assign(activeRetained.begin(), activeRetained.end());
    }
    else { retained.resize(n); std::iota(retained.begin(), retained.end(), 0); }
    std::vector<int32_t> reduced(matrix.branchIndex+1, -1);
    for (size_t k=0; k<n; ++k) { reduced[retained[k]] = k; }
    // Requested eliminated potentials/currents need original-row reconstruction.
    // Retain the general implementation for those requests, including the
    // implicit "all unknowns" result set.
    for (auto k : retainedIndices_) { if (reduced[k] < 0) { return false; } }
    for (const auto& history : results.phaseBefore) { if (reduced[history.first] < 0) { return false; } }

    std::vector<int32_t> parent(n), group(n), local(n);
    std::iota(parent.begin(), parent.end(), 0);
    const auto find = [&](size_t node) {
        while (parent[node] != node) { parent[node] = parent[parent[node]]; node = parent[node]; }
        return node;
    };
    for (size_t row=0; row<n; ++row) {
        for (auto k=rp[row]; k<rp[row+1]; ++k) {
            const auto a=find(row), b=find(ci[k]);
            if (a!=b) { parent[b]=a; }
        }
    }
    // History reads are dependencies too. In particular a junction with equal
    // terminals can have its nodal entries cancel out of the sparse matrix,
    // even though the ordinary kernel still reads that node's previous phase.
    for (const auto& variant : c.devices) {
        const bool supported=std::visit([&](const auto& device) {
            using T=std::decay_t<decltype(device)>;
            if constexpr (std::is_same_v<T,Inductor>) { return true; }
            else {
                const auto current=device.indexInfo.currentIndex_;
                if (!current || reduced[*current]<0) { return false; }
                const auto link=[&](size_t original) {
                    if (reduced[original]<0) { return false; }
                    const auto a=find(reduced[*current]), b=find(reduced[original]);
                    if (a!=b) { parent[b]=a; }
                    return true;
                };
                for (const auto& terminal : {device.indexInfo.posIndex_,device.indexInfo.negIndex_}) {
                    if (terminal && !link(*terminal)) { return false; }
                }
                if constexpr (std::is_same_v<T,TransmissionLine>) {
                    // The ports share delayed samples even if their
                    // instantaneous matrix equations are disconnected.
                    if (!link(device.currentIndex2_)) { return false; }
                    for (const auto& terminal : {device.posIndex2_,device.negIndex2_}) {
                        if (terminal && !link(*terminal)) { return false; }
                    }
                }
                if constexpr (std::is_same_v<T,JJ>) { if (!link(device.variableIndex_)) { return false; } }
                return true;
            }
        },variant);
        if (!supported) { return false; }
    }
    // All post-prepare fallback checks are complete for the non-thermal,
    // non-long-run path. Trace selection owns node names/traces from here on,
    // so the full node map and connectivity map are no longer needed.
    if (options_.releaseComponentsAfterPrepare && !thermal && !longRunReference_
        && !matrix.relevantTraces.empty()) {
        matrix.lm.clear();
        matrix.nc.clear();
        matrix.nm.clear();
    }
    // Copy the small device-level setup data before the cold generic device
    // vector can be released. Block construction below only needs these
    // compact records, the compact junction/resistor arrays, and the matrix
    // graph.
    std::vector<std::pair<size_t, int64_t>> inductorSetup;
    inductorSetup.reserve(c.inductorIndices.size());
    for (auto k : c.inductorIndices) {
        const auto current = *std::get<Inductor>(c.devices[k]).indexInfo.currentIndex_;
        inductorSetup.emplace_back(static_cast<size_t>(k), current);
    }
    std::vector<CapacitorState> capacitorSetup;
    capacitorSetup.reserve(c.capacitorIndices.size());
    for (auto k : c.capacitorIndices) {
        const auto& d = std::get<Capacitor>(c.devices[k]);
        capacitorSetup.push_back({static_cast<size_t>(k),
            static_cast<size_t>(d.indexInfo.posIndex_.value_or(matrix.branchIndex)),
            static_cast<size_t>(d.indexInfo.negIndex_.value_or(matrix.branchIndex)),
            static_cast<size_t>(*d.indexInfo.currentIndex_),
            d.pn1_, d.pn2_, d.pn3_, d.pn4_, d.pn5_, d.pn6_, d.pn7_});
    }
    std::vector<Voltage> voltageSetup;
    voltageSetup.reserve(c.vsIndices.size());
    for (auto k : c.vsIndices) {
        const auto& d = std::get<VoltageSource>(c.devices[k]);
        voltageSetup.push_back({static_cast<size_t>(k),
            static_cast<size_t>(d.indexInfo.posIndex_.value_or(matrix.branchIndex)),
            static_cast<size_t>(d.indexInfo.negIndex_.value_or(matrix.branchIndex)),
            static_cast<size_t>(*d.indexInfo.currentIndex_),
            static_cast<size_t>(d.sourceIndex_),
            d.pn1_, d.pn2_, d.pn3_, d.pn4_, 0.0});
    }
    std::vector<Phase> phaseSetup;
    phaseSetup.reserve(c.psIndices.size());
    for (auto k : c.psIndices) {
        const auto& d = std::get<PhaseSource>(c.devices[k]);
        phaseSetup.push_back({static_cast<size_t>(k),
            static_cast<size_t>(*d.indexInfo.currentIndex_),
            static_cast<size_t>(d.sourceIndex_), d.pn1_, d.pn2_});
    }
    struct SourceSetup { int64_t positive, negative; size_t source; };
    std::vector<SourceSetup> sourceSetup;
    sourceSetup.reserve(c.currentsources.size());
    for (const auto& source : c.currentsources) {
        sourceSetup.push_back({source.indexInfo.posIndex_.value_or(-1),
            source.indexInfo.negIndex_.value_or(-1), static_cast<size_t>(source.sourceIndex_)});
    }
    const bool canReleaseComponents = options_.releaseComponentsAfterPrepare && !thermal
        && !longRunReference_ && c.txIndices.empty();
    if (canReleaseComponents) {
        matrix.components = Components{};
        keepComponents = false;
    }
    std::vector<Block> blocks;
    std::vector<int32_t> rootBlock(n, -1);
    size_t blockCount = 0;
    for (size_t k=0; k<n; ++k) {
        const auto root=find(k);
        if (rootBlock[root] < 0) { rootBlock[root]=static_cast<int32_t>(blockCount++); }
    }
    blocks.resize(blockCount);
    if (blockCount == 1) {
        auto& block = blocks.front();
        block.original.reserve(n);
        block.kinds.reserve(n);
        block.rp.reserve(n + 1);
        block.nz.reserve(static_cast<size_t>(rp.back()));
        block.ci.reserve(static_cast<size_t>(rp.back()));
        block.junctions.reserve(compactJunctions_.size());
        block.resistors.reserve(compactResistors_.size());
        block.capacitors.reserve(capacitorSetup.size());
        block.voltages.reserve(voltageSetup.size());
        block.phases.reserve(phaseSetup.size());
        block.injections.reserve(sourceSetup.size() * 2);
        block.captures.reserve(retainedIndices_.size());
        block.before.reserve(results.phaseBefore.size());
    }
    for (size_t k=0; k<n; ++k) {
        const auto root=find(k);
        group[k]=rootBlock[root]; auto& block=blocks[group[k]];
        local[k]=static_cast<int32_t>(block.original.size()); block.original.push_back(retained[k]);block.kinds.push_back(0);
    }
    // Compile every original index into its worker-local coordinate once.
    // The process-global Gaussian stream must retain the ordinary per-step
    // JJ/source/resistor order. Independent noisy blocks retain the general
    // path rather than changing seeded trajectories or racing that stream.
    if (thermal && blocks.size()!=1) { return false; }
    const auto index = [&](size_t original, size_t owner) -> size_t {
        if (original == static_cast<size_t>(matrix.branchIndex)) { return blocks[owner].original.size(); }
        const auto red=reduced.at(original);
        if (red < 0 || group[red] != owner) { throw std::logic_error("Cross-block device dependency"); }
        return local[red];
    };
    for (size_t row=0; row<n; ++row) {
        auto& block=blocks[group[row]];
        for (auto k=rp[row]; k<rp[row+1]; ++k) {
            block.ci.push_back(local[ci[k]]); block.nz.push_back(nz[k]);
        }
        block.rp.push_back(block.nz.size());
    }
    for (size_t k=0; k<compactJunctions_.size(); ++k) {
        auto d=compactJunctions_[k]; const auto owner=group[reduced[d.current]];
        d.positive=index(d.positive,owner); d.negative=index(d.negative,owner);
        d.variable=index(d.variable,owner); d.current=index(d.current,owner);
        const auto& block=blocks[owner]; size_t coefficient=block.nz.size();
        for (auto j=block.rp[d.current]; j<block.rp[d.current+1]; ++j) {
            if (block.ci[j] == d.current) { coefficient=j; break; }
        }
        if (coefficient==block.nz.size()) { throw std::logic_error("Missing junction stamp"); }
        blocks[owner].junctions.push_back({k,coefficient,d});
        blocks[owner].kinds[d.current]=2;blocks[owner].kinds[d.variable]=3;
    }
    if (!keepComponents) { std::vector<CompactJunction>().swap(compactJunctions_); }
    for (size_t k=0; k<compactResistors_.size(); ++k) {
        auto d=compactResistors_[k]; const auto owner=group[reduced[d.current]];
        d.positive=index(d.positive,owner); d.negative=index(d.negative,owner); d.current=index(d.current,owner);
        blocks[owner].resistors.push_back({k,d});blocks[owner].kinds[d.current]=1;
    }
    if (!keepComponents) { std::vector<CompactResistor>().swap(compactResistors_); }
    for(const auto& [k,current] : inductorSetup) {
        (void)k;
        if(reduced[current]>=0) { blocks[group[reduced[current]]].kinds[local[reduced[current]]]=4; }
    }
    for (auto d : capacitorSetup) {
        const auto owner = group[reduced[d.current]];
        d.positive = index(d.positive, owner);
        d.negative = index(d.negative, owner);
        d.current = index(d.current, owner);
        auto& block = blocks[owner];
        block.capacitors.push_back(d);
        block.kinds[d.current] = 6;
    }
    for (auto k : c.txIndices) {
        const auto& d = std::get<TransmissionLine>(c.devices[k]);
        const auto current = *d.indexInfo.currentIndex_;
        const auto owner = group[reduced[current]];
        auto& block = blocks[owner];
        const auto terminal=[&](int_o node) { return index(node.value_or(matrix.branchIndex),owner); };
        const LinePort first{index(current,owner),terminal(d.indexInfo.posIndex_),terminal(d.indexInfo.negIndex_)};
        const LinePort second{index(d.currentIndex2_,owner),terminal(d.posIndex2_),terminal(d.negIndex2_)};
        const double scale = (d.netlistInfo.value_ / Constants::SIGMA) * ((2.0 * stepSize_) / 3.0);
        const auto ringDelay = d.fractionalDelay_
            ? static_cast<int64_t>(std::ceil(d.delaySteps_)) : d.timestepDelay_;
        block.lines.push_back({static_cast<size_t>(k), {first, second}, ringDelay, d.delaySteps_,
            d.fractionalDelay_, d.subStepDelay_, scale,
            d.n1_1_, d.n1_2_, d.n2_1_, d.n2_2_, d.nk_1_, d.nk_2_, d.nk1_1_, d.nk1_2_, d.nk2_1_, d.nk2_2_});
        block.kinds[first.row] = 7;
        block.kinds[second.row] = 7;
    }
    for (auto d : voltageSetup) {
        const auto owner = group[reduced[d.current]];
        d.positive = index(d.positive, owner);
        d.negative = index(d.negative, owner);
        d.current = index(d.current, owner);
        blocks[owner].kinds[d.current] = 5;
        blocks[owner].voltages.push_back(d);
    }
    for (auto d : phaseSetup) {
        const auto owner = group[reduced[d.current]];
        d.current = index(d.current, owner);
        blocks[owner].kinds[d.current] = 5;
        blocks[owner].phases.push_back(d);
    }
    // Compile the linear current-source projection at setup, instead of walking
    // the eliminated trees and gathering/scattering all unknowns every step.
    const auto addInjection=[&](size_t row,size_t source,double coefficient) {
        blocks[group[row]].injections.push_back({static_cast<size_t>(local[row]),source,coefficient});
    };
    if (driven_.active()) {
        std::vector<double> unit(matrix.branchIndex+1), known(matrix.branchIndex+1);
        for (const auto& source:sourceSetup) {
            std::fill(unit.begin(),unit.end(),0.0);
            if (source.positive >= 0) { unit[source.positive] -= 1.0; }
            if (source.negative >= 0) { unit[source.negative] += 1.0; }
            driven_.project(unit,known);
            for (size_t row=0;row<n;++row) {
                if (driven_.rhs[row]!=0.0) { addInjection(row,source.source,driven_.rhs[row]); }
            }
        }
    } else {
        // A current source touches only its two terminals when no driven
        // branch is eliminated. Avoid scanning the whole matrix per source.
        for (const auto& source:sourceSetup) {
            if (source.positive == source.negative) { continue; }
            if (source.positive >= 0) { addInjection(reduced[source.positive],source.source,-1.0); }
            if (source.negative >= 0) { addInjection(reduced[source.negative],source.source,1.0); }
        }
    }
    if (longRunReference_) {
        for (const auto& block : blocks) {
            for (size_t row=0;row<block.kinds.size();++row) {
                if (block.kinds[row]!=4) { continue; }
                for (auto k=block.rp[row];k<block.rp[row+1];++k) {
                    const auto column=static_cast<size_t>(block.ci[k]);
                    if (column!=row && block.kinds[column]==4 && block.nz[k]!=0.0) { return false; }
                }
            }
        }
    }
    std::vector<bool> requested;
    if (!options_.retainLineHistories && !c.txIndices.empty() && !matrix.relevantTraces.empty()) {
        requested.resize(matrix.branchIndex,false);
        const auto trace_indices=[&](const RelevantTrace& trace) {
            for (const auto& node:{trace.index1,trace.index2,trace.variableIndex}) {
                if (node) { requested[*node]=true; }
            }
        };
        for (const auto& trace:matrix.relevantTraces) {
            trace_indices(trace);
            if (trace.subtract) { trace_indices(*trace.subtract); }
        }
    }
    for (auto k : retainedIndices_) {
        if (!requested.empty() && !requested[k]) { results.xVector[k].reset(); continue; }
        const auto owner=group[reduced[k]];
        blocks[owner].captures.push_back({k,index(k,owner),&results.xVector[k].value()});
    }
    for (const auto& history : results.phaseBefore) {
        const auto owner=group[reduced[history.first]];
        blocks[owner].before.push_back({static_cast<size_t>(history.first),index(history.first,owner),{}});
    }
    // Transmission-line setups still needed the generic component vector
    // through the line setup above; release it now if the block path survived
    // every fallback check. Thermal runs keep component-owned noise state.
    if (options_.releaseComponentsAfterPrepare && !thermal && keepComponents) {
        matrix.components = Components{};
        std::vector<CompactJunction>().swap(compactJunctions_);
        std::vector<CompactResistor>().swap(compactResistors_);
        keepComponents = false;
    }
    for (auto& block : blocks) {
        block.x.resize(block.original.size()+1,0.0); block.rhs.resize(block.original.size()+1,0.0);
    }
    const int64_t startup=startup_ ? startup_steps() : 0;
    // Each worker owns the waveform cursors it uses. Evaluate a shared clock
    // once per worker/step, rather than once per coupled inductor. Storage is
    // bounded by the circuit, without a full source table for every timestep.
    const auto addSource = [&](Block& block,size_t original) {
        const auto found=std::find(block.sourceOriginal.begin(),block.sourceOriginal.end(),original);
        if (found!=block.sourceOriginal.end()) { return static_cast<size_t>(found-block.sourceOriginal.begin()); }
        block.sourceOriginal.push_back(original); block.sources.push_back(matrix.sourcegen[original]);
        block.sourceValues.push_back(0.0); return block.sources.size()-1;
    };
    std::vector<int64_t> sourceOwner(matrix.sourcegen.size(),-1);
    std::vector<size_t> sourceLocal(matrix.sourcegen.size());
    for (size_t k=0; k<blocks.size(); ++k) {
        auto& block=blocks[k];
        for (auto& d : block.injections) { d.source=addSource(block,d.source); }
        for (auto& d : block.voltages) { d.source=addSource(block,d.source); }
        for (auto& d : block.phases) { d.source=addSource(block,d.source); }
        for (size_t j=0; j<block.sourceOriginal.size(); ++j) {
            const auto original=block.sourceOriginal[j];
            if (sourceOwner[original]<0) { sourceOwner[original]=k; sourceLocal[original]=j; }
        }
    }
    for (size_t k=0; k<sourceOwner.size(); ++k) {
        // Keep even unused source generators' public final state coherent.
        if (sourceOwner[k]<0) { sourceOwner[k]=0; sourceLocal[k]=addSource(blocks[0],k); }
        if (k<results.sourceCurrents.size() && results.sourceCurrents[k]) {
            blocks[sourceOwner[k]].sourceCaptures.push_back({sourceLocal[k],&results.sourceCurrents[k].value()});
        }
    }
    unsigned workers=1;
    if (options_.parallelBlocks) {
        workers=std::min<size_t>(blocks.size(),options_.maxWorkers ? options_.maxWorkers : available_cpus());
    }
    // Largest first keeps an uneven set of fixtures from leaving one worker
    // with all the long jobs. No timestep barriers or shared solver state.
    std::vector<size_t> order(blocks.size()); std::iota(order.begin(),order.end(),0);
    std::stable_sort(order.begin(),order.end(),[&](size_t a,size_t b) { return blocks[a].nz.size()>blocks[b].nz.size(); });
    Progress progress;
    if (!minOut_) { progress.bar.start("Simulating",static_cast<float>(simSize_)*static_cast<float>(blocks.size())); }
    std::atomic<size_t> next{0};
    const auto work=[&] {
        for (;;) {
            const auto job=next.fetch_add(1,std::memory_order_relaxed);
            if (job>=order.size()) { return; }
            auto& block=blocks[order[job]];
            try { block.run(stepSize_,simSize_,startup,options_,results.storedSteps,minOut_ ? nullptr : &progress); }
            catch (...) { block.error=std::current_exception(); }
        }
    };
    std::vector<std::thread> threads;
    threads.reserve(workers-1);
    try { for (unsigned k=1; k<workers; ++k) { threads.emplace_back(work); } }
    catch (const std::system_error&) { /* Existing workers and caller finish the queue. */ }
    catch (...) {
        for (auto& thread : threads) { thread.join(); }
        throw;
    }
    work();
    for (auto& thread : threads) { thread.join(); }
    statistics_.directLayout=true; statistics_.independentBlocks=blocks.size(); statistics_.workers=threads.size()+1;
    // Errors and restart requests are inspected only after all workers join.
    // No partial histories or partially updated device objects escape a retry.
    for (const auto& block : blocks) { if (block.error) { std::rethrow_exception(block.error); } }
    for (const auto& block : blocks) { needsTR_=needsTR_ || block.retry; }
    if (needsTR_) { return true; }
    if (!minOut_) { progress.bar.complete(); std::cout << "\n"; }
    statistics_.solverUnknowns=0;statistics_.condensedBlocks=0;statistics_.symmetricBlocks=0;
    statistics_.symmetricFallbacks=0;statistics_.vectorizedJunctions=0;statistics_.nodalFallbacks=0;
    for(const auto& block:blocks) {
        statistics_.solverUnknowns+=block.solveDimension;statistics_.condensedBlocks+=block.condensed;
        statistics_.symmetricBlocks+=block.symmetricUsed;statistics_.symmetricFallbacks+=block.symmetricFallbacks;
        statistics_.vectorizedJunctions+=block.vectorized;statistics_.nodalFallbacks+=block.nodalFallbacks;
    }
    x_.assign(matrix.branchIndex+1,0.0);
    for (const auto& block : blocks) {
        for (size_t k=0; k<block.original.size(); ++k) { x_[block.original[k]]=block.x[k]; }
        if (keepComponents) {
            for (const auto& junction : block.junctions) {
                auto& d=compactJunctions_[junction.original]; const auto old=d; d=junction.d;
                d.positive=old.positive; d.negative=old.negative; d.variable=old.variable; d.current=old.current;
                if (d.variableResistance) {
                    auto& cold=std::get<JJ>(matrix.components.devices[d.device]); cold.update_value(d.predicted);
                    matrix.update_coefficient(d.device,cold.matrixInfo.nonZeros_.size()-1,cold.matrixInfo.nonZeros_.back());
                }
            }
            for (const auto& resistor : block.resistors) {
                auto& d=compactResistors_[resistor.original]; const auto old=d; d=resistor.d;
                d.positive=old.positive; d.negative=old.negative; d.current=old.current;
            }
        }
        if (keepComponents) {
            for(const auto& capacitor:block.capacitors) {
                auto& cold=std::get<Capacitor>(matrix.components.devices[capacitor.device]);
                cold.pn1_=capacitor.pn1_;cold.pn2_=capacitor.pn2_;cold.pn3_=capacitor.pn3_;
                cold.pn4_=capacitor.pn4_;cold.pn5_=capacitor.pn5_;cold.pn6_=capacitor.pn6_;cold.pn7_=capacitor.pn7_;
            }
            for (const auto& line : block.lines) {
                auto& cold = std::get<TransmissionLine>(matrix.components.devices[line.device]);
                cold.n1_1_ = line.n1_1_; cold.n1_2_ = line.n1_2_;
                cold.n2_1_ = line.n2_1_; cold.n2_2_ = line.n2_2_;
                cold.nk_1_ = line.nk_1_; cold.nk_2_ = line.nk_2_;
                cold.nk1_1_ = line.nk1_1_; cold.nk1_2_ = line.nk1_2_;
                cold.nk2_1_ = line.nk2_1_; cold.nk2_2_ = line.nk2_2_;
            }
            for (const auto& d : block.voltages) {
                auto& cold=std::get<VoltageSource>(matrix.components.devices[d.device]);
                cold.pn1_=d.pn1; cold.pn2_=d.pn2; cold.pn3_=d.pn3; cold.pn4_=d.pn4;
            }
            for (const auto& d : block.phases) {
                auto& cold=std::get<PhaseSource>(matrix.components.devices[d.device]); cold.pn1_=d.pn1; cold.pn2_=d.pn2;
            }
        }
        for (const auto& capture : block.before) { results.phaseBefore.at(capture.original)=capture.history; }
    }
    results.timeAxis.clear();
    if (results.storedSteps.empty()) { for (int64_t i=0; i<simSize_; ++i) { results.timeAxis.push_back(i*stepSize_); } }
    else { for (const auto i : results.storedSteps) { results.timeAxis.push_back(i*stepSize_); } }
    for (size_t k=0; k<sourceOwner.size(); ++k) {
        matrix.sourcegen[k]=std::move(blocks[sourceOwner[k]].sources[sourceLocal[k]]);
    }
    return true;
}
