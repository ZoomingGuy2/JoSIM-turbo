// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSIM_BLOCKJUNCTION_HPP
#define JOSIM_BLOCKJUNCTION_HPP

#include "JoSIM/CompactDevices.hpp"
#include "JoSIM/Constants.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

#if (defined(__GNUC__) || defined(__clang__)) && (defined(__x86_64__) || defined(__i386__))
#include <immintrin.h>
#define JOSIM_AVX2_DEVICES 1
#endif

namespace JoSIM::detail {
struct Junction {
    size_t original, coefficient;
    CompactJunction d;
    double cap1=0,cap2=0;
};
#ifdef JOSIM_AVX2_DEVICES
enum class FourLaneRead : uint8_t { gather, broadcast, contiguous };

inline FourLaneRead read_layout(const std::array<int32_t,4>& indices) {
    if (indices[0]==indices[1] && indices[0]==indices[2] && indices[0]==indices[3]) {
        return FourLaneRead::broadcast;
    }
    if (indices[1]-indices[0]==1 && indices[2]-indices[0]==2 && indices[3]-indices[0]==3) {
        return FourLaneRead::contiguous;
    }
    return FourLaneRead::gather;
}

__attribute__((target("avx2"),always_inline))
inline __m256d read_four(const double* values,const std::array<int32_t,4>& indices,FourLaneRead layout) {
    if (layout==FourLaneRead::broadcast) { return _mm256_broadcast_sd(values+indices[0]); }
    if (layout==FourLaneRead::contiguous) { return _mm256_loadu_pd(values+indices[0]); }
    const auto low=_mm_set_pd(values[indices[1]],values[indices[0]]);
    const auto high=_mm_set_pd(values[indices[3]],values[indices[2]]);
    return _mm256_insertf128_pd(_mm256_castpd128_pd256(low),high,1);
}

// Each lane owns one junction and the histories used by the scalar kernel.
// Keep each lane's arithmetic order so packing does not change its updates.
struct alignas(32) JunctionPacket {
    using Values=std::array<double,4>;
    std::array<int32_t,4> positive,negative,variable,current;
    std::array<size_t,4> coefficient;
    Values resistance,critical,harmonic,offset,cap1,cap2;
    Values lower,upper,transitionCurrent,subgap,transition,normal,stamp,it;
    Values pn1,pn2,pn3,pn4,phi0,vn1,vn2,vn3,vn4,vn5,vn6,predicted;
    unsigned variableLanes=0;
    bool allSubgap=false;
    bool currentContiguous=false,variableContiguous=false;
    FourLaneRead positiveRead,negativeRead,variableRead;

    explicit JunctionPacket(const Junction* junctions) {
        for(size_t lane=0;lane<4;++lane) {
            const auto& junction=junctions[lane];
            const auto& d=junction.d;
            positive[lane]=d.positive;
            negative[lane]=d.negative;
            variable[lane]=d.variable;
            current[lane]=d.current;
            coefficient[lane]=junction.coefficient;
            resistance[lane]=d.variableResistance?1.0:0.0;
            if (d.variableResistance) { variableLanes|=1u<<lane; }
            critical[lane]=d.critical;
            harmonic[lane]=d.harmonic;
            offset[lane]=d.offset;
            cap1[lane]=junction.cap1;
            cap2[lane]=junction.cap2;
            lower[lane]=d.lower;
            upper[lane]=d.upper;
            transitionCurrent[lane]=d.transitionCurrent;
            subgap[lane]=d.subgap;
            transition[lane]=d.transition;
            normal[lane]=d.normal;
            stamp[lane]=d.stamp;
            it[lane]=d.it;
            pn1[lane]=d.pn1;
            pn2[lane]=d.pn2;
            pn3[lane]=d.pn3;
            pn4[lane]=d.pn4;
            phi0[lane]=d.phi0;
            predicted[lane]=d.predicted;
            vn1[lane]=d.vn1;
            vn2[lane]=d.vn2;
            vn3[lane]=d.vn3;
            vn4[lane]=d.vn4;
            vn5[lane]=d.vn5;
            vn6[lane]=d.vn6;
        }
        allSubgap=variableLanes==15 && stamp==subgap;
        positiveRead=read_layout(positive);
        negativeRead=read_layout(negative);
        variableRead=read_layout(variable);
        currentContiguous=current[1]==current[0]+1 && current[2]==current[0]+2 && current[3]==current[0]+3;
        variableContiguous=variable[1]==variable[0]+1 && variable[2]==variable[0]+2 && variable[3]==variable[0]+3;
    }

    void unpack(Junction* junctions) const {
        for(size_t lane=0;lane<4;++lane) {
            auto& d=junctions[lane].d;
            d.stamp=stamp[lane];
            d.it=it[lane];
            d.pn1=pn1[lane];
            d.pn2=pn2[lane];
            d.pn3=pn3[lane];
            d.pn4=pn4[lane];
            d.phi0=phi0[lane];
            d.predicted=predicted[lane];
            d.vn1=vn1[lane];
            d.vn2=vn2[lane];
            d.vn3=vn3[lane];
            d.vn4=vn4[lane];
            d.vn5=vn5[lane];
            d.vn6=vn6[lane];
        }
    }

    // Reduced blocks eliminate the junction-voltage state and recover it from
    // the phase recurrence. Uncondensed blocks keep the directly solved state.
    template<bool DeriveVoltage>
    __attribute__((target("avx2")))
    bool prepare(const double* previous,double* rhs,double* nz,__m256d& angles,
                 double advance,bool checkAdvance,bool keepColdHistory,bool& changed) {
        const auto newPn1=_mm256_sub_pd(read_four(previous,positive,positiveRead),
                                       read_four(previous,negative,negativeRead));
        const auto oldPn2=_mm256_loadu_pd(pn2.data());
        const auto oldPn3=_mm256_loadu_pd(pn3.data());
        __m256d newVn1;
        if constexpr (DeriveVoltage) {
            const auto previousHistory=_mm256_sub_pd(
                _mm256_mul_pd(_mm256_set1_pd(4.0/3.0),oldPn2),
                _mm256_mul_pd(_mm256_set1_pd(1.0/3.0),oldPn3));
            newVn1=_mm256_mul_pd(_mm256_sub_pd(newPn1,previousHistory),
                                 _mm256_set1_pd(1.0/advance));
        } else {
            newVn1=read_four(previous,variable,variableRead);
        }
        const auto lastVn2=_mm256_loadu_pd(vn2.data());
        const auto negativeSign=_mm256_set1_pd(-0.0);
        const auto v0=_mm256_add_pd(
            _mm256_sub_pd(_mm256_mul_pd(_mm256_set1_pd(5.0/2.0),newVn1),
                          _mm256_mul_pd(_mm256_set1_pd(2.0),lastVn2)),
            _mm256_mul_pd(_mm256_set1_pd(1.0/2.0),_mm256_loadu_pd(vn3.data())));
        const auto phaseHistory=_mm256_sub_pd(_mm256_mul_pd(_mm256_set1_pd(4.0/3.0),newPn1),
            _mm256_mul_pd(_mm256_set1_pd(1.0/3.0),oldPn2));
        const auto phi=_mm256_add_pd(phaseHistory,_mm256_mul_pd(_mm256_set1_pd(advance),v0));
        if(checkAdvance && _mm256_movemask_pd(_mm256_cmp_pd(
               _mm256_andnot_pd(negativeSign,_mm256_sub_pd(phi,newPn1)),
               _mm256_set1_pd(0.20*Constants::TWO_PI),_CMP_GT_OQ))) { return false; }
        if constexpr (DeriveVoltage) {
            _mm256_storeu_pd(pn3.data(),oldPn2);
            if(keepColdHistory) {
                _mm256_storeu_pd(pn4.data(),oldPn3);
                vn6=vn5;
                vn5=vn4;
                vn4=vn3;
                _mm256_storeu_pd(pn1.data(),newPn1);
                _mm256_storeu_pd(predicted.data(),v0);
                _mm256_storeu_pd(phi0.data(),phi);
            }
        } else if(keepColdHistory) {
            pn4=pn3; pn3=pn2;
            vn6=vn5;
            vn5=vn4;
            vn4=vn3;
            _mm256_storeu_pd(pn1.data(),newPn1);
            _mm256_storeu_pd(predicted.data(),v0);
            _mm256_storeu_pd(phi0.data(),phi);
        }
        _mm256_storeu_pd(pn2.data(),newPn1);
        _mm256_storeu_pd(vn1.data(),newVn1);
        _mm256_storeu_pd(vn3.data(),lastVn2);
        angles=_mm256_sub_pd(phi,_mm256_loadu_pd(offset.data()));
        if (variableContiguous) {
            _mm256_storeu_pd(rhs+variable[0],phaseHistory);
        } else {
            alignas(32) double rhsValues[4];
            _mm256_store_pd(rhsValues,phaseHistory);
            for(size_t lane=0;lane<4;++lane) { rhs[variable[lane]]=rhsValues[lane]; }
        }

        if(variableLanes) {
            const auto zero=_mm256_setzero_pd();
            const auto absV=_mm256_andnot_pd(negativeSign,v0);
            const auto low=_mm256_cmp_pd(absV,_mm256_loadu_pd(lower.data()),_CMP_LT_OQ);
            const auto below=_mm256_movemask_pd(low)==15;
            if (allSubgap && below) {
                _mm256_storeu_pd(it.data(),zero);
                return true;
            }
            const auto variableR=_mm256_cmp_pd(_mm256_loadu_pd(resistance.data()),zero,_CMP_NEQ_OQ);
            const auto middle=_mm256_cmp_pd(absV,_mm256_loadu_pd(upper.data()),_CMP_LT_OQ);
            const auto oldStamp=_mm256_loadu_pd(stamp.data());
            const auto freshStamp=_mm256_blendv_pd(
                _mm256_blendv_pd(_mm256_loadu_pd(normal.data()),_mm256_loadu_pd(transition.data()),middle),
                _mm256_loadu_pd(subgap.data()),low);
            const auto newStamp=_mm256_blendv_pd(oldStamp,freshStamp,variableR);
            allSubgap=variableLanes==15 && below;
            const int updates=_mm256_movemask_pd(_mm256_cmp_pd(oldStamp,newStamp,_CMP_NEQ_UQ));
            // Refactor only when a lane changes conductance region.
            if(updates) {
                _mm256_storeu_pd(stamp.data(),newStamp);
                for(size_t lane=0;lane<4;++lane) {
                    if(updates&(1<<lane)) { nz[coefficient[lane]]=stamp[lane]; }
                }
                changed=true;
            }
            const auto transitionMask=_mm256_andnot_pd(low,middle);
            const auto sign=_mm256_and_pd(negativeSign,_mm256_cmp_pd(v0,zero,_CMP_LT_OQ));
            const auto transitionIt=_mm256_xor_pd(_mm256_loadu_pd(transitionCurrent.data()),sign);
            _mm256_storeu_pd(it.data(),_mm256_blendv_pd(_mm256_loadu_pd(it.data()),
                _mm256_and_pd(transitionMask,transitionIt),variableR));
        }
        return true;
    }

    __attribute__((target("avx2")))
    void finish(double* rhs,__m256d sine) {
        const auto v1=_mm256_loadu_pd(vn1.data());
        const auto supercurrent=_mm256_mul_pd(_mm256_loadu_pd(critical.data()),
            _mm256_mul_pd(_mm256_loadu_pd(harmonic.data()),sine));
        const auto balance=_mm256_add_pd(_mm256_sub_pd(supercurrent,_mm256_mul_pd(_mm256_loadu_pd(cap1.data()),v1)),
            _mm256_mul_pd(_mm256_loadu_pd(cap2.data()),_mm256_loadu_pd(vn2.data())));
        const auto contribution=_mm256_mul_pd(_mm256_loadu_pd(stamp.data()),
            _mm256_add_pd(balance,_mm256_loadu_pd(it.data())));
        if (currentContiguous) {
            _mm256_storeu_pd(rhs+current[0],contribution);
        } else {
            alignas(32) double local[4];
            _mm256_store_pd(local,contribution);
            for(size_t lane=0;lane<4;++lane) { rhs[current[lane]]=local[lane]; }
        }
        _mm256_storeu_pd(vn2.data(),v1);
    }
};

#ifdef JOSIM_HAVE_VECTOR_SINE
extern "C" __m256d _ZGVdN4v_sin(__m256d);

// Keep the sine argument and result in registers and finish each packet
// while its state is still hot. Independent packets write disjoint RHS rows.
// Keep the two voltage modes out of the caller's timestep loop.
template<bool DeriveVoltage>
__attribute__((target("avx2"),noinline))
inline bool advance_junction_packets_impl(JunctionPacket* packets,size_t count,const double* previous,
                                          double* rhs,double* nz,double advance,bool checkAdvance,
                                          bool keepColdHistory,bool& changed) {
    const auto sign=_mm256_set1_pd(-0.0),limit=_mm256_set1_pd(1e6);
    for (size_t k=0;k<count;++k) {
        __m256d angles;
        auto& packet=packets[k];
        if (!packet.template prepare<DeriveVoltage>(previous,rhs,nz,angles,advance,checkAdvance,keepColdHistory,changed)) { return false; }
        const auto ordinary=_mm256_cmp_pd(_mm256_andnot_pd(sign,angles),limit,_CMP_LT_OQ);
        __m256d values;
        if (_mm256_movemask_pd(ordinary)==15) { values=_ZGVdN4v_sin(angles); }
        else {
            alignas(32) double lanes[4];
            _mm256_store_pd(lanes,angles);
            for (auto& lane:lanes) { lane=std::sin(lane); }
            values=_mm256_load_pd(lanes);
        }
        packet.finish(rhs,values);
    }
    return true;
}
__attribute__((target("avx2"),noinline))
inline bool advance_junction_packets(JunctionPacket* packets,size_t count,const double* previous,
                                     double* rhs,double* nz,double advance,bool checkAdvance,
                                     bool keepColdHistory,bool& changed,bool deriveVoltage) {
    if (deriveVoltage) {
        return advance_junction_packets_impl<true>(packets,count,previous,rhs,nz,advance,checkAdvance,keepColdHistory,changed);
    }
    return advance_junction_packets_impl<false>(packets,count,previous,rhs,nz,advance,checkAdvance,keepColdHistory,changed);
}
#endif
#endif

} // namespace JoSIM::detail

#endif
