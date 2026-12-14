// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSIM_BLOCKJUNCTION_HPP
#define JOSIM_BLOCKJUNCTION_HPP

#include "JoSIM/CompactDevices.hpp"
#include "JoSIM/Constants.hpp"

#include <array>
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
// Each lane owns one junction and the histories used by the scalar kernel.
// Keep each lane's arithmetic order so packing does not change its updates.
struct alignas(32) JunctionPacket {
    using Values=std::array<double,4>;
    std::array<int32_t,4> positive,negative,variable,current;
    std::array<size_t,4> coefficient;
    Values resistance,critical,harmonic,offset,cap1,cap2;
    Values lower,upper,transitionCurrent,subgap,transition,normal,stamp,it;
    Values pn1,pn2,pn3,pn4,phi0,vn1,vn2,vn3,vn4,vn5,vn6,predicted;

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

    __attribute__((target("avx2")))
    bool prepare(const double* previous,double* rhs,double* nz,double* angles,
                 double advance,bool checkAdvance,bool keepColdHistory,bool& changed) {
        const auto gather=[&](const std::array<int32_t,4>& indices) __attribute__((target("avx2"))) {
            return _mm256_i32gather_pd(previous,_mm_loadu_si128(reinterpret_cast<const __m128i*>(indices.data())),8);
        };
        const auto newPn1=_mm256_sub_pd(gather(positive),gather(negative));
        const auto newVn1=gather(variable);
        const auto lastVn2=_mm256_loadu_pd(vn2.data());
        const auto negativeSign=_mm256_set1_pd(-0.0);
        const auto v0=_mm256_add_pd(
            _mm256_sub_pd(_mm256_mul_pd(_mm256_set1_pd(5.0/2.0),newVn1),
                          _mm256_mul_pd(_mm256_set1_pd(2.0),lastVn2)),
            _mm256_mul_pd(_mm256_set1_pd(1.0/2.0),_mm256_loadu_pd(vn3.data())));
        const auto phaseHistory=_mm256_sub_pd(_mm256_mul_pd(_mm256_set1_pd(4.0/3.0),newPn1),
            _mm256_mul_pd(_mm256_set1_pd(1.0/3.0),_mm256_loadu_pd(pn2.data())));
        const auto phi=_mm256_add_pd(phaseHistory,_mm256_mul_pd(_mm256_set1_pd(advance),v0));
        if(checkAdvance && _mm256_movemask_pd(_mm256_cmp_pd(
               _mm256_andnot_pd(negativeSign,_mm256_sub_pd(phi,newPn1)),
               _mm256_set1_pd(0.20*Constants::TWO_PI),_CMP_GT_OQ))) { return false; }
        if(keepColdHistory) {
            pn4=pn3;
            pn3=pn2;
            vn6=vn5;
            vn5=vn4;
            vn4=vn3;
        }
        _mm256_storeu_pd(pn1.data(),newPn1);
        _mm256_storeu_pd(pn2.data(),newPn1);
        _mm256_storeu_pd(vn1.data(),newVn1);
        _mm256_storeu_pd(vn3.data(),lastVn2);
        _mm256_storeu_pd(predicted.data(),v0);
        _mm256_storeu_pd(phi0.data(),phi);
        _mm256_storeu_pd(angles,_mm256_sub_pd(phi,_mm256_loadu_pd(offset.data())));
        alignas(32) double rhsValues[4];
        _mm256_store_pd(rhsValues,phaseHistory);
        for(size_t lane=0;lane<4;++lane) { rhs[variable[lane]]=rhsValues[lane]; }

        const auto zero=_mm256_setzero_pd();
        const auto variableR=_mm256_cmp_pd(_mm256_loadu_pd(resistance.data()),zero,_CMP_NEQ_OQ);
        if(_mm256_movemask_pd(variableR)) {
            const auto absV=_mm256_andnot_pd(negativeSign,v0);
            const auto low=_mm256_cmp_pd(absV,_mm256_loadu_pd(lower.data()),_CMP_LT_OQ);
            const auto middle=_mm256_cmp_pd(absV,_mm256_loadu_pd(upper.data()),_CMP_LT_OQ);
            const auto oldStamp=_mm256_loadu_pd(stamp.data());
            const auto freshStamp=_mm256_blendv_pd(
                _mm256_blendv_pd(_mm256_loadu_pd(normal.data()),_mm256_loadu_pd(transition.data()),middle),
                _mm256_loadu_pd(subgap.data()),low);
            const auto newStamp=_mm256_blendv_pd(oldStamp,freshStamp,variableR);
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
    void finish(double* rhs,const double* sine) {
        const auto v1=_mm256_loadu_pd(vn1.data());
        const auto supercurrent=_mm256_mul_pd(_mm256_loadu_pd(critical.data()),
            _mm256_mul_pd(_mm256_loadu_pd(harmonic.data()),_mm256_loadu_pd(sine)));
        const auto balance=_mm256_add_pd(_mm256_sub_pd(supercurrent,_mm256_mul_pd(_mm256_loadu_pd(cap1.data()),v1)),
            _mm256_mul_pd(_mm256_loadu_pd(cap2.data()),_mm256_loadu_pd(vn2.data())));
        const auto contribution=_mm256_mul_pd(_mm256_loadu_pd(stamp.data()),
            _mm256_add_pd(balance,_mm256_loadu_pd(it.data())));
        alignas(32) double local[4];
        _mm256_store_pd(local,contribution);
        for(size_t lane=0;lane<4;++lane) { rhs[current[lane]]=local[lane]; }
        _mm256_storeu_pd(vn2.data(),v1);
    }
};
#endif

} // namespace JoSIM::detail

#endif
