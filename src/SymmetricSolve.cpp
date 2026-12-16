// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#include "JoSIM/SymmetricSolve.hpp"
#include "JoSIM/NodalReduction.hpp"
#include "JoSIM/SymbolicCache.hpp"
#include "SeparatorOrdering.hpp"
#include <deque>
#include <suitesparse/amd.h>
#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <limits>
#if (defined(__GNUC__) || defined(__clang__)) && (defined(__x86_64__) || defined(__i386__))
#include <immintrin.h>
#define JOSIM_AVX2_SWEEP 1
#endif
using namespace JoSIM::detail;
#if defined(JOSIM_AVX2_SWEEP)
__attribute__((always_inline,target("avx2")))
static inline __m256d load_indexed(const double* x,const std::array<int32_t,4>& i) {
    const auto low=_mm_set_pd(x[i[1]],x[i[0]]);
    const auto high=_mm_set_pd(x[i[3]],x[i[2]]);
    return _mm256_insertf128_pd(_mm256_castpd128_pd256(low),high,1);
}
#endif

bool SymmetricSolve::factor(const std::vector<int64_t>& rp,const std::vector<int64_t>& ci,
                            const std::vector<double>& nz) {
    bool reordered=false;
    if (factor_ordered(rp,ci,nz,true,reordered)) { return true; }
    return reordered && factor_ordered(rp,ci,nz,false,reordered);
}

bool SymmetricSolve::factor_ordered(const std::vector<int64_t>& rp,const std::vector<int64_t>& ci,
                                    const std::vector<double>& nz,bool trySeparators,bool& reordered) {
    *this=SymmetricSolve{};
    reordered=false;
    const size_t n=rp.size()-1;
    if(!n) { return true; }
    bool canPack=false;
#ifdef JOSIM_AVX2_SWEEP
    canPack=n>=96 && n<=static_cast<size_t>(std::numeric_limits<int32_t>::max())
        && __builtin_cpu_supports("avx2");
#endif
    trySeparators=trySeparators && canPack;
    std::vector<std::map<size_t,double>> matrix(n);
    for(size_t i=0;i<n;++i) {
        for(auto k=rp[i];k<rp[i+1];++k) { matrix[i][ci[k]]+=nz[k]; }
    }
    scale_.resize(n);
    for(size_t i=0;i<n;++i) {
        const auto diag=matrix[i].find(i);
        if(diag==matrix[i].end() || !std::isfinite(diag->second) || diag->second<=0) { return false; }
        scale_[i]=1/std::sqrt(diag->second);
        for(const auto& term:matrix[i]) {
            const auto other=matrix[term.first].find(i);
            if(!std::isfinite(term.second) || other==matrix[term.first].end() || other->second!=term.second) { return false; }
        }
    }
    struct Pattern {
        std::vector<int64_t> rows,columns,permutation,offsets,indices;
        std::vector<std::vector<std::pair<size_t,size_t>>> predecessors;
        bool trySeparators,reordered;
    };
    static thread_local std::deque<Pattern> cache;
    const auto cached=std::find_if(cache.begin(),cache.end(),[&](const Pattern& p){
        return p.trySeparators==trySeparators && p.rows==rp && p.columns==ci;
    });
    std::vector<size_t> inverse(n);
    if(cached!=cache.end()) {
        ++symbolicCacheHits;
        reordered=cached->reordered;
        permutation_=cached->permutation;offsets_=cached->offsets;indices_=cached->indices;predecessors_=cached->predecessors;
        for(size_t i=0;i<n;++i) { inverse[permutation_[i]]=i; }
        lower_.resize(indices_.size());diagonal_.resize(n);work_.resize(n);
    } else {
        permutation_.resize(n);
        if(amd_l_order(n,rp.data(),ci.data(),permutation_.data(),nullptr,nullptr)<0) { return false; }
        reordered=trySeparators && order_by_separators(rp,ci,permutation_);
        for(size_t i=0;i<n;++i) { inverse[permutation_[i]]=i; }
        std::vector<std::set<size_t>> pattern(n);
        for(size_t old=0;old<n;++old) {
            const auto i=inverse[old];
            for(const auto& term:matrix[old]) {
                const auto j=inverse[term.first];if(i>j) { pattern[j].insert(i); }
            }
        }
        size_t count=0,operations=0;
        const size_t entryLimit=std::max<size_t>(nz.size()*16,n*32);
        const size_t operationLimit=std::max<size_t>(nz.size()*512,1000000);
        offsets_.push_back(0);
        for(size_t k=0;k<n;++k) {
            const auto& neighbors=pattern[k];
            for(auto i=neighbors.begin();i!=neighbors.end();++i) {
                for(auto j=std::next(i);j!=neighbors.end();++j) {
                    if(++operations>operationLimit) { return false; }
                    pattern[*i].insert(*j);
                }
            }
            count+=neighbors.size();if(count>entryLimit) { return false; }
            indices_.insert(indices_.end(),neighbors.begin(),neighbors.end());offsets_.push_back(indices_.size());
        }
        lower_.resize(indices_.size());diagonal_.resize(n);work_.resize(n);
        predecessors_.resize(n);
        for(size_t j=0;j<n;++j) {
            for(auto p=offsets_[j];p<offsets_[j+1];++p) { predecessors_[indices_[p]].push_back({j,p}); }
        }
        if(cache.size()==8) { cache.pop_front(); }
        cache.push_back({rp,ci,permutation_,offsets_,indices_,predecessors_,trySeparators,reordered});
    }
    double minimum=1,maximum=0;
    for(size_t k=0;k<n;++k) {
        work_[k]=0;
        for(auto p=offsets_[k];p<offsets_[k+1];++p) { work_[indices_[p]]=0; }
        const auto old=permutation_[k];
        for(const auto& term:matrix[old]) {
            const auto i=inverse[term.first];
            if(i>=k) { work_[i]=term.second*scale_[old]*scale_[term.first]; }
        }
        for(const auto& previous:predecessors_[k]) {
            const auto j=previous.first,position=previous.second;
            const double multiplier=lower_[position]*diagonal_[j];
            work_[k]-=lower_[position]*multiplier;
            for(auto p=position+1;p<offsets_[j+1];++p) { work_[indices_[p]]-=lower_[p]*multiplier; }
        }
        const double pivot=work_[k];
        if(!std::isfinite(pivot) || pivot<=0) { return false; }
        diagonal_[k]=pivot;minimum=std::min(minimum,pivot);maximum=std::max(maximum,pivot);
        for(auto p=offsets_[k];p<offsets_[k+1];++p) {
            lower_[p]=work_[indices_[p]]/pivot;if(!std::isfinite(lower_[p])) { return false; }
        }
    }
    if(minimum<1e-12*maximum) { return false; }
#ifdef JOSIM_AVX2_SWEEP
    if (canPack) { make_sweeps(); }
#endif
    if (reordered && !vectorSweep_) { return false; }
    if (!vectorSweep_) {
        layoutScale_.resize(n);
        for (size_t k=0;k<n;++k) { layoutScale_[k]=scale_[permutation_[k]]; }
    }
    return true;
}

#ifdef JOSIM_AVX2_SWEEP
void SymmetricSolve::make_sweeps() {
    const size_t n=diagonal_.size();
    const auto make=[&](SweepPlan& plan,bool forward) {
        const auto width=[&](size_t row) -> size_t {
            return forward?predecessors_[row].size():offsets_[row+1]-offsets_[row];
        };
        const auto term=[&](size_t row,size_t j)->std::pair<int32_t,double> {
            if(forward) {
                const auto [column,position]=predecessors_[row][j];
                return {static_cast<int32_t>(column),lower_[position]};
            }
            const auto position=offsets_[row]+j;
            return {static_cast<int32_t>(indices_[position]),lower_[position]};
        };
        // Rows at the same depth never depend on each other. Group rows of
        // equal width within a level while preserving each row's term order.
        std::vector<size_t> depth(n,0);
        std::vector<std::vector<int32_t>> levels;
        size_t active=0,packed=0;
        for(size_t i=0;i<n;++i) {
            const auto row=forward?i:n-1-i;
            const auto count=width(row);
            if(!count) { continue; }
            ++active;
            size_t level=1;
            for(size_t j=0;j<count;++j) { level=std::max(level,depth[term(row,j).first]+1); }
            depth[row]=level;
            if(levels.size()<=level) { levels.resize(level+1); }
            levels[level].push_back(static_cast<int32_t>(row));
        }
        for(auto& rows:levels) {
            std::stable_sort(rows.begin(),rows.end(),[&](int32_t a,int32_t b) { return width(a)<width(b); });
            for(size_t i=0;i<rows.size();) {
                const bool pack=rows.size()-i>=4;
                const size_t count=pack?width(rows[i+3]):0;
                SweepJob job{{rows[i],0,0,0},plan.terms.size(),0,pack};
                if(pack) {
                    for(size_t lane=1;lane<4;++lane) { job.rows[lane]=rows[i+lane]; }
                    for(size_t j=0;j<count;++j) {
                        LaneTerm packedTerm;
                        for(size_t lane=0;lane<4;++lane) {
                            if(j<width(rows[i+lane])) {
                                const auto [column,coefficient]=term(job.rows[lane],j);
                                packedTerm.indices[lane]=column;
                                packedTerm.coefficients[lane]=coefficient;
                            } else {
                                packedTerm.indices[lane]=0;
                                packedTerm.coefficients[lane]=0.0;
                            }
                        }
                        plan.terms.push_back(packedTerm);
                    }
                    packed+=4;
                    i+=4;
                } else {
                    // Scalar rows reuse the original sparse factor arrays.
                    ++i;
                }
                job.end=plan.terms.size();
                plan.jobs.push_back(job);
            }
        }
        return active && packed>=active/2;
    };
    vectorSweep_=make(forwardPlan_,true) && make(backwardPlan_,false);
    if(!vectorSweep_) { forwardPlan_=SweepPlan{};backwardPlan_=SweepPlan{};return; }
    // Lay out each forward packet contiguously. The backward sweep reuses
    // these slots in reverse dependency order.
    std::vector<size_t> layout;
    layout.reserve(n);
    for(size_t row=0;row<n;++row) {
        if(predecessors_[row].empty()) { layout.push_back(row); }
    }
    for(const auto& job:forwardPlan_.jobs) {
        for(size_t lane=0;lane<(job.packed?4:1);++lane) { layout.push_back(job.rows[lane]); }
    }
    placed_.resize(n);layoutPermutation_.resize(n);layoutScale_.resize(n);layoutDiagonal_.resize(n);
    for(size_t slot=0;slot<n;++slot) {
        const auto row=layout[slot];
        placed_[row]=slot;
        layoutPermutation_[slot]=permutation_[row];
        layoutScale_[slot]=scale_[permutation_[row]];
        layoutDiagonal_[slot]=diagonal_[row];
    }
    layoutInverse_.reserve(n);
    for (auto diagonal:layoutDiagonal_) {
        const double inverse=1.0/diagonal;
        if (!std::isnormal(inverse)) { layoutInverse_.clear(); break; }
        layoutInverse_.push_back(inverse);
    }
    const auto contiguous=[](const std::array<int32_t,4>& slots) {
        return slots[1]-slots[0]==1 && slots[2]-slots[1]==1 && slots[3]-slots[2]==1;
    };
    for(auto* plan:{&forwardPlan_,&backwardPlan_}) {
        for(auto& job:plan->jobs) {
            job.originalRow=job.rows[0];
            for(size_t lane=0;lane<(job.packed?4:1);++lane) { job.rows[lane]=placed_[job.rows[lane]]; }
            if (!job.packed) { continue; }
            std::array<size_t,4> lanes{0,1,2,3};
            if (plan==&backwardPlan_) {
                std::sort(lanes.begin(),lanes.end(),[&](size_t a,size_t b) { return job.rows[a]<job.rows[b]; });
                const auto rows=job.rows;
                for (size_t lane=0;lane<4;++lane) { job.rows[lane]=rows[lanes[lane]]; }
            }
            job.contiguous=contiguous(job.rows);
            for (size_t i=job.begin;i<job.end;++i) {
                auto& term=plan->terms[i];
                const auto original=term;
                for (size_t lane=0;lane<4;++lane) {
                    term.indices[lane]=placed_[original.indices[lanes[lane]]];
                    term.coefficients[lane]=original.coefficients[lanes[lane]];
                }
                if(contiguous(term.indices)) { term.indices[0]=-1-term.indices[0]; }
            }
        }
    }
}

template<bool forward>
__attribute__((target("avx2")))
void SymmetricSolve::run_sweep(const SweepPlan& plan) {
    for(const auto& job:plan.jobs) {
        const auto row=job.rows[0];
        if(job.packed) {
            auto value=(forward || job.contiguous)?_mm256_loadu_pd(work_.data()+row):load_indexed(work_.data(),job.rows);
            for(size_t j=job.begin;j<job.end;++j) {
                const auto& term=plan.terms[j];
                const auto previous=term.indices[0]<0
                    ?_mm256_loadu_pd(work_.data()+(-1-term.indices[0]))
                    :load_indexed(work_.data(),term.indices);
                value=_mm256_sub_pd(value,_mm256_mul_pd(_mm256_loadu_pd(term.coefficients.data()),previous));
            }
            if(forward || job.contiguous) { _mm256_storeu_pd(work_.data()+row,value); }
            else {
                alignas(32) double values[4];
                _mm256_store_pd(values,value);
                for(size_t lane=0;lane<4;++lane) { work_[job.rows[lane]]=values[lane]; }
            }
        } else if(forward) {
            double value=work_[row];
            for(const auto& [column,position]:predecessors_[job.originalRow]) { value-=lower_[position]*work_[placed_[column]]; }
            work_[row]=value;
        } else {
            double value=work_[row];
            for(auto j=offsets_[job.originalRow];j<offsets_[job.originalRow+1];++j) { value-=lower_[j]*work_[placed_[indices_[j]]]; }
            work_[row]=value;
        }
    }
}
#endif

void SymmetricSolve::pack_projection(NodalReduction& reduction) const {
    reduction.bind_projection_layout(vectorSweep_ ? layoutPermutation_ : permutation_);
}
const std::vector<double>& SymmetricSolve::solve_projected(const NodalReduction& reduction,
                                                           const std::vector<double>& input) {
    reduction.project_scaled(input,layoutScale_,work_);
#ifdef JOSIM_AVX2_SWEEP
    if (vectorSweep_) {
        run_sweep<true>(forwardPlan_);
        if (layoutInverse_.size()==work_.size()) {
            for(size_t k=0;k<work_.size();++k) { work_[k]*=layoutInverse_[k]; }
        } else {
            for(size_t k=0;k<work_.size();++k) { work_[k]/=layoutDiagonal_[k]; }
        }
        run_sweep<false>(backwardPlan_);
    } else
#endif
    { solve_scalar(); }
    for(size_t k=0;k<layoutScale_.size();++k) { work_[k]*=layoutScale_[k]; }
    return work_;
}
void SymmetricSolve::solve(std::vector<double>& rhs) {
    const size_t n=permutation_.size();
#ifdef JOSIM_AVX2_SWEEP
    if(vectorSweep_) {
        for(size_t k=0;k<n;++k) { work_[k]=rhs[layoutPermutation_[k]]*layoutScale_[k]; }
        run_sweep<true>(forwardPlan_);
        for(size_t k=0;k<n;++k) { work_[k]/=layoutDiagonal_[k]; }
        run_sweep<false>(backwardPlan_);
        for(size_t k=0;k<n;++k) { rhs[layoutPermutation_[k]]=work_[k]*layoutScale_[k]; }
        return;
    }
#endif
    for(size_t k=0;k<n;++k) { const auto old=permutation_[k];work_[k]=rhs[old]*scale_[old]; }
    solve_scalar();
    for(size_t k=0;k<n;++k) { const auto old=permutation_[k];rhs[old]=work_[k]*scale_[old]; }
}

void SymmetricSolve::solve_scalar() {
    const size_t n=permutation_.size();
    for(size_t k=0;k<n;++k) {
        const double value=work_[k];
        size_t p=offsets_[k], end=offsets_[k+1];
        for(;p+4<=end;p+=4) {
            work_[indices_[p]]-=lower_[p]*value;
            work_[indices_[p+1]]-=lower_[p+1]*value;
            work_[indices_[p+2]]-=lower_[p+2]*value;
            work_[indices_[p+3]]-=lower_[p+3]*value;
        }
        for(;p<end;++p) { work_[indices_[p]]-=lower_[p]*value; }
    }
    for(size_t k=0;k<n;++k) { work_[k]/=diagonal_[k]; }
    for(size_t k=n;k-->0;) {
        double value=work_[k];
        size_t p=offsets_[k], end=offsets_[k+1];
        for(;p+4<=end;p+=4) {
            value-=lower_[p]*work_[indices_[p]];
            value-=lower_[p+1]*work_[indices_[p+1]];
            value-=lower_[p+2]*work_[indices_[p+2]];
            value-=lower_[p+3]*work_[indices_[p+3]];
        }
        for(;p<end;++p) { value-=lower_[p]*work_[indices_[p]]; }
        work_[k]=value;
    }
}
