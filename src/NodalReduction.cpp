// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#include "JoSIM/NodalReduction.hpp"
#include "JoSIM/NumericChecks.hpp"
#include <algorithm>
#include <cfenv>
#include <cmath>
#include <map>
#include <limits>
#include <set>
using namespace JoSIM::detail;

bool NodalReduction::build(const std::vector<int64_t>& offsets,const std::vector<int64_t>& columns,
                           const std::vector<double>& values,const std::vector<uint8_t>& kinds,std::vector<bool> needed,
                           const std::vector<bool>& rhsWritten) {
    *this=NodalReduction{};
    const size_t n=kinds.size();
    if (!n || offsets.size()!=n+1) { return false; }
    // A plan with a stamp mask is evaluated on RHS vectors whose absent
    // components are always positive zero. The sums start at positive zero.
    const bool omitZero=rhsWritten.size()==n && std::fegetround()==FE_TONEAREST;
    const auto read_rhs=[&](size_t slot) { return !omitZero || rhsWritten[slot]; };
    std::vector<std::map<size_t,double>> rows(n);
    std::vector<std::set<size_t>> incoming(n);
    for(size_t i=0;i<n;++i) {
        for(auto k=offsets[i];k<offsets[i+1];++k) { rows[i][columns[k]]+=values[k]; }
        for(auto it=rows[i].begin();it!=rows[i].end();) {
            if(it->second==0) { it=rows[i].erase(it); }
            else { incoming[it->first].insert(i);++it; }
        }
    }
    // Coupled remaining inductors need a block elimination and retain KLU.
    for(size_t i=0;i<n;++i) {
        if(kinds[i]!=4) { continue; }
        for(const auto& term:rows[i]) {
            if(term.first!=i && kinds[term.first]==4) { return false; }
        }
    }
    size_t entries=0,work=0;
    for(const auto& row:rows) { entries+=row.size(); }
    const size_t entryLimit=std::max<size_t>(values.size()*8,n*16);
    const size_t workLimit=std::max<size_t>(values.size()*128,1000000);
    std::vector<bool> eliminated(n,false);
    const auto eliminate=[&](size_t pivot) {
        const auto found=rows[pivot].find(pivot);
        if(found==rows[pivot].end() || !std::isfinite(found->second)) { return false; }
        double scale=0;
        for(const auto& term:rows[pivot]) { scale=std::max(scale,std::abs(term.second)); }
        const double diagonal=found->second,inverse=1.0/diagonal;
        if(!std::isfinite(inverse) || std::abs(diagonal)<1e-14*scale || diagonal==0) { return false; }
        Operation op{pivot,0,incoming_.size(),0,outgoing_.size(),0,inverse,false};
        for(const auto& term:rows[pivot]) {
            if(term.first!=pivot) { outgoing_.push_back({term.first,term.second*inverse}); }
        }
        op.outgoingEnd=outgoing_.size();
        const auto dependents=incoming[pivot];
        for(auto row:dependents) {
            if(row==pivot) { continue; }
            const double coefficient=rows[row].at(pivot);
            incoming_.push_back({row,coefficient});
            rows[row].erase(pivot);--entries;
            for(size_t j=op.outgoingBegin;j<op.outgoingEnd;++j) {
                if(++work>workLimit) { return false; }
                const auto& term=outgoing_[j];
                const auto before=rows[row].find(term.index);
                const double old=before==rows[row].end()?0.0:before->second;
                const double next=old-coefficient*term.value;
                if(!std::isfinite(next)) { return false; }
                if(next==0) {
                    if(before!=rows[row].end()) { rows[row].erase(before);incoming[term.index].erase(row);--entries; }
                } else {
                    rows[row][term.index]=next;
                    if(before==rows[row].end()) { incoming[term.index].insert(row);++entries; }
                }
                if(entries>entryLimit) { return false; }
            }
        }
        op.incomingEnd=incoming_.size();operations_.push_back(op);
        for(const auto& term:rows[pivot]) { incoming[term.first].erase(pivot); }
        entries-=rows[pivot].size();rows[pivot].clear();incoming[pivot].clear();eliminated[pivot]=true;
        return true;
    };
    for(uint8_t kind:{1,2,3,4,6,7}) {
        for(size_t i=0;i<n;++i) { if(kinds[i]==kind && !eliminate(i)) { return false; } }
    }
    for(size_t current=0;current<n;++current) {
        if(kinds[current]!=5) { continue; }
        // A grounded ideal source prescribes exactly one node phase. Exchange
        // its constraint and KCL equations, then eliminate the two scalar pivots.
        if(rows[current].size()!=1) { return false; }
        const size_t node=rows[current].begin()->first;
        if(kinds[node]!=0 || eliminated[node] || incoming[current]!=std::set<size_t>{node}) { return false; }
        for(const auto& term:rows[node]) { incoming[term.first].erase(node); }
        for(const auto& term:rows[current]) { incoming[term.first].erase(current); }
        rows[node].swap(rows[current]);
        for(const auto& term:rows[node]) { incoming[term.first].insert(node); }
        for(const auto& term:rows[current]) { incoming[term.first].insert(current); }
        operations_.push_back({node,current,0,0,0,0,0,true});
        if(!eliminate(node) || !eliminate(current)) { return false; }
    }
    if(operations_.empty()) { return false; }
    std::vector<int64_t> map(n,-1);
    for(size_t i=0;i<n;++i) {
        if(!eliminated[i]) {
            if(kinds[i]!=0) { return false; }
            map[i]=retained_.size();retained_.push_back(i);
        }
    }
    rp.push_back(0);
    for(auto row:retained_) {
        for(const auto& term:rows[row]) {
            if(map[term.first]<0) { return false; }
            ci.push_back(map[term.first]);nz.push_back(term.second);
        }
        rp.push_back(ci.size());
    }
    if(needed.empty()) { needed.assign(n,true); }
    if(needed.size()!=n) { return false; }
    // Compile the elimination sequence into sparse affine maps. Runtime
    // projection and reconstruction then have no pivot-dependency traversal.
    using Expression=std::map<size_t,double>;
    std::vector<Expression> transformed(n),solvedB(n),solvedX(n);
    for(size_t i=0;i<n;++i) { transformed[i][i]=1; }
    size_t compileWork=0;
    const auto accumulate=[&](Expression& destination,const Expression& source,double multiplier) {
        for(const auto& term:source) {
            if(++compileWork>workLimit*4) { return false; }
            const double next=destination[term.first]+multiplier*term.second;
            if(!std::isfinite(next)) { return false; }
            if(next==0) { destination.erase(term.first); } else { destination[term.first]=next; }
        }
        return destination.size()<=entryLimit;
    };
    for(const auto& op:operations_) {
        if(op.swap) { transformed[op.pivot].swap(transformed[op.other]);continue; }
        for(auto& term:transformed[op.pivot]) {
            term.second*=op.inverse;if(!std::isfinite(term.second)) { return false; }
        }
        for(size_t j=op.incomingBegin;j<op.incomingEnd;++j) {
            const auto& term=incoming_[j];
            if(!accumulate(transformed[term.index],transformed[op.pivot],-term.value)) { return false; }
        }
    }
    forwardOffsets_.push_back(0);
    for(size_t i=0;i<retained_.size();++i) {
        const auto original=retained_[i];solvedX[original][i]=1;
        for(const auto& term:transformed[original]) {
            if(read_rhs(term.first)) { forward_.push_back({term.first,term.second}); }
        }
        forwardOffsets_.push_back(forward_.size());
    }
    for(size_t row=0;row<retained_.size();++row) {
        const auto width=forwardOffsets_[row+1]-forwardOffsets_[row];
        rowsByWidth_[std::min(width,shortRowMax_+1)].push_back(row);
    }
    for(size_t k=operations_.size();k-->0;) {
        const auto& op=operations_[k];if(op.swap) { continue; }
        solvedB[op.pivot]=transformed[op.pivot];
        for(size_t j=op.outgoingBegin;j<op.outgoingEnd;++j) {
            const auto& term=outgoing_[j];
            if(!accumulate(solvedB[op.pivot],solvedB[term.index],-term.value)
                || !accumulate(solvedX[op.pivot],solvedX[term.index],-term.value)) { return false; }
        }
    }
    for(size_t i=0;i<n;++i) {
        if(!eliminated[i]) { continue; }
        Formula formula{i,reconstructB_.size(),0,reconstructX_.size(),0};
        double gain=0;
        for(const auto& term:solvedB[i]) {
            if(read_rhs(term.first)) { reconstructB_.push_back({term.first,term.second}); }
            gain+=std::abs(term.second);
        }
        for(const auto& term:solvedX[i]) { reconstructX_.push_back({term.first,term.second});gain+=std::abs(term.second); }
        formula.bEnd=reconstructB_.size();formula.xEnd=reconstructX_.size();
        reconstructionGain_=std::max(reconstructionGain_,gain);formulas_.push_back(formula);
        if(needed[i]) { observed_.push_back(formula); }
    }
    // The compile-time pivot representation is no longer needed in the loop.
    std::vector<Operation>().swap(operations_);std::vector<Term>().swap(incoming_);std::vector<Term>().swap(outgoing_);
    rhs.resize(retained_.size());active_=true;return true;
}

void NodalReduction::project(std::vector<double>& full) {
    input_=full;
    project_from(input_);
}
template<size_t width> void NodalReduction::project_short(const double* input) {
    for(const size_t row:rowsByWidth_[width]) {
        const auto* terms=forward_.data()+forwardOffsets_[row];
        double value=0.0;
        for(size_t j=0;j<width;++j) {
            value+=terms[j].value*input[terms[j].index];
        }
        rhs[row]=value;
    }
}
void NodalReduction::project_from(const std::vector<double>& input) {
    project_short<0>(input.data());
    project_short<1>(input.data());
    project_short<2>(input.data());
    project_short<3>(input.data());
    project_short<4>(input.data());
    project_short<5>(input.data());
    project_short<6>(input.data());
    project_short<7>(input.data());
    project_short<8>(input.data());
    for(const size_t row:rowsByWidth_[shortRowMax_+1]) {
        double value=0;
        for(size_t j=forwardOffsets_[row];j<forwardOffsets_[row+1];++j) {
            const auto& term=forward_[j];value+=term.value*input[term.index];
        }
        rhs[row]=value;
    }
}
void NodalReduction::bind_projection_layout(const std::vector<int64_t>& permutation) {
    layoutOffsets_.clear();layoutForward_.clear();layoutRetained_.clear();
    layoutOffsets_.reserve(permutation.size()+1);
    layoutForward_.reserve(forward_.size());layoutRetained_.reserve(permutation.size());
    std::vector<size_t> placed(permutation.size());
    layoutOffsets_.push_back(0);
    for(size_t slot=0;slot<permutation.size();++slot) {
        const size_t row=permutation[slot];
        placed[row]=slot;
        layoutRetained_.push_back(retained_[row]);
        layoutForward_.insert(layoutForward_.end(),forward_.begin()+forwardOffsets_[row],
                              forward_.begin()+forwardOffsets_[row+1]);
        layoutOffsets_.push_back(layoutForward_.size());
    }
    layoutReconstructX_=reconstructX_;
    for(auto& term:layoutReconstructX_) { term.index=placed[term.index]; }
}
void NodalReduction::project_scaled(const std::vector<double>& input,const std::vector<double>& scales,
                                    std::vector<double>& work) const {
    for(size_t slot=0;slot<scales.size();++slot) {
        double value=0.0;
        for(size_t j=layoutOffsets_[slot];j<layoutOffsets_[slot+1];++j) {
            const auto& term=layoutForward_[j];
            value+=term.value*input[term.index];
        }
        work[slot]=value*scales[slot];
    }
}
void NodalReduction::expand(std::vector<double>& full,bool reconstructAll) const {
    expand_into(input_,full,reconstructAll);
}
bool NodalReduction::expand_into(const std::vector<double>& input,std::vector<double>& output,
                                bool reconstructAll,const std::vector<double>* layoutRhs) const {
    const auto& reduced=layoutRhs?*layoutRhs:rhs;
    const auto& retained=layoutRhs?layoutRetained_:retained_;
    const auto& termsX=layoutRhs?layoutReconstructX_:reconstructX_;
    // Direct affine formulas preserve every requested unknown. A conservative
    // bound forces hidden-current reconstruction whenever overflow is possible.
    bool certified=false;
    if(!reconstructAll) {
        const double limit=std::numeric_limits<double>::max()/reconstructionGain_/4;
        reconstructAll=!std::isfinite(reconstructionGain_)
            || !bounded_values(input.data(),input.size(),limit)
            || !bounded_values(reduced.data(),reduced.size(),limit);
        // The factor-of-four headroom covers rounding in the magnitude
        // sum and reconstruction operations. Keep the explicit output
        // scan for infinite thresholds and potential overflow paths.
        constexpr uint64_t roundingHeadroomTerms=uint64_t{1}<<48;
        certified=!reconstructAll && std::isfinite(limit)
            && reconstructB_.size()<roundingHeadroomTerms && reconstructX_.size()<roundingHeadroomTerms;
    }
    for(size_t i=0;i<retained.size();++i) { output[retained[i]]=reduced[i]; }
    const auto& formulas=reconstructAll?formulas_:observed_;
    for(const auto& formula:formulas) {
        double value=0;
        for(size_t j=formula.bBegin;j<formula.bEnd;++j) {
            const auto& term=reconstructB_[j];value+=term.value*input[term.index];
        }
        for(size_t j=formula.xBegin;j<formula.xEnd;++j) {
            const auto& term=termsX[j];value+=term.value*reduced[term.index];
        }
        output[formula.variable]=value;
    }
    return certified;
}
