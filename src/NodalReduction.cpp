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
#include "CpuFeatures.hpp"
#if defined(JOSIM_X86) && (defined(__GNUC__) || defined(__clang__))
#define JOSIM_AVX2_AFFINE 1
#endif
using namespace JoSIM::detail;

namespace {
using SparseRow = std::vector<std::pair<size_t,double>>;
inline size_t nodal_row_lower(const SparseRow& row,size_t key) {
    if(row.size()<=16) {
        size_t i=0;
        while(i<row.size() && row[i].first<key) { ++i; }
        return i;
    }
    return static_cast<size_t>(std::lower_bound(row.begin(),row.end(),key,
        [](const auto& item,size_t value) { return item.first<value; })-row.begin());
}
inline size_t nodal_incoming_lower(const std::vector<size_t>& rows,size_t row) {
    if(rows.size()<=16) {
        size_t i=0;
        while(i<rows.size() && rows[i]<row) { ++i; }
        return i;
    }
    return static_cast<size_t>(std::lower_bound(rows.begin(),rows.end(),row)-rows.begin());
}
inline void nodal_incoming_insert(std::vector<size_t>& list,size_t row) {
    const size_t at=nodal_incoming_lower(list,row);
    if(at==list.size() || list[at]!=row) { list.insert(list.begin()+at,row); }
}
inline void nodal_incoming_erase(std::vector<size_t>& list,size_t row) {
    const size_t at=nodal_incoming_lower(list,row);
    if(at<list.size() && list[at]==row) { list.erase(list.begin()+at); }
}
} // namespace
#if defined(JOSIM_AVX2_AFFINE)
__attribute__((always_inline,target("avx2")))
static inline __m256d load_indexed(const double* x,const std::array<int32_t,4>& i) {
    const auto low=_mm_set_pd(x[i[1]],x[i[0]]);
    const auto high=_mm_set_pd(x[i[3]],x[i[2]]);
    return _mm256_insertf128_pd(_mm256_castpd128_pd256(low),high,1);
}
#endif

bool NodalReduction::build(const std::vector<int64_t>& offsets,const std::vector<int64_t>& columns,
                           const std::vector<double>& values,const std::vector<uint8_t>& kinds,std::vector<bool> needed,
                           const std::vector<bool>& rhsWritten,bool removeAlgebraicNodes,
                           const std::vector<size_t>& rhsAliases,bool reduceCoupledInductors) {
    *this=NodalReduction{};
    const size_t n=kinds.size();
    if (!n || offsets.size()!=n+1 || (!rhsAliases.empty() && rhsAliases.size()!=n)
        || std::any_of(rhsAliases.begin(),rhsAliases.end(),[&](size_t row) { return row>=n; })) { return false; }
    // A plan with a stamp mask is evaluated on RHS vectors whose absent
    // components are always positive zero. The sums start at positive zero.
    const bool omitZero=rhsWritten.size()==n && std::fegetround()==FE_TONEAREST;
    const auto read_rhs=[&](size_t slot) { return !omitZero || rhsWritten[slot]; };
    using Row=std::vector<std::pair<size_t,double>>;
    std::vector<Row> rows(n);
    std::vector<std::vector<size_t>> incoming(n);
    bool coupledInductors=false;
    std::vector<size_t> columnCounts(n,0);
    for(size_t i=0;i<n;++i) {
        rows[i].reserve(static_cast<size_t>(offsets[i+1]-offsets[i]));
        for(auto k=offsets[i];k<offsets[i+1];++k) {
            const auto column=columns[k];
            rows[i].emplace_back(column,values[k]);
            if(column<n) { ++columnCounts[column]; }
        }
        auto& row=rows[i];
        std::sort(row.begin(),row.end(),[](const auto& a,const auto& b) { return a.first<b.first; });
        size_t write=0;
        for(const auto& term:row) {
            if(write && row[write-1].first==term.first) { row[write-1].second+=term.second; }
            else { row[write++]=term; }
        }
        row.resize(write);
        size_t kept=0;
        for(size_t j=0;j<row.size();++j) {
            if(row[j].second!=0) { if(kept!=j) { row[kept]=row[j]; } ++kept; }
        }
        row.resize(kept);
    }
    for(size_t column=0;column<n;++column) { incoming[column].reserve(columnCounts[column]); }
    size_t entries=0,work=0;
    for(size_t i=0;i<n;++i) {
        for(const auto& term:rows[i]) {
            incoming[term.first].push_back(i);
            coupledInductors |= kinds[i]==4 && kinds[term.first]==4 && term.first!=i;
            ++entries;
        }
    }
    // Coupled remaining inductors need a block elimination and retain KLU.
    // Keep the historical fallback unless the caller explicitly opts in.
    if(coupledInductors && !reduceCoupledInductors) { return false; }
    const size_t entryLimit=std::max<size_t>(values.size()*8,n*16);
    const size_t workLimit=std::max<size_t>(values.size()*128,1000000);
    std::vector<bool> eliminated(n,false);
    const auto eliminate=[&](size_t pivot,bool symmetricPivot=false) {
        const size_t diagonalAt=nodal_row_lower(rows[pivot],pivot);
        if(diagonalAt==rows[pivot].size() || rows[pivot][diagonalAt].first!=pivot
            || !std::isfinite(rows[pivot][diagonalAt].second)) { return false; }
        double scale=0;
        for(const auto& term:rows[pivot]) { scale=std::max(scale,std::abs(term.second)); }
        const double diagonal=rows[pivot][diagonalAt].second,inverse=1.0/diagonal;
        if(!std::isfinite(inverse) || std::abs(diagonal)<1e-14*scale || diagonal==0) { return false; }
        Operation op{pivot,0,incoming_.size(),0,outgoing_.size(),0,inverse,false};
        for(const auto& term:rows[pivot]) {
            if(term.first!=pivot) { outgoing_.push_back({term.first,term.second*inverse}); }
        }
        op.outgoingEnd=outgoing_.size();
        const auto dependents=incoming[pivot];
        for(auto row:dependents) {
            if(row==pivot) { continue; }
            const size_t pivotAt=nodal_row_lower(rows[row],pivot);
            if(pivotAt==rows[row].size() || rows[row][pivotAt].first!=pivot) { return false; }
            const double coefficient=rows[row][pivotAt].second;
            incoming_.push_back({row,coefficient});
            rows[row].erase(rows[row].begin()+pivotAt);--entries;
            size_t outIndex=op.outgoingBegin;
            for(const auto& pivotTerm:rows[pivot]) {
                if(pivotTerm.first==pivot) { continue; }
                if(++work>workLimit) { return false; }
                const auto& term=outgoing_[outIndex++];
                const size_t beforeAt=nodal_row_lower(rows[row],term.index);
                const bool before=beforeAt<rows[row].size() && rows[row][beforeAt].first==term.index;
                const double old=before?rows[row][beforeAt].second:0.0;
                // For a symmetric node pivot, form both off-diagonal updates
                // in the same floating-point order.
                const double contribution=symmetricPivot && row>term.index
                    ? pivotTerm.second*(coefficient*inverse) : coefficient*term.value;
                const double next=old-contribution;
                if(!std::isfinite(next)) { return false; }
                if(next==0) {
                    if(before) {
                        rows[row].erase(rows[row].begin()+beforeAt);
                        nodal_incoming_erase(incoming[term.index],row);
                        --entries;
                    }
                } else {
                    if(before) { rows[row][beforeAt].second=next; }
                    else {
                        rows[row].insert(rows[row].begin()+beforeAt,{term.index,next});
                        nodal_incoming_insert(incoming[term.index],row);
                        ++entries;
                    }
                }
                if(entries>entryLimit) { return false; }
            }
        }
        op.incomingEnd=incoming_.size();operations_.push_back(op);
        for(const auto& term:rows[pivot]) { nodal_incoming_erase(incoming[term.first],pivot); }
        entries-=rows[pivot].size();rows[pivot].clear();incoming[pivot].clear();eliminated[pivot]=true;
        return true;
    };
    for(uint8_t kind:{1,2,3,4,6,7}) {
        for(size_t i=0;i<n;++i) {
            if(kinds[i]!=kind) { continue; }
            if(kind==1) {
                const size_t at=nodal_row_lower(rows[i],i);
                if(at==rows[i].size() || rows[i][at].first!=i) { continue; }
            }
            if(kind==4 && (rows[i].size()>32 || incoming[i].size()>32)) { return false; }
            if(!eliminate(i,kind==4)) { return false; }
        }
    }
    for(size_t current=0;current<n;++current) {
        if(kinds[current]!=5 && !(kinds[current]==1 && !eliminated[current])) { continue; }
        if(rows[current].size()!=1) { return false; }
        const size_t node=rows[current][0].first;
        if(kinds[node]!=0 || eliminated[node] || incoming[current].size()!=1
            || incoming[current][0]!=node) { return false; }
        for(const auto& term:rows[node]) { nodal_incoming_erase(incoming[term.first],node); }
        for(const auto& term:rows[current]) { nodal_incoming_erase(incoming[term.first],current); }
        rows[node].swap(rows[current]);
        for(const auto& term:rows[node]) { nodal_incoming_insert(incoming[term.first],node); }
        for(const auto& term:rows[current]) { nodal_incoming_insert(incoming[term.first],current); }
        operations_.push_back({node,current,0,0,0,0,0,true});
        if(!eliminate(node) || !eliminate(current)) { return false; }
    }
    // Coupled-inductor groups already create a denser reduced graph. Node
    // elimination there adds more transform traffic than solve work saved.
    if (removeAlgebraicNodes && !coupledInductors && needed.size()==n) {
        const auto eligible_node=[&](size_t node,size_t width) {
            if (eliminated[node] || kinds[node]!=0 || rows[node].size()>width
                || incoming[node].size()!=rows[node].size()) { return false; }
            const size_t at=nodal_row_lower(rows[node],node);
            if (at==rows[node].size() || rows[node][at].first!=node
                || rows[node][at].second<=0 || !std::isfinite(rows[node][at].second)) { return false; }
            for (const auto& [neighbor,value]:rows[node]) {
                const auto& reverseRow=rows[neighbor];
                const size_t rp=nodal_row_lower(reverseRow,node);
                if (rp==reverseRow.size() || reverseRow[rp].first!=node
                    || reverseRow[rp].second!=value) { return false; }
            }
            return true;
        };
        // Recover unobserved phases only for full residual checks.
        for (size_t node=0;node<n;++node) {
            if (needed[node] || !eligible_node(node,4)) { continue; }
            if (!eliminate(node,true)) { return false; }
            ++algebraicNodes_;
        }
        // Keep extra three-neighbor pivots for the denser coupled-inductor
        // Schur complements. On ordinary nodal graphs they can preempt the
        // smaller pivots that would have removed more rows altogether.
        const size_t maxWidth=coupledInductors?4:3;
        std::vector<bool> adjacent(n,false);
        // A second, narrower pass removes nodes unlocked by the first
        // independent set without the transform blow-up of wider cascades.
        for (unsigned pass=0;pass<2;++pass) {
            std::fill(adjacent.begin(),adjacent.end(),false);
            for (size_t node=0;node<n;++node) {
                if (adjacent[node] || !eligible_node(node,pass==0?maxWidth:2)) { continue; }
                for (const auto& term:rows[node]) { adjacent[term.first]=true; }
                if (!eliminate(node,true)) { return false; }
                ++algebraicNodes_;
            }
        }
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
    needed_=needed;
    for(size_t i=0;i<retained_.size();++i) {
        const auto variable=retained_[i];
        if(needed[variable]) { observedRetained_.push_back({i,variable}); }
    }
    // Compile the elimination sequence into sparse affine maps. Runtime
    // projection and reconstruction then have no pivot-dependency traversal.
    using Expression=SparseRow;
    std::vector<Expression> transformed(n),solvedB(n),solvedX(n);
    for(size_t i=0;i<n;++i) { transformed[i].emplace_back(i,1.0); }
    Expression scratch;
    size_t compileWork=0;
    const auto accumulate=[&](Expression& destination,const Expression& source,double multiplier) {
        if(source.empty()) { return true; }
        if(source.size()<=8) {
            for(const auto& term:source) {
                if(++compileWork>workLimit*4) { return false; }
                const size_t at=nodal_row_lower(destination,term.first);
                if(at<destination.size() && destination[at].first==term.first) {
                    const double next=destination[at].second+multiplier*term.second;
                    if(!std::isfinite(next)) { return false; }
                    if(next==0) { destination.erase(destination.begin()+at); }
                    else { destination[at].second=next; }
                } else {
                    const double next=multiplier*term.second;
                    if(!std::isfinite(next)) { return false; }
                    if(next!=0) { destination.insert(destination.begin()+at,{term.first,next}); }
                }
                if(destination.size()>entryLimit) { return false; }
            }
            return true;
        }
        scratch.clear();
        scratch.reserve(destination.size()+source.size());
        size_t i=0,j=0;
        while(i<destination.size() || j<source.size()) {
            if(j==source.size() || (i<destination.size() && destination[i].first<source[j].first)) {
                scratch.push_back(destination[i++]);
            } else if(i==destination.size() || source[j].first<destination[i].first) {
                if(++compileWork>workLimit*4) { return false; }
                const double value=multiplier*source[j].second;
                if(!std::isfinite(value)) { return false; }
                if(value!=0) { scratch.push_back({source[j].first,value}); }
                ++j;
            } else {
                if(++compileWork>workLimit*4) { return false; }
                const double next=destination[i].second+multiplier*source[j].second;
                if(!std::isfinite(next)) { return false; }
                if(next!=0) { scratch.push_back({destination[i].first,next}); }
                ++i;++j;
            }
        }
        destination.swap(scratch);
        return destination.size()<=entryLimit;
    };
    const auto emit_rhs=[&](const Expression& expression,std::vector<Term>& destination) {
        const bool aliased=!rhsAliases.empty() && std::any_of(expression.begin(),expression.end(),
            [&](const auto& term) { return term.first!=rhsAliases[term.first]; });
        if (!aliased) {
            for (const auto& term:expression) {
                if (read_rhs(term.first)) { destination.push_back({term.first,term.second}); }
            }
            return true;
        }
        Expression combined;
        for (const auto& term:expression) {
            if(read_rhs(term.first)) {
                const size_t key=rhsAliases[term.first];
                const size_t at=nodal_row_lower(combined,key);
                if(at<combined.size() && combined[at].first==key) { combined[at].second+=term.second; }
                else { combined.insert(combined.begin()+at,{key,term.second}); }
            }
        }
        for (const auto& [row,value]:combined) {
            if (!std::isfinite(value)) { return false; }
            if (value!=0) { destination.push_back({row,value}); }
        }
        return true;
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
        const auto original=retained_[i];solvedX[original].emplace_back(i,1.0);
        if (!emit_rhs(transformed[original],forward_)) { return false; }
        forwardOffsets_.push_back(forward_.size());
    }
    for(size_t row=0;row<retained_.size();++row) {
        const auto width=forwardOffsets_[row+1]-forwardOffsets_[row];
        rowsByWidth_[std::min(width,shortRowMax_+1)].push_back(row);
    }
    // Bound the affine formulas for unobserved variables without compiling
    // them. Normal runs do not reconstruct these variables, but an extreme
    // reduced value must still trigger full reconstruction rather than hiding
    // an overflowing current.
    std::vector<double> boundB(n,0.0),boundX(n,0.0);
    for(size_t i=0;i<n;++i) {
        if(!eliminated[i]) { boundX[i]=1.0;continue; }
        double sum=0.0;
        for(const auto& term:transformed[i]) {
            sum+=std::abs(term.second);
            if(!std::isfinite(sum)) { return false; }
        }
        boundB[i]=sum;
    }
    for(size_t k=operations_.size();k-->0;) {
        const auto& op=operations_[k];
        if(op.swap) { continue; }
        double b=boundB[op.pivot],x=0.0;
        for(size_t j=op.outgoingBegin;j<op.outgoingEnd;++j) {
            const auto& term=outgoing_[j];
            b+=std::abs(term.value)*boundB[term.index];
            x+=std::abs(term.value)*boundX[term.index];
        }
        if(!std::isfinite(b) || !std::isfinite(x)) { return false; }
        boundB[op.pivot]=b;boundX[op.pivot]=x;
    }
    double hiddenGain=1.0;
    for(size_t i=0;i<n;++i) {
        if(eliminated[i] && !needed_[i]) {
            hiddenGain=std::max(hiddenGain,boundB[i]+boundX[i]);
        }
    }
    if(!std::isfinite(hiddenGain)) { return false; }
    reconstructionGain_=std::max(reconstructionGain_,hiddenGain);
    // A pivot depends on variables that were eliminated after it, so what is
    // needed spreads in the order of elimination.
    std::vector<bool> reconstructNeeded=needed_;
    for(const auto& op:operations_) {
        if(op.swap || !reconstructNeeded[op.pivot]) { continue; }
        for(size_t j=op.outgoingBegin;j<op.outgoingEnd;++j) {
            reconstructNeeded[outgoing_[j].index]=true;
        }
    }
    for(size_t k=operations_.size();k-->0;) {
        const auto& op=operations_[k];
        if(op.swap || !reconstructNeeded[op.pivot]) { continue; }
        solvedB[op.pivot].swap(transformed[op.pivot]);
        for(size_t j=op.outgoingBegin;j<op.outgoingEnd;++j) {
            const auto& term=outgoing_[j];
            if(!accumulate(solvedB[op.pivot],solvedB[term.index],-term.value)
                || !accumulate(solvedX[op.pivot],solvedX[term.index],-term.value)) { return false; }
        }
    }
    for(size_t i=0;i<n;++i) {
        if(!eliminated[i] || !needed_[i]) { continue; }
        Formula formula{i,reconstructB_.size(),0,reconstructX_.size(),0};
        double gain=0;
        if (!emit_rhs(solvedB[i],reconstructB_)) { return false; }
        for(const auto& term:solvedB[i]) { gain+=std::abs(term.second); }
        for(const auto& term:solvedX[i]) { reconstructX_.push_back({term.first,term.second});gain+=std::abs(term.second); }
        formula.bEnd=reconstructB_.size();formula.xEnd=reconstructX_.size();
        reconstructionGain_=std::max(reconstructionGain_,gain);formulas_.push_back(formula);
        if(needed[i]) { observed_.push_back(formula); }
    }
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
    layoutObservedRetained_.clear();
    layoutOffsets_.reserve(permutation.size()+1);
    layoutForward_.reserve(forward_.size());layoutRetained_.reserve(permutation.size());
    std::vector<size_t> placed(permutation.size());
    layoutOffsets_.push_back(0);
    for(size_t slot=0;slot<permutation.size();++slot) {
        const size_t row=permutation[slot];
        placed[row]=slot;
        layoutRetained_.push_back(retained_[row]);
        if(needed_[retained_[row]]) { layoutObservedRetained_.push_back({slot,retained_[row]}); }
        layoutForward_.insert(layoutForward_.end(),forward_.begin()+forwardOffsets_[row],
                              forward_.begin()+forwardOffsets_[row+1]);
        layoutOffsets_.push_back(layoutForward_.size());
    }
    layoutReconstructX_=reconstructX_;
    for(auto& term:layoutReconstructX_) { term.index=placed[term.index]; }
#ifdef JOSIM_AVX2_AFFINE
    if (permutation.size()>=128 && needed_.size()<=static_cast<size_t>(std::numeric_limits<int32_t>::max())
        && cpu_has_avx2()) { make_layout_packets(); }
#endif
}

#ifdef JOSIM_AVX2_AFFINE
void NodalReduction::make_layout_packets() {
    projectionPackets_.clear(); projectionTerms_.clear(); scalarProjection_.clear();
    reconstructionPackets_.clear(); reconstructionTerms_.clear(); scalarReconstruction_.clear();
    const auto contiguous=[](const auto& slots) {
        return slots[1]==slots[0]+1 && slots[2]==slots[0]+2 && slots[3]==slots[0]+3;
    };
    const auto width_at=[&](size_t row) { return layoutOffsets_[row+1]-layoutOffsets_[row]; };
    const auto pack_projection=[&](const std::array<int32_t,4>& rows,size_t width) {
        const auto begin=projectionTerms_.size();
        for (size_t term=0;term<width;++term) {
            PacketTerm packed;
            for (size_t lane=0;lane<4;++lane) {
                const auto& source=layoutForward_[layoutOffsets_[rows[lane]]+term];
                packed.columns[lane]=static_cast<int32_t>(source.index);
                packed.weights[lane]=source.value;
            }
            if(contiguous(packed.columns)) { packed.columns[0]=-1-packed.columns[0]; }
            projectionTerms_.push_back(packed);
        }
        projectionPackets_.push_back({rows,begin,projectionTerms_.size(),contiguous(rows)});
    };
    std::map<size_t,std::vector<int32_t>> scattered;
    for (int32_t row=0;row<static_cast<int32_t>(layoutRetained_.size());) {
        const auto width=width_at(row);
        const bool adjacent=layoutRetained_.size()-row>=4 &&
            width_at(row+1)==width && width_at(row+2)==width && width_at(row+3)==width;
        if (adjacent) {
            pack_projection({row,row+1,row+2,row+3},width);
            row+=4;
        } else {
            scattered[width].push_back(row++);
        }
    }
    // Projection rows are independent, so fill groups left over from the
    // contiguous pass without changing any row's accumulation order.
    for (const auto& [width,rows]:scattered) {
        size_t i=0;
        for (;i+4<=rows.size();i+=4) { pack_projection({rows[i],rows[i+1],rows[i+2],rows[i+3]},width); }
        scalarProjection_.insert(scalarProjection_.end(),rows.begin()+i,rows.end());
    }
    std::map<std::pair<size_t,size_t>,std::vector<const Formula*>> widths;
    for (const auto& formula:observed_) {
        widths[{formula.bEnd-formula.bBegin,formula.xEnd-formula.xBegin}].push_back(&formula);
    }
    for (const auto& entry:widths) {
        const auto& width=entry.first;
        const auto& formulas=entry.second;
        size_t i=0;
        for (;i+4<=formulas.size();i+=4) {
            ReconstructionPacket packet;
            for (size_t lane=0;lane<4;++lane) { packet.variables[lane]=formulas[i+lane]->variable; }
            packet.contiguous=contiguous(packet.variables);
            packet.begin=reconstructionTerms_.size();
            const auto append=[&](size_t terms,const std::vector<Term>& from,size_t Formula::* offset) {
                for (size_t j=0;j<terms;++j) {
                    PacketTerm packed;
                    for (size_t lane=0;lane<4;++lane) {
                        const auto& term=from[(formulas[i+lane]->*offset)+j];
                        packed.columns[lane]=static_cast<int32_t>(term.index);
                        packed.weights[lane]=term.value;
                    }
                    if(contiguous(packed.columns)) { packed.columns[0]=-1-packed.columns[0]; }
                    reconstructionTerms_.push_back(packed);
                }
            };
            append(width.first,reconstructB_,&Formula::bBegin);
            packet.mid=reconstructionTerms_.size();
            append(width.second,layoutReconstructX_,&Formula::xBegin);
            packet.end=reconstructionTerms_.size();
            reconstructionPackets_.push_back(packet);
        }
        for (;i<formulas.size();++i) { scalarReconstruction_.push_back(*formulas[i]); }
    }
}

__attribute__((target("avx2")))
void NodalReduction::project_packets(const double* input,const double* scale,double* output) const {
    for (const auto& packet:projectionPackets_) {
        const auto one=[&](size_t j) __attribute__((target("avx2"))) {
            const auto& term=projectionTerms_[j];
            const auto samples=term.columns[0]<0
                ?_mm256_loadu_pd(input+(-1-term.columns[0])):load_indexed(input,term.columns);
            return _mm256_mul_pd(samples,_mm256_loadu_pd(term.weights.data()));
        };
        __m256d v0=_mm256_setzero_pd(),v1=_mm256_setzero_pd(),v2=_mm256_setzero_pd(),v3=_mm256_setzero_pd();
        size_t j=packet.begin;
        for (;j+4<=packet.end;j+=4) {
            v0=_mm256_add_pd(v0,one(j));
            v1=_mm256_add_pd(v1,one(j+1));
            v2=_mm256_add_pd(v2,one(j+2));
            v3=_mm256_add_pd(v3,one(j+3));
        }
        for (;j<packet.end;++j) { v0=_mm256_add_pd(v0,one(j)); }
        const auto value=_mm256_add_pd(_mm256_add_pd(v0,v1),_mm256_add_pd(v2,v3));
        if (packet.contiguous) {
            const auto start=packet.rows[0];
            _mm256_storeu_pd(output+start,_mm256_mul_pd(value,_mm256_loadu_pd(scale+start)));
        } else {
            const auto rows=_mm_loadu_si128(reinterpret_cast<const __m128i*>(packet.rows.data()));
            alignas(32) double results[4];
            _mm256_store_pd(results,_mm256_mul_pd(value,load_indexed(scale,packet.rows)));
            for (size_t lane=0;lane<4;++lane) { output[packet.rows[lane]]=results[lane]; }
        }
    }
}

__attribute__((target("avx2")))
bool NodalReduction::reconstruct_packets(const double* input,const double* reduced,double* output) const {
    const auto sign=_mm256_set1_pd(-0.0),maxValue=_mm256_set1_pd(std::numeric_limits<double>::max());
    auto invalid=_mm256_setzero_pd();
    for (const auto& packet:reconstructionPackets_) {
        const auto accumulate=[&](size_t begin,size_t end,const double* values) __attribute__((target("avx2"))) {
            const auto one=[&](size_t j) __attribute__((target("avx2"))) {
                const auto& term=reconstructionTerms_[j];
                const auto samples=term.columns[0]<0
                    ?_mm256_loadu_pd(values+(-1-term.columns[0])):load_indexed(values,term.columns);
                return _mm256_mul_pd(samples,_mm256_loadu_pd(term.weights.data()));
            };
            __m256d v0=_mm256_setzero_pd(),v1=_mm256_setzero_pd(),v2=_mm256_setzero_pd(),v3=_mm256_setzero_pd();
            size_t j=begin;
            for (;j+4<=end;j+=4) {
                v0=_mm256_add_pd(v0,one(j));
                v1=_mm256_add_pd(v1,one(j+1));
                v2=_mm256_add_pd(v2,one(j+2));
                v3=_mm256_add_pd(v3,one(j+3));
            }
            for (;j<end;++j) { v0=_mm256_add_pd(v0,one(j)); }
            return _mm256_add_pd(_mm256_add_pd(v0,v1),_mm256_add_pd(v2,v3));
        };
        const auto value=_mm256_add_pd(accumulate(packet.begin,packet.mid,input),
                                       accumulate(packet.mid,packet.end,reduced));
        invalid=_mm256_or_pd(invalid,_mm256_cmp_pd(_mm256_andnot_pd(sign,value),maxValue,_CMP_NLE_UQ));
        if (packet.contiguous) {
            _mm256_storeu_pd(output+packet.variables[0],value);
        } else {
            alignas(32) double results[4];
            _mm256_store_pd(results,value);
            for (size_t lane=0;lane<4;++lane) { output[packet.variables[lane]]=results[lane]; }
        }
    }
    return _mm256_movemask_pd(invalid)==0;
}
#endif

void NodalReduction::project_scaled(const std::vector<double>& input,const std::vector<double>& scales,
                                    std::vector<double>& work) const {
    const auto scalar=[&](size_t slot) {
        double value=0.0;
        for(size_t j=layoutOffsets_[slot];j<layoutOffsets_[slot+1];++j) {
            const auto& term=layoutForward_[j];
            value+=term.value*input[term.index];
        }
        work[slot]=value*scales[slot];
    };
#ifdef JOSIM_AVX2_AFFINE
    if (!projectionPackets_.empty()) {
        project_packets(input.data(),scales.data(),work.data());
        for (auto row:scalarProjection_) { scalar(row); }
        return;
    }
#endif
    for(size_t slot=0;slot<scales.size();++slot) { scalar(slot); }
}
void NodalReduction::expand(std::vector<double>& full,bool reconstructAll) const {
    expand_into(input_,full,reconstructAll);
}
bool NodalReduction::expand_into(const std::vector<double>& input,std::vector<double>& output,
                                bool reconstructAll,const std::vector<double>* layoutRhs) const {
    const auto& reduced=layoutRhs?*layoutRhs:rhs;
    const auto& retained=layoutRhs?layoutRetained_:retained_;
    const auto& termsX=layoutRhs?layoutReconstructX_:reconstructX_;
    // Direct affine formulas preserve every requested unknown. The reduced
    // vector is bounded before reconstruction; the reconstructed outputs are
    // checked for non-finite values below. Large inputs only matter through
    // those outputs, so scanning the whole input vector is unnecessary.
    bool certified=false;
    if(!reconstructAll) {
        const double limit=std::numeric_limits<double>::max()/reconstructionGain_/4;
        reconstructAll=!std::isfinite(reconstructionGain_)
            || !bounded_values(reduced.data(),reduced.size(),limit);
        constexpr uint64_t roundingHeadroomTerms=uint64_t{1}<<48;
        certified=!reconstructAll && std::isfinite(limit)
            && reconstructB_.size()<roundingHeadroomTerms && reconstructX_.size()<roundingHeadroomTerms;
    }
    if(reconstructAll) {
        // Replay the recorded eliminations numerically for full-state checks.
        // This avoids compiling affine formulas for variables that normal runs
        // never request while still validating every original equation.
        std::vector<double> values(input);
        for(const auto& op:operations_) {
            if(op.swap) { std::swap(values[op.pivot],values[op.other]); continue; }
            values[op.pivot]*=op.inverse;
            const double pivot=values[op.pivot];
            for(size_t j=op.incomingBegin;j<op.incomingEnd;++j) {
                const auto& term=incoming_[j];
                values[term.index]-=term.value*pivot;
            }
        }
        for(size_t i=0;i<retained.size();++i) { output[retained[i]]=reduced[i]; }
        for(size_t k=operations_.size();k-->0;) {
            const auto& op=operations_[k];
            if(op.swap) { continue; }
            double value=values[op.pivot];
            for(size_t j=op.outgoingBegin;j<op.outgoingEnd;++j) {
                const auto& term=outgoing_[j];
                value-=term.value*output[term.index];
            }
            output[op.pivot]=value;
        }
        return false;
    }
    bool observedFinite=true;
    const auto& selected=layoutRhs?layoutObservedRetained_:observedRetained_;
    if (reconstructAll || selected.size()*4>=retained.size()*3) {
        for(size_t i=0;i<retained.size();++i) { output[retained[i]]=reduced[i]; }
    } else {
        for(const auto& copy:selected) { output[copy.variable]=reduced[copy.slot]; }
    }
    const auto* formulas=&observed_;
#ifdef JOSIM_AVX2_AFFINE
    if (layoutRhs && !reconstructionPackets_.empty()) {
        observedFinite=reconstruct_packets(input.data(),reduced.data(),output.data());
        formulas=&scalarReconstruction_;
    }
#endif
    for(const auto& formula:*formulas) {
        double value=0;
        for(size_t j=formula.bBegin;j<formula.bEnd;++j) {
            const auto& term=reconstructB_[j];value+=term.value*input[term.index];
        }
        for(size_t j=formula.xBegin;j<formula.xEnd;++j) {
            const auto& term=termsX[j];value+=term.value*reduced[term.index];
        }
        output[formula.variable]=value;
        if (!std::isfinite(value)) { observedFinite=false; }
    }
    certified=certified && observedFinite;
    return certified;
}
