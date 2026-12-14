// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSIM_SYMMETRICSOLVE_HPP
#define JOSIM_SYMMETRICSOLVE_HPP
#include <array>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>
namespace JoSIM::detail {
class NodalReduction;
// Single-threaded, diagonally scaled, simplicial sparse LDL^T. Eligibility and
// finite positive pivots are checked; callers retain a general KLU fallback.
class SymmetricSolve {
    std::vector<int64_t> permutation_, offsets_, indices_;
    std::vector<double> lower_, diagonal_, scale_, work_;
    std::vector<std::vector<std::pair<size_t,size_t>>> predecessors_;
    struct LaneTerm {
        std::array<int32_t,4> indices;
        std::array<double,4> coefficients;
        bool contiguous=false;
    };
    struct SweepJob {
        std::array<int32_t,4> rows;
        size_t begin,end;
        bool packed;
        int32_t originalRow=0;
        bool contiguous=false;
    };
    struct SweepPlan {
        std::vector<SweepJob> jobs;
        std::vector<LaneTerm> terms;
    };
    SweepPlan forwardPlan_,backwardPlan_;
    bool vectorSweep_=false;
    std::vector<int32_t> placed_;
    std::vector<int64_t> layoutPermutation_;
    std::vector<double> layoutScale_,layoutDiagonal_,layoutInverse_;
    void make_sweeps();
    template<bool forward> void run_sweep(const SweepPlan&);
    void solve_scalar();
    bool factor_ordered(const std::vector<int64_t>& rows,const std::vector<int64_t>& columns,
                        const std::vector<double>& values,bool trySeparators,bool& reordered);
  public:
    bool factor(const std::vector<int64_t>& rows,const std::vector<int64_t>& columns,
                const std::vector<double>& values);
    void solve(std::vector<double>& rhs);
    void pack_projection(NodalReduction&) const;
    const std::vector<double>& solve_projected(const NodalReduction&,const std::vector<double>&);

    size_t factorEntries() const { return lower_.size()+diagonal_.size(); }
};
}
#endif
