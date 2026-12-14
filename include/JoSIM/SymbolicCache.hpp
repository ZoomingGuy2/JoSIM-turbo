#ifndef JOSIM_SYMBOLIC_CACHE_HPP
#define JOSIM_SYMBOLIC_CACHE_HPP
#include <suitesparse/klu.h>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <algorithm>
#include <vector>
namespace JoSIM::detail {
inline thread_local size_t symbolicCacheHits=0;
struct SymbolicLease {
    std::shared_ptr<klu_l_symbolic> analysis;
    klu_l_symbolic value;
    std::vector<double> estimates;
    explicit SymbolicLease(std::shared_ptr<klu_l_symbolic> source):analysis(std::move(source)),value(*analysis),estimates(value.n,0) {
        // KLU factorization may update Lnz sizing estimates. Keep them private
        // to this solver, even though permutations/connectivity are shared.
        std::copy_n(value.Lnz,value.nblocks,estimates.begin());value.Lnz=estimates.data();
    }
};
// Exact structural keys and analysis options; numeric factors are never cached.
inline std::shared_ptr<SymbolicLease> cached_symbolic(std::vector<int64_t>& rows,
    std::vector<int64_t>& columns,klu_l_common& common) {
    struct Entry {
        std::vector<int64_t> rows,columns;
        int btf,ordering;
        double maxwork;
        std::shared_ptr<klu_l_symbolic> symbolic;
    };
    static thread_local std::vector<Entry> cache;
    for(const auto& entry:cache) {
        if(entry.btf==common.btf && entry.ordering==common.ordering && entry.maxwork==common.maxwork
           && entry.rows==rows && entry.columns==columns) {
            ++symbolicCacheHits;return std::make_shared<SymbolicLease>(entry.symbolic);
        }
    }
    auto symbolic=std::shared_ptr<klu_l_symbolic>(klu_l_analyze(rows.size()-1,rows.data(),columns.data(),&common),
        [](klu_l_symbolic* value){klu_l_common release{};klu_l_defaults(&release);klu_l_free_symbolic(&value,&release);});
    if(symbolic) {
        if(cache.size()==8) { cache.erase(cache.begin()); }
        cache.push_back({rows,columns,common.btf,common.ordering,common.maxwork,symbolic});
    }
    return symbolic?std::make_shared<SymbolicLease>(symbolic):nullptr;
}
}
#endif
