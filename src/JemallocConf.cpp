// SPDX-License-Identifier: MIT
#include "JemallocConf.hpp"
#if defined(JOSIM_HAS_JEMALLOC)
#ifndef _MSC_VER
// Read by jemalloc before its first allocation. A short dirty decay returns
// freed pages promptly instead of retaining them while keeping allocation speed.
extern "C" const char* malloc_conf = "dirty_decay_ms:50,muzzy_decay_ms:0";
#else
#include <cstddef>
#include <cstdint>
extern "C" int mallctl(const char* name, void* oldp, size_t* oldlenp,
                       void* newp, size_t newlen);
#endif
void tune_jemalloc_for_peak_rss() {
#ifdef _MSC_VER
    const int64_t zero = 0;
    (void)mallctl("arenas.dirty_decay_ms", nullptr, nullptr, const_cast<int64_t*>(&zero), sizeof(zero));
    (void)mallctl("arenas.muzzy_decay_ms", nullptr, nullptr, const_cast<int64_t*>(&zero), sizeof(zero));
    (void)mallctl("arena.0.dirty_decay_ms", nullptr, nullptr, const_cast<int64_t*>(&zero), sizeof(zero));
    (void)mallctl("arena.0.muzzy_decay_ms", nullptr, nullptr, const_cast<int64_t*>(&zero), sizeof(zero));
#endif
}
#else
void tune_jemalloc_for_peak_rss() {}
#endif
