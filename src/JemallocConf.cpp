// SPDX-License-Identifier: MIT
// Read by jemalloc before its first allocation. A short dirty decay returns
// freed pages promptly instead of retaining them while keeping allocation speed.
#if defined(JOSIM_HAS_JEMALLOC)
extern "C" const char* malloc_conf = "dirty_decay_ms:50,muzzy_decay_ms:0";
#endif
