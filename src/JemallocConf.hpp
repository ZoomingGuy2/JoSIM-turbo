// SPDX-License-Identifier: MIT
#pragma once
// Runtime fallback for toolchains that cannot override jemalloc's malloc_conf
// weak symbol (MSVC). No-op when jemalloc is not linked.
void tune_jemalloc_for_peak_rss();
