// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSIM_DOMAIN_KERNELS_HPP
#define JOSIM_DOMAIN_KERNELS_HPP

// The inner loops of the domain engine (see DomainRuntime.cpp). A packet is four doubles.
//
// Terminal pairs are processed in rows of four: four pairs of one domain, or the same pair of four identical domains
// (a "stack"). The branches between the terminals hang on the row, and each kind of row has its own function.

#include <cstdint>
#include <initializer_list>

#if (defined(__x86_64__) || defined(__amd64__)) && (defined(__GNUC__) || defined(__clang__))
#define JOSIM_DOMAIN_ENGINE 1
#endif

namespace JoSIM::domains {

// What hangs on a row. A capacitance or resistance in parallel to a junction is part of the junction.
enum : unsigned {
    Junction = 1, Capacitor = 2, Resistor = 4,
    Line = 8, NearLine = 16,  // NearLine: a delay of one step, so the wave leaves before anything else happens in the step
    Folded = 32,              // branch phase = a * pair phase + b * J: a series inductance was folded in
    Driven = 64,              // the branch adds its own current: a source, or thermal noise
    Extra = 128,              // more branches for a row that already has some
    Shifted = 256             // junction with a phase offset
};
// Packets a row takes from the two streams of its group:
//   coefficients  [a b] if folded, then  junction: k0 k1 k2 Ic [offset]  capacitor: k0 k1 k2  resistor: k0  line: Y, Y of the line
//   state         junction, capacitor: four past phases [J]   resistor: past phase [J]   line: past phase, 2H + wave [J H wave]
//                 driven branches: value and slope of the current
// J = k0 P0 + k1 P1 + k2 P2 + k3 P3 with P0 the newest phase. Two of the four are always related: k3 = -k2 / 8 for a
// capacitance, and k1 = -k0 / 4 for a pure resistance.
constexpr int coefficient_packets(unsigned k) {
    const int f = k & Folded ? 2 : 0;
    return (k & Junction ? 4 + f + (k & Shifted ? 1 : 0) : 0) + (k & Capacitor ? 3 + f : 0) + (k & Resistor ? 1 + f : 0) + (k & (Line | NearLine) ? 2 + f : 0);
}
constexpr int state_packets(unsigned k) {
    const int f = k & Folded ? 1 : 0, d = k & Driven ? 2 : 0;
    return (k & Junction ? 4 + f + d : 0) + (k & Capacitor ? 4 + f : 0) + (k & Resistor ? 1 + f + d : 0) + (k & (Line | NearLine) ? 2 + 3 * f + d : 0);
}
constexpr int rowKindCount = 46;
struct RowKinds { unsigned kind[rowKindCount]; };
// Every combination a row can start with, then the ones that add branches to a started row.
constexpr RowKinds row_kinds() {
    RowKinds r{};
    int n = 0;
    r.kind[n++] = 0;
    for (const unsigned b : {Junction + 0u, Junction | Resistor, Junction | Capacitor, Junction | Capacitor | Resistor, Capacitor + 0u, Capacitor | Resistor, Resistor + 0u, Line + 0u, NearLine + 0u}) {
        for (const unsigned f : {0u, Folded + 0u}) { r.kind[n++] = b | f; if (b != Capacitor) { r.kind[n++] = b | f | Driven; } }
    }
    for (const unsigned b : {Junction + 0u, Capacitor + 0u, Resistor + 0u, Line + 0u, NearLine + 0u, Junction | Shifted}) { r.kind[n++] = b | Folded | Extra; if (b != Capacitor) { r.kind[n++] = b | Folded | Extra | Driven; } }
    return r;
}
inline int row_kind_index(unsigned kind) {
    static constexpr RowKinds all = row_kinds();
    for (int k = 0; k < rowKindCount; ++k) { if (all.kind[k] == kind) { return k; } }
    return -1;
}

constexpr int packets(int n) { return (n + 3) / 4; }
constexpr int maxRows = 250;                       // per group
constexpr int maxSeparators = 1024;                // unknowns, or boundary values, of a block of separator equations
struct Run { uint8_t kind = 0, rows = 0; uint16_t row = 0, coef = 0, state = 0; }; // consecutive rows of one kind; no rows: end of the list
struct Check { uint16_t state, lead; };            // a junction row, for the exact test
struct Group;
struct Crossing { const Group* group; int check, lane; double past, ahead; }; // a junction beyond its subgap region: past phases, and predicted change against them
struct NearRow { uint16_t row, state, coef, port, folded; };
struct Port { int wave, column; };                 // place of a line port in the rings

} // namespace JoSIM::domains

#ifdef JOSIM_DOMAIN_ENGINE
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <immintrin.h>
#include <limits>
#include <utility>
#include <vector>

#define JOSIM_KERNEL __attribute__((target("avx2,fma")))
#define JOSIM_INLINE __attribute__((target("avx2,fma"), always_inline)) inline

namespace JoSIM::domains {

using V = __m256d;
JOSIM_INLINE V load(const double* p) { return _mm256_load_pd(p); }
JOSIM_INLINE void store(double* p, V v) { _mm256_store_pd(p, v); }
JOSIM_INLINE V all(double x) { return _mm256_set1_pd(x); }
JOSIM_INLINE V zero() { return _mm256_setzero_pd(); }
JOSIM_INLINE V mla(V a, V b, V c) { return _mm256_fmadd_pd(a, b, c); }  // a * b + c
JOSIM_INLINE V mls(V a, V b, V c) { return _mm256_fnmadd_pd(a, b, c); } // c - a * b
JOSIM_INLINE V mul(V a, V b) { return _mm256_mul_pd(a, b); }
JOSIM_INLINE V plus(V a, V b) { return _mm256_add_pd(a, b); }
JOSIM_INLINE V minus(V a, V b) { return _mm256_sub_pd(a, b); }
JOSIM_INLINE V magnitude(V a) { return _mm256_andnot_pd(_mm256_set1_pd(-0.0), a); }
JOSIM_INLINE V above(V a, V b) { return _mm256_cmp_pd(a, b, _CMP_NLE_UQ); } // also true for NaN
JOSIM_INLINE bool any(V mask) { return !_mm256_testz_pd(mask, mask); }

// sin(x). The nearest multiple of pi is removed in one fused step, which leaves less error than the rounding already
// present in x; an odd polynomial then covers [-pi/2, pi/2] to 1.6e-16.
JOSIM_INLINE V sine(V x) {
    const V magic = all(6755399441055744.0), t = mla(x, all(0.3183098861837907), magic), n = minus(t, magic);
    const V flip = _mm256_castsi256_pd(_mm256_slli_epi64(_mm256_castpd_si256(t), 63));
    const V r = mls(n, all(3.141592653589793), x), s = mul(r, r);
    V p = mla(all(-7.373312128139531e-13), s, all(1.6048093034560196e-10));
    p = mla(p, s, all(-2.505188020760467e-08));
    p = mla(p, s, all(2.7557316599663514e-06));
    p = mla(p, s, all(-0.00019841269825050345));
    p = mla(p, s, all(0.008333333333285524));
    p = mla(p, s, all(-0.16666666666666186));
    return _mm256_xor_pd(mla(mul(p, s), r, r), flip);
}

// M packets in registers. A recursive struct, because GCC keeps an array of packets in memory and stores every
// accumulator back on every pass through a loop.
template <int M> struct Packets {
    Packets<M - 1> rest;
    V top;
    JOSIM_INLINE void clear() { rest.clear(); top = zero(); }
    JOSIM_INLINE void get(const double* y) { rest.get(y); top = load(y + 4 * (M - 1)); }
    JOSIM_INLINE void put(double* y) const { rest.put(y); store(y + 4 * (M - 1), top); }
    JOSIM_INLINE void add(const Packets& o) { rest.add(o.rest); top = plus(top, o.top); }
    JOSIM_INLINE void axpy(V x, const double* a, ptrdiff_t stride) { rest.axpy(x, a, stride); top = mla(x, load(a + stride * (M - 1)), top); }
    JOSIM_INLINE V dot(const double* a, ptrdiff_t stride, V sum) const { return mla(top, load(a + stride * (M - 1)), rest.dot(a, stride, sum)); }
};
template <> struct Packets<0> {
    JOSIM_INLINE void clear() {}
    JOSIM_INLINE void get(const double*) {}
    JOSIM_INLINE void put(double*) const {}
    JOSIM_INLINE void add(const Packets&) {}
    JOSIM_INLINE void axpy(V, const double*, ptrdiff_t) {}
    JOSIM_INLINE V dot(const double*, ptrdiff_t, V sum) const { return sum; }
};
template <int M> JOSIM_INLINE V packet(const Packets<M>& a, int k) { if constexpr (M == 0) { return zero(); } else { return k == M - 1 ? a.top : packet(a.rest, k); } }
template <int M> JOSIM_INLINE V sums(const Packets<M>& a) { // the horizontal sums of up to four packets
    const V p = _mm256_hadd_pd(packet(a, 0), packet(a, 1)), q = M > 2 ? _mm256_hadd_pd(packet(a, 2), packet(a, 3)) : zero();
    return plus(_mm256_permute2f128_pd(p, q, 0x20), _mm256_permute2f128_pd(p, q, 0x31));
}

// ---- dense operators, stored by column
// A stack multiplies packet by packet; otherwise one number per column serves all four lanes.
template <bool Stack> JOSIM_INLINE V operand(const double* x, int j) { if constexpr (Stack) { return load(x + 4 * j); } else { return _mm256_broadcast_sd(x + j); } }
// y = y0 + A x with M packet rows. Short columns are taken two at a time.
template <int M, bool Stack> JOSIM_INLINE void product(const double* A, ptrdiff_t stride, const double* x, int n, const double* y0, double* y) {
    Packets<M> a;
    a.get(y0);
    int j = 0;
    if constexpr (M <= 6) {
        Packets<M> b;
        b.clear();
        for (; j + 2 <= n; j += 2, A += 2 * stride) { a.axpy(operand<Stack>(x, j), A, 4); b.axpy(operand<Stack>(x, j + 1), A + stride, 4); }
        a.add(b);
        if (j < n) { a.axpy(operand<Stack>(x, j), A, 4); }
    } else { for (; j < n; ++j, A += stride) { a.axpy(operand<Stack>(x, j), A, 4); } }
    a.put(y);
}
template <bool Stack> JOSIM_INLINE void multiply(const double* A, int M, const double* x, int n, const double* y0, double* y) {
    const ptrdiff_t stride = 4 * M;
    int d = 0;
    while (M - d > 12) { product<8, Stack>(A + 4 * d, stride, x, n, y0 + 4 * d, y + 4 * d); d += 8; }
    A += 4 * d; y0 += 4 * d; y += 4 * d;
    switch (M - d) {
#define JOSIM_CASE(k) case k: product<k, Stack>(A, stride, x, n, y0, y); break;
        JOSIM_CASE(1) JOSIM_CASE(2) JOSIM_CASE(3) JOSIM_CASE(4) JOSIM_CASE(5) JOSIM_CASE(6)
        JOSIM_CASE(7) JOSIM_CASE(8) JOSIM_CASE(9) JOSIM_CASE(10) JOSIM_CASE(11) JOSIM_CASE(12)
#undef JOSIM_CASE
        default: break;
    }
}
JOSIM_KERNEL inline void combine(const double* A, int M, const double* x, int n, const double* y0, double* y) { multiply<false>(A, M, x, n, y0, y); }

// ---- transmission lines: one ring per distinct delay, each row holding the waves that left in one step
struct Wave { double* ring; int ports; int64_t delay; double* out; const double* in; };

struct Context {
    alignas(64) double current[4 * maxRows];       // J of every pair of the group at hand, then the predicted junction phases
    double lead[3 * 4 * maxRows];                  // (kept for the exact test; one block each for the first junction of a pair, the second, the shifted one)
    alignas(32) double ramp[4] = {0, 0, 0, 0};     // position between two noise samples
    alignas(32) uint64_t begun[4] = {0, 0, 0, 0};  // all ones once the first sample is reached; until then lines rest
    double *X = nullptr, *arena = nullptr;         // separator values; state of all groups
    const Wave* waves = nullptr;
    const Port* port = nullptr;
    alignas(64) double z[maxSeparators + 8];       // operand of a separator block
    std::vector<Crossing>* crossings = nullptr;    // found in the step at hand
};
JOSIM_INLINE V running(const Context* c) { return load(reinterpret_cast<const double*>(c->begun)); }
JOSIM_INLINE const double* arriving(const Wave* w, Port p) { return w[p.wave].in + (p.column ^ 1); } // the wave that left at the other end
JOSIM_INLINE V arriving(const Wave* w, const Port* p) {
    const __m128d lo = _mm_loadh_pd(_mm_load_sd(arriving(w, p[0])), arriving(w, p[1])), hi = _mm_loadh_pd(_mm_load_sd(arriving(w, p[2])), arriving(w, p[3]));
    return _mm256_insertf128_pd(_mm256_castpd128_pd256(lo), hi, 1);
}
JOSIM_INLINE void send(const Wave* w, const Port* p, V v) {
    const __m128d lo = _mm256_castpd256_pd128(v), hi = _mm256_extractf128_pd(v, 1);
    _mm_storel_pd(w[p[0].wave].out + p[0].column, lo);
    _mm_storeh_pd(w[p[1].wave].out + p[1].column, lo);
    _mm_storel_pd(w[p[2].wave].out + p[2].column, hi);
    _mm_storeh_pd(w[p[3].wave].out + p[3].column, hi);
}

// ---- rows
// The sine is taken at a predicted phase: the BDF2 history of the coming step plus an extrapolated voltage.
constexpr double lead0 = 23.0 / 6.0, lead1 = -17.0 / 3.0, lead2 = 4.0, lead3 = -4.0 / 3.0, lead4 = 1.0 / 6.0;

template <unsigned K> JOSIM_INLINE V branch_phase(V pair, const double*& q, const double* J) {
    if constexpr ((K & Folded) != 0) { const V p = mla(load(q), pair, mul(load(q + 4), load(J))); q += 8; return p; }
    else { return pair; }
}
template <unsigned K> JOSIM_INLINE V with_drive(V J, const double* drive, const Context* c) {
    if constexpr ((K & Driven) != 0) { return plus(J, mla(load(drive + 4), load(c->ramp), load(drive))); } else { return J; }
}

using RowFunction = V (*)(V, const double*, double*, const double*, double*, int, Context*);
// Four consecutive steps use four versions of each function, so that past phases can stay where they are: the phase of
// n steps ago sits at position (Turn - n) & 3 of its row. `motion` sums up squares of how far junction phases move.
template <unsigned K, int Turn> JOSIM_KERNEL V rows_of(V motion, const double* phase, double* current, const double* q, double* z, int rows, Context* c) {
    constexpr bool folded = K & Folded, driven = K & Driven, extra = K & Extra, shifted = K & Shifted;
    constexpr int n1 = 4 * ((Turn + 3) & 3), n2 = 4 * ((Turn + 2) & 3), n3 = 4 * ((Turn + 1) & 3), n4 = 4 * (Turn & 3);
    constexpr ptrdiff_t leadAt = (shifted ? 3 : extra ? 2 : 1) * 4 * maxRows;
    static_assert(offsetof(Context, lead) == offsetof(Context, current) + 32 * maxRows);
    do {
        const V pair = load(phase);
        V sum = extra ? load(current) : zero();
        if constexpr ((K & Junction) != 0) {
            const V p0 = branch_phase<K>(pair, q, z + 16), p1 = load(z + n1), p2 = load(z + n2), p3 = load(z + n3);
            V x = mla(all(lead0), p0, mla(all(lead1), p1, mla(all(lead2), p2, mla(all(lead3), p3, mul(all(lead4), load(z + n4))))));
            store(z + n4, p0);
            store(current + leadAt, x);
            const V step = minus(p0, p1), ahead = minus(x, p0);
            motion = mla(step, step, mla(ahead, ahead, motion));
            if constexpr (shifted) { x = minus(x, load(q + 16)); }
            const V linear = mla(load(q), p0, mla(load(q + 4), p1, mul(load(q + 8), mls(p3, all(0.125), p2))));
            const V J = with_drive<K>(mls(load(q + 12), sine(x), linear), z + (folded ? 20 : 16), c);
            if constexpr (folded) { store(z + 16, J); }
            q += shifted ? 20 : 16;
            z += 16 + (folded ? 4 : 0) + (driven ? 8 : 0);
            sum = extra ? plus(sum, J) : J;
        }
        if constexpr ((K & Capacitor) != 0) {
            const V p0 = branch_phase<K>(pair, q, z + 16);
            const V J = mla(load(q), p0, mla(load(q + 4), load(z + n1), mul(load(q + 8), mls(load(z + n3), all(0.125), load(z + n2)))));
            store(z + n4, p0);
            if constexpr (folded) { store(z + 16, J); }
            q += 12;
            z += 16 + (folded ? 4 : 0);
            sum = extra || (K & Junction) ? plus(sum, J) : J;
        }
        if constexpr ((K & Resistor) != 0) {
            const V p0 = branch_phase<K>(pair, q, z + 4);
            const V J = with_drive<K>(mul(load(q), mls(load(z), all(0.25), p0)), z + (folded ? 8 : 4), c);
            store(z, p0);
            if constexpr (folded) { store(z + 4, J); }
            q += 4;
            z += 4 + (folded ? 4 : 0) + (driven ? 8 : 0);
            sum = extra || (K & (Junction | Capacitor)) ? plus(sum, J) : J;
        }
        if constexpr ((K & (Line | NearLine)) != 0) {
            const V p0 = _mm256_and_pd(branch_phase<K>(pair, q, z + 8), running(c));
            const Port* p = c->port;
            c->port = p + 4;
            if constexpr ((K & Line) != 0) { send(c->waves, p, minus(plus(p0, p0), load(z + 4))); }
            const V wave = arriving(c->waves, p), H = mla(minus(p0, load(z)), all(1.0 / 3.0), p0);
            const V J = with_drive<K>(mla(load(q), H, mul(load(q + 4), wave)), z + (folded ? 20 : 8), c);
            store(z, p0);
            store(z + 4, mla(all(2.0), H, wave));
            if constexpr (folded) { store(z + 8, J); store(z + 12, H); store(z + 16, wave); }
            q += 8;
            z += 8 + (folded ? 12 : 0) + (driven ? 8 : 0);
            sum = extra ? plus(sum, J) : J;
        }
        store(current, sum);
        phase += 4;
        current += 4;
    } while (--rows);
    return motion;
}
struct RowTable { RowFunction of[rowKindCount]; };
template <int Turn, size_t... I> constexpr RowTable row_table(std::index_sequence<I...>) {
    constexpr RowKinds k = row_kinds();
    return {{rows_of<k.kind[I], (k.kind[I] & (Junction | Capacitor)) ? Turn : 0>...}};
}
inline const RowFunction* row_functions(int turn) {
    using All = std::make_index_sequence<rowKindCount>;
    static constexpr RowTable table[4] = {row_table<0>(All{}), row_table<1>(All{}), row_table<2>(All{}), row_table<3>(All{})};
    return table[turn].of;
}

// ---- groups: a domain, or a stack of four identical ones
struct alignas(64) Group {
    double *phase = nullptr, *slot = nullptr, *state = nullptr; // pair phases; contributions to the separator equations; branch state
    const double *F = nullptr, *N = nullptr, *coef = nullptr, *source = nullptr;
    const Run* run = nullptr;
    const int* boundary = nullptr;                              // where its boundary values are in X
    const Port* port = nullptr;
    void (*finish)(const double*, const Group&) = nullptr;
    void (*solve)(const Group&, const double*) = nullptr;
    double alarm = std::numeric_limits<double>::infinity();     // squared motion that calls for the exact test
    const double* limits = nullptr;
    const Check* check = nullptr;
    uint16_t n = 0, checks = 0;                                 // columns of F
    uint8_t R = 0, S = 0, s = 0;                                // rows of F; slots in packets; boundary values
    bool stack = false;
    int watch = -1;                                             // values recorded from here
};

enum : int { StepTooLarge = 1, LeftSubgap = 2, NotFinite = 4 };
// Which limit a group exceeded; needed only when the combined test on the squared motion trips.
JOSIM_KERNEL __attribute__((noinline, cold)) inline int exact_limits(Context& c, const Group& g, int turn) {
    int r = 0;
    const double* q = g.limits;
    for (int k = 0; k < g.checks; ++k, q += 8) {
        const double* z = g.state + 4 * g.check[k].state;
        const V a = load(z + 4 * turn), b = load(z + 4 * ((turn + 3) & 3)), x = load(c.lead + 4 * g.check[k].lead), H = mla(minus(a, b), all(1.0 / 3.0), a), ahead = minus(x, a);
        if (any(_mm256_cmp_pd(minus(ahead, ahead), zero(), _CMP_NEQ_UQ))) { r |= NotFinite; }
        if (any(above(magnitude(ahead), load(q)))) { r |= StepTooLarge; }
        if (const int lanes = _mm256_movemask_pd(_mm256_cmp_pd(magnitude(minus(x, H)), load(q + 4), _CMP_NLT_UQ))) {
            r |= LeftSubgap;
            alignas(32) double past[4], change[4];
            store(past, H);
            store(change, minus(x, H));
            for (int lane = 0; lane < 4; ++lane) { if (lanes >> lane & 1) { c.crossings->push_back({&g, k, lane, past[lane], change[lane]}); } }
        }
    }
    return r;
}

// phase += N X: completes the previous solution once the boundary values are known.
template <bool Stack> JOSIM_INLINE V boundary_value(const double* X, const int* b, int k) {
    if constexpr (Stack) { b += 4 * k; return _mm256_set_pd(X[b[3]], X[b[2]], X[b[1]], X[b[0]]); } else { return _mm256_broadcast_sd(X + b[k]); }
}
template <bool Stack, int M> JOSIM_INLINE void boundary_values(Packets<M>& x, const double* X, const int* b, int k) {
    if constexpr (M > 0) { boundary_values<Stack>(x.rest, X, b, k); x.top = boundary_value<Stack>(X, b, k + M - 1); }
}
template <bool Stack, int M> JOSIM_INLINE void add_columns(const double* X, const int* b, int k, const double* N, double* y, int R) {
    Packets<M> x;
    boundary_values<Stack>(x, X, b, k);
    const ptrdiff_t stride = 4 * R;
    const double* end = y + stride;
    do { store(y, x.dot(N, stride, load(y))); y += 4; N += 4; } while (y != end);
}
template <bool Stack, int K> JOSIM_KERNEL void finish_group(const double* X, const Group& g) {
    [[maybe_unused]] const double* N = g.N;
    [[maybe_unused]] const int R = g.R;
    if constexpr (K == 0) { return; }
    else if constexpr (K <= 4) { add_columns<Stack, K>(X, g.boundary, 0, N, g.phase, R); }
    else {
        for (int k = 0; k < g.s; k += 4, N += 16 * R) {
            switch (g.s - k) {
                case 1: add_columns<Stack, 1>(X, g.boundary, k, N, g.phase, R); break;
                case 2: add_columns<Stack, 2>(X, g.boundary, k, N, g.phase, R); break;
                case 3: add_columns<Stack, 3>(X, g.boundary, k, N, g.phase, R); break;
                default: add_columns<Stack, 4>(X, g.boundary, k, N, g.phase, R);
            }
        }
    }
}
inline auto finish_function(int s, bool stack) {
    static constexpr void (*table[6][2])(const double*, const Group&) = {
        {finish_group<false, 0>, finish_group<true, 0>}, {finish_group<false, 1>, finish_group<true, 1>}, {finish_group<false, 2>, finish_group<true, 2>},
        {finish_group<false, 3>, finish_group<true, 3>}, {finish_group<false, 4>, finish_group<true, 4>}, {finish_group<false, 5>, finish_group<true, 5>}};
    return table[std::min(s, 5)][stack];
}

// The part of the next solution that does not depend on the boundary: phase = source + F J, slots = source + N' J.
template <bool Stack, int K> JOSIM_INLINE void slot_rows(const double* N, int R, const double* J, const double* source, double* slot) {
    Packets<K> a;
    if constexpr (Stack) { a.get(source); } else { a.clear(); }
    const ptrdiff_t stride = 4 * R;
    const double* end = J + stride;
    do { a.axpy(load(J), N, stride); J += 4; N += 4; } while (J != end);
    if constexpr (Stack) { a.put(slot); } else { store(slot, plus(load(source), sums(a))); }
}
template <int M, bool Stack> JOSIM_KERNEL void solve_group(const Group& g, const double* J) {
    const int R = M ? M : g.R;
    if constexpr (M > 0) { product<M, Stack>(g.F, 4 * M, J, g.n, g.source, g.phase); } else { multiply<Stack>(g.F, R, J, g.n, g.source, g.phase); }
    const double *N = g.N, *source = g.source + 4 * R;
    double* slot = g.slot;
    constexpr int width = Stack ? 16 : 4;
    for (int k = 0; k < g.s; k += 4, N += 16 * R, source += width, slot += width) {
        switch (g.s - k) {
            case 1: slot_rows<Stack, 1>(N, R, J, source, slot); break;
            case 2: slot_rows<Stack, 2>(N, R, J, source, slot); break;
            case 3: slot_rows<Stack, 3>(N, R, J, source, slot); break;
            default: slot_rows<Stack, 4>(N, R, J, source, slot);
        }
    }
}
inline auto solve_function(int R, bool stack) {
#define JOSIM_PAIR(k) {solve_group<k, false>, solve_group<k, true>}
    static constexpr void (*table[13][2])(const Group&, const double*) = {
        JOSIM_PAIR(0), JOSIM_PAIR(1), JOSIM_PAIR(2), JOSIM_PAIR(3), JOSIM_PAIR(4), JOSIM_PAIR(5), JOSIM_PAIR(6),
        JOSIM_PAIR(7), JOSIM_PAIR(8), JOSIM_PAIR(9), JOSIM_PAIR(10), JOSIM_PAIR(11), JOSIM_PAIR(12)};
#undef JOSIM_PAIR
    return table[R <= 12 ? R : 0][stack];
}

// One step of a group whose previous solution is complete.
JOSIM_INLINE int advance(Context& c, Group& g, const RowFunction* rows, int turn) {
    V motion = zero();
    c.port = g.port;
    for (const Run* r = g.run; r->rows; ++r) { motion = rows[r->kind](motion, g.phase + 4 * r->row, c.current + 4 * r->row, g.coef + 4 * r->coef, g.state + 4 * r->state, r->rows, &c); }
    const int limits = __builtin_expect(any(above(motion, all(g.alarm))), 0) ? exact_limits(c, g, turn) : 0;
    g.solve(g, c.current);
    return limits;
}
JOSIM_KERNEL inline int step_group(Context& c, Group& g, const RowFunction* rows, int turn) { return advance(c, g, rows, turn); }
// Groups that are all awake and have nothing to record, one after the other.
template <bool Finish> JOSIM_KERNEL inline int step_groups(Context& c, Group* g, const Group* end, const RowFunction* rows, int turn) {
    int limits = 0;
    for (; g != end; ++g) {
        if constexpr (Finish) { g->finish(c.X, *g); }
        limits |= advance(c, *g, rows, turn);
    }
    return limits;
}
JOSIM_KERNEL inline void send_near(const Context& c, const Group& g, const NearRow* r, size_t count) {
    for (; count--; ++r) {
        const double *z = g.state + 4 * r->state, *q = g.coef + 4 * r->coef;
        V p = load(g.phase + 4 * r->row);
        if (r->folded) { p = mla(load(q), p, mul(load(q + 4), load(z + 8))); }
        p = _mm256_and_pd(p, running(&c));
        send(c.waves, g.port + 4 * r->port, minus(plus(p, p), load(z + 4)));
    }
}

// ---- rest
JOSIM_INLINE double largest(V v) { alignas(32) double w[4]; store(w, v); return std::max({w[0], w[1], w[2], w[3]}); }
// Largest change since the last call, and the largest phase.
struct Motion { double change, size; };
JOSIM_KERNEL inline Motion moved(const double* phase, double* before, int R) {
    V widest = zero(), size = zero();
    for (int r = 0; r < 4 * R; r += 4) { const V p = load(phase + r); widest = _mm256_max_pd(widest, magnitude(minus(p, load(before + r)))); size = _mm256_max_pd(size, magnitude(p)); store(before + r, p); }
    return {largest(widest), largest(size)};
}
// Whether a step has left the state of a group as it was. That is the only sure sign of rest: phases that are the same
// after many steps may have gone through a whole number of oscillations.
JOSIM_KERNEL inline void note_state(const double* state, const int* past, size_t count, double* before) { for (; count--; ++past, before += 4) { store(before, load(state + 4 * *past)); } }
JOSIM_KERNEL inline bool repeats(const double* state, const int* rings, size_t ringCount, const int* past, size_t count, const double* before, double tolerance) {
    V widest = zero();
    for (; ringCount--; ++rings) {
        const double* z = state + 4 * *rings;
        const V a = load(z), b = load(z + 4), c = load(z + 8), d = load(z + 12);
        widest = _mm256_max_pd(minus(_mm256_max_pd(_mm256_max_pd(a, b), _mm256_max_pd(c, d)), _mm256_min_pd(_mm256_min_pd(a, b), _mm256_min_pd(c, d))), widest);
    }
    for (; count--; ++past, before += 4) { widest = _mm256_max_pd(magnitude(minus(load(state + 4 * *past), load(before))), widest); }
    return !any(above(widest, all(tolerance)));
}
// What is at rest keeps the separator values it has seen last, and stirs when one of them moves away from that.
JOSIM_KERNEL inline double hold_boundary(const double* X, const int* b, int n, double* held) { // returns the largest one
    double size = 0;
    for (int k = 0; k < n; ++k) { held[k] = X[b[k]]; size = std::max(size, std::fabs(held[k])); }
    return size;
}
JOSIM_KERNEL inline bool boundary_stirs(const double* X, const int* b, int n, const double* held, double tolerance) {
    double widest = 0;
    for (int k = 0; k < n; ++k) { widest = std::max(widest, std::fabs(X[b[k]] - held[k])); }
    return widest > tolerance;
}
// A group with line ports that goes to rest notes its last waves and the last ones it heard ...
JOSIM_KERNEL inline void note_waves(const Context& c, const Port* p, int rows, double* held) {
    for (; rows--; p += 4, held += 8) {
        for (int q = 0; q < 4; ++q) { held[q] = c.waves[p[q].wave].out[p[q].column]; }
        store(held + 4, arriving(c.waves, p));
    }
}
// ... and repeats them while it rests; true if something new arrives.
JOSIM_KERNEL inline bool repeat_waves(const Context& c, const Port* p, int rows, const double* held, double tolerance) {
    V stir = zero();
    for (; rows--; p += 4, held += 8) { send(c.waves, p, load(held)); stir = _mm256_or_pd(stir, above(magnitude(minus(arriving(c.waves, p), load(held + 4))), all(tolerance))); }
    return any(stir);
}

// ---- separator equations: small dense blocks, solved up and down a tree
struct Upper { const double *F, *N; double* result; const int *boundary, *first, *slot; int n, R, S, s, at; }; // slot[first[v]..]: contributions to unknown v; at: place of its unknowns in X
JOSIM_INLINE double gather(const double* arena, const int* slot, int n) {
    double a = 0, b = 0, c = 0, d = 0;
    int k = 0;
    for (; k + 4 <= n; k += 4) { a += arena[slot[k]]; b += arena[slot[k + 1]]; c += arena[slot[k + 2]]; d += arena[slot[k + 3]]; }
    for (; k < n; ++k) { a += arena[slot[k]]; }
    return (a + b) + (c + d);
}
JOSIM_KERNEL inline void gather_slots(const double* arena, const Upper& u, double* sum) { for (int v = 0; v < u.n; ++v) { sum[v] = gather(arena, u.slot + u.first[v], u.first[v + 1] - u.first[v]); } }
JOSIM_KERNEL inline void solve_upper(Context& c, const Upper& u) {
    double* x = c.X + u.at;
    if (!u.s) { std::memcpy(x, u.result, 32 * u.R); return; }
    for (int b = 0; b < u.s; ++b) { c.z[b] = c.X[u.boundary[b]]; }
    multiply<false>(u.N, u.R, c.z, u.s, u.result, x);
}

} // namespace JoSIM::domains
#endif // JOSIM_DOMAIN_ENGINE
#endif // JOSIM_DOMAIN_KERNELS_HPP
