// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

// Time loop of the domain engine. It integrates the same equations as the other solvers (BDF2, with the sine of each
// junction taken at a predicted phase), so a step is linear and its matrix never changes. That matrix is not
// factored as a whole: DomainPlan.cpp cuts the circuit into small domains whose equations are solved in advance.
// One step is then
//   1. for each group of domains: complete the phases of the last step, evaluate the branches, and multiply with the
//      operators of the domain (this is nearly all of the work, and all of it runs in packets of four);
//   2. solve the equations between the domains, a small tree of dense blocks.
// A group that has come to rest is skipped until something reaches it. A junction beyond its gap voltage has another
// conductance; the few that are there in a step are dealt with afterwards, see cross_gaps().

#include "DomainKernels.hpp"
#include "DomainPlan.hpp"
#include "JoSIM/Constants.hpp"
#include "JoSIM/Rng.hpp"
#include "JoSIM/Simulation.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <map>
#include <memory>
#include <new>
#include <numeric>
#ifdef __linux__
#include <sys/mman.h>
#endif

using namespace JoSIM;

#ifdef JOSIM_DOMAIN_ENGINE
namespace JoSIM::domains {
namespace {

struct Free { void operator()(double* p) const { std::free(p); } };
using Buffer = std::unique_ptr<double[], Free>;
Buffer make_buffer(size_t count) { // zeroed, on a cache line; large ones on large pages
    const size_t bytes = std::max<size_t>(count, 8) * sizeof(double);
    const bool large = bytes >= size_t(1) << 20;
    const size_t unit = large ? size_t(1) << 21 : 64, size = (bytes + unit - 1) / unit * unit;
    auto* p = static_cast<double*>(std::aligned_alloc(unit, size));
    if (!p) { throw std::bad_alloc(); }
#ifdef MADV_HUGEPAGE
    if (large) { madvise(p, size, MADV_HUGEPAGE); }
#endif
    std::memset(p, 0, size);
    return Buffer(p);
}
constexpr size_t padded(size_t count) { return (count + 7) & ~size_t(7); }

enum class Ending { Complete, StepTooLarge, LeftSubgap, NotFinite };

struct Request {
    size_t steps = 0, startup = 0;
    double h = 0, restTolerance = 0;
    std::vector<std::vector<double>*> histories;                 // one per column
    std::vector<std::array<double, 2>> before;                   // their values one and two steps before the start
    std::vector<std::pair<size_t, std::vector<double>*>> sources; // values of sources to record
    const std::vector<int64_t>* stored = nullptr;                // steps to record; none: all of them
};

class Engine {
    Network net;
    Plan plan;
    Request& request;
    // What is at rest stands still because the history of its capacitors and resistors does. That holds it in place, the
    // firmer the shorter the step, so a push that would in time move it by `tolerance` moves its boundary by far less.
    const double h, tolerance, stirring, phasePerVolt = (1.0 / Constants::SIGMA) * (2.0 * h / 3.0);
    const int64_t steps;

    // ---- memory: operators, then what changes in every step, in the order of use
    std::vector<Group> groups;
    std::vector<Upper> uppers;
    std::vector<Run> runs;
    std::vector<Check> checks;
    std::vector<int> boundaryAt, slotAt, slotFirst, unknownAt;    // unknownAt: per vertex, its place in X
    std::vector<Port> ports;
    Buffer operators, arena, X, zeros, scratch, heldWaves, sourceVectors, sourceWeights, restPhases;
    std::vector<size_t> heldAt, restAt;
    int unknowns = 0;
    std::vector<int> groupOf, laneOf;                             // per leaf
    std::vector<Wave> waves;
    std::vector<Buffer> rings;
    std::vector<int64_t> ringAt;
    std::unique_ptr<Context> context = std::make_unique<Context>();

    // ---- sources
    struct Source { Function f; std::array<int, 3> signal{-1, -1, -1}; SourceType type = SourceType::Unused; double phase1 = 0, phase2 = 0, volt1 = 0, volt2 = 0, value = 0, wake = 0; int same = 0; };
    std::vector<Source> sources;
    std::vector<int> live, constant;                              // constant: up to `wake`
    double nextWake = std::numeric_limits<double>::infinity();
    std::vector<double> signals;
    std::vector<std::vector<int>> groupsWith, uppersWith;         // per signal
    struct Mix { std::vector<int> signal; std::vector<double> weight; int rows = 0; const double* packed = nullptr; }; // source vector of a group = weight * signals
    std::vector<Mix> mixes;
    std::vector<int> mixOf;
    struct UpperSource { int upper, row, signal; double weight; };
    std::vector<UpperSource> upperSources;
    std::vector<int> upperSourceFirst;
    struct Feed { int drive, signal; double weight; };            // source current inside a branch
    std::vector<std::vector<Feed>> feeds;
    std::vector<double*> drives;                                  // value at [0], slope at [4]
    std::vector<int> driveOf;                                     // per branch
    std::vector<double> fed, scratchSignals;
    std::vector<char> stale;
    std::vector<int> staleGroups;

    // ---- thermal noise: per device the last two numbers, per driven branch their sum
    bool noisy = false, noiseBegun = false;
    double ramp = 0;
    std::vector<double> from, to, gain, drawn, level, goal, rise;
    std::vector<int> into, loud;

    // ---- rest: groups that have settled are left out until something reaches them. They and the separator blocks
    // look out for that themselves, so that the ones at work need not care.
    int asleep = 0;
    int64_t visits = 0;
    std::vector<char> awake, restless;                            // per group; restless: has noise and never settles
    std::vector<uint8_t> watched;                                 // how much is known about the motion of a group: nothing, a snapshot, a change
    std::vector<double> lastChange, cost;                         // cost: rough cycles per step
    std::vector<double> limit;                                    // per group, then per separator block: motion of its boundary from which it takes part again
    double totalCost = 0, restingCost = 0;
    std::vector<int64_t> fedAt;                                   // the last step in which a source of the group moved
    std::vector<int> resting, settled;                            // groups at rest; groups about to go to rest
    Buffer stateBefore;
    std::vector<double> heldBoundary;                             // like boundaryAt: the values seen last
    std::vector<int> busyBelow;                                   // per separator block: groups and blocks below it that are at work
    std::vector<char> upperChanged, solved;                       // per separator block: solve it in this step even if nothing below it is at work; done so
    std::vector<int> parentFirst{0}, parent;                      // per group, then per separator block: the blocks that use its result

    // ---- junctions beyond their subgap region
    struct Gap {                                                  // a junction that has one
        int group, lane, row, column, state;                      // row: of its phase in F and N; column: of F; state: where it keeps J, or -1
        double a, b;                                              // phase = a * pair phase + b * J
        double normal;                                            // voltage (times a BDF2 step) from which it is in the normal state
        Branch::Region region[2];                                 // in the gap transition, in the normal state
        int noise;                                                // its thermal noise, or -1
        double share;                                             // how that enters J
    };
    std::vector<Gap> gaps;
    std::vector<size_t> gapsOf;                                   // per group
    std::vector<int> gapAt;                                       // from there, per check and lane: in `gaps`
    std::vector<Crossing> crossings;                              // in the step at hand
    std::map<int, std::vector<double>> answers;                   // per entry of `gaps`: change of the separator values per unit of J
    size_t answered = 0;                                          // memory these take
    std::vector<int> active, activeBefore;                        // entries of `gaps`, times two, plus one in the normal state
    std::vector<double> feedback, extra;                          // equations between the active ones, factored; their currents
    std::vector<int> pivots;
    std::vector<double> loudness;                                 // per noise source: amplitude in the last step
    std::vector<int> changedLoudness;                             // not the usual one below the gap
    int64_t gapSteps = 0;
    size_t arenaSize = 0;
    Buffer quietArena;                                            // like `arena`, but all zero between uses
    std::unique_ptr<Context> other;
    std::vector<char> reached;

    // ---- recording. All of it happens on the side: whatever is recorded, the rest calculates exactly the same.
    struct LeafTap { int lane, n, s; std::vector<int> slots; Buffer matrix, x; }; // sums of inner vertices of a leaf = matrix * x; x: J of its pairs, then its boundary values
    struct BranchTap { int slot, kind, row, lane, state; double a, b; BranchWeights w; };
    struct Watch { std::vector<LeafTap> leaves; std::vector<BranchTap> branches; };
    std::vector<Watch> watches;
    struct SharedTap { int slot; std::vector<std::pair<int, double>> x; }; // from separator values
    std::vector<SharedTap> shared;
    struct Output { int first, last; std::vector<std::pair<int, double>> sources, noise; }; // the sum of its slots, of sources, and of noise
    std::vector<Output> outputs;
    std::vector<double> slotValue, sourceValue, tape;
    static constexpr int tapeRows = 64;
    int taped = 0;
    bool overflow = false;                                        // a recorded value is not finite

    struct Segment { int first, last; bool near, watched; };     // consecutive groups at work
    std::vector<Segment> segments;
    bool segmentsStale = true;

    // ------------------------------------------------------------------------------------------------ set-up
    void build_memory() {
        struct Packed { size_t F, N, coef, limits, run, check; };
        struct Where { size_t phase, state, slot; };
        std::map<std::array<int, 3>, Packed> packed;
        const int count = static_cast<int>(plan.groups.size());
        std::vector<Packed> use(count);
        std::vector<Where> where(count);
        std::vector<double> ops;
        const auto room = [&](size_t n) { const size_t at = ops.size(); ops.resize(at + padded(n), 0.0); return at; };
        size_t hot = 0, held = 0, rest = 0;
        groups.resize(count);
        for (int k = 0; k < count; ++k) {
            const GroupPlan& p = plan.groups[k];
            const Domain& d = *plan.domains[p.domain];
            const Layout& l = *p.layout;
            Group& g = groups[k];
            g.stack = p.stack; g.n = static_cast<uint16_t>(d.n); g.R = static_cast<uint8_t>(l.R); g.s = static_cast<uint8_t>(d.s); g.S = static_cast<uint8_t>(p.stack ? d.s : packets(d.s));
            g.checks = static_cast<uint16_t>(l.checks.size()); g.alarm = l.alarm;
            g.solve = solve_function(l.R, p.stack); g.finish = finish_function(d.s, p.stack);
            const auto [it, fresh] = packed.try_emplace(p.key());
            if (fresh) {
                Packed& o = it->second;
                const size_t stride = 4 * static_cast<size_t>(l.R);
                o.F = room(stride * d.n); o.N = room(stride * d.s); o.coef = room(l.coef.size()); o.limits = room(l.limits.size());
                o.run = runs.size(); runs.insert(runs.end(), l.runs.begin(), l.runs.end());
                o.check = checks.size(); checks.insert(checks.end(), l.checks.begin(), l.checks.end());
                const auto put = [&](size_t column, int r, double x) { if (p.stack) { std::fill_n(ops.begin() + column + 4 * r, 4, x); } else { ops[column + r] = x; } };
                for (int j = 0; j < d.n; ++j) { for (int r = 0; r < d.n; ++r) { put(o.F + stride * j, r, d.F[j * d.n + r]); } }
                for (int b = 0; b < d.s; ++b) { for (int r = 0; r < d.n; ++r) { put(o.N + stride * b, r, d.N[b * d.n + r]); } }
                std::copy(l.coef.begin(), l.coef.end(), ops.begin() + o.coef);
                std::copy(l.limits.begin(), l.limits.end(), ops.begin() + o.limits);
            }
            use[k] = it->second;
            where[k].phase = hot; hot += 4 * l.R;
            where[k].state = hot; hot += 4 * static_cast<size_t>(l.state);
            where[k].slot = hot; hot = padded(hot + 4 * g.S);
            restAt.push_back(rest); rest += 4 * l.R;
            if (k < plan.withLines) { heldAt.push_back(held); held += 8 * static_cast<size_t>(l.ports); }
        }

        const size_t blocks = plan.uppers.size();
        std::vector<size_t> result(blocks), F(blocks), N(blocks), slotsOf(blocks), boundaryOf(blocks), groupBoundary(count);
        const auto keep = [&](const std::vector<double>& v) { const size_t at = room(v.size()); std::copy(v.begin(), v.end(), ops.begin() + at); return at; };
        unknownAt.assign(net.vertices, -1);
        for (size_t k = 0; k < blocks; ++k) {
            const auto& u = plan.uppers[k];
            result[k] = hot;
            hot = padded(hot + 4 * (packets(static_cast<int>(u.unknowns.size())) + packets(static_cast<int>(u.boundary.size()))));
            F[k] = keep(u.F); N[k] = keep(u.N);
            for (size_t j = 0; j < u.unknowns.size(); ++j) { unknownAt[u.unknowns[j]] = unknowns + static_cast<int>(j); }
            unknowns += 4 * packets(static_cast<int>(u.unknowns.size()));
        }
        operators = make_buffer(ops.size());
        std::copy(ops.begin(), ops.end(), operators.get());
        std::vector<double>().swap(ops);
        arena = make_buffer(hot);
        arenaSize = hot;
        heldWaves = make_buffer(held);
        restPhases = make_buffer(tolerance > 0 ? rest : 0);
        X = make_buffer(unknowns + 4);

        // Who contributes to which unknown, and who needs it.
        std::vector<std::vector<int>> slotsInto(net.vertices);
        for (int k = 0; k < count; ++k) {
            groupBoundary[k] = boundaryAt.size();
            const auto& leaves = plan.groups[k].leaves;
            for (int b = 0; b < groups[k].s; ++b) {
                for (size_t q = 0; q < leaves.size(); ++q) {
                    const int v = plan.leaves[leaves[q]].boundary[b];
                    boundaryAt.push_back(unknownAt[v]);
                    slotsInto[v].push_back(static_cast<int>(where[k].slot + (groups[k].stack ? 4 * b + q : b)));
                }
            }
        }
        for (size_t k = 0; k < blocks; ++k) {
            const auto& u = plan.uppers[k];
            boundaryOf[k] = boundaryAt.size();
            for (size_t j = 0; j < u.boundary.size(); ++j) { boundaryAt.push_back(unknownAt[u.boundary[j]]); slotsInto[u.boundary[j]].push_back(static_cast<int>(result[k] + 4 * packets(static_cast<int>(u.unknowns.size())) + j)); }
        }
        slotFirst = {0};
        for (size_t k = 0; k < blocks; ++k) {
            slotsOf[k] = slotFirst.size() - 1;
            for (const int v : plan.uppers[k].unknowns) { slotAt.insert(slotAt.end(), slotsInto[v].begin(), slotsInto[v].end()); slotFirst.push_back(static_cast<int>(slotAt.size())); }
        }
        const std::vector<size_t> portsOf = build_lines();
        size_t widest = 4096;
        for (const auto& g : groups) { widest = std::max<size_t>(widest, 4 * (g.R + g.S) + 8); }
        for (const auto& u : plan.uppers) { widest = std::max<size_t>(widest, 4 * (packets(static_cast<int>(u.unknowns.size())) + packets(static_cast<int>(u.boundary.size())))); }
        zeros = make_buffer(std::max(widest, 2 * net.lineDelay.size() + 8));
        for (auto& w : waves) { w.in = zeros.get(); }
        for (int k = 0; k < count; ++k) {
            Group& g = groups[k];
            const double* q = operators.get();
            g.F = q + use[k].F; g.N = q + use[k].N; g.coef = q + use[k].coef; g.limits = q + use[k].limits;
            g.run = runs.data() + use[k].run; g.check = checks.data() + use[k].check;
            g.phase = arena.get() + where[k].phase; g.state = arena.get() + where[k].state; g.slot = arena.get() + where[k].slot;
            g.boundary = boundaryAt.data() + groupBoundary[k]; g.port = ports.data() + portsOf[k]; g.source = zeros.get();
        }
        for (size_t k = 0; k < blocks; ++k) {
            const int n = static_cast<int>(plan.uppers[k].unknowns.size()), s = static_cast<int>(plan.uppers[k].boundary.size());
            uppers.push_back({operators.get() + F[k], operators.get() + N[k], arena.get() + result[k], boundaryAt.data() + boundaryOf[k], slotFirst.data() + slotsOf[k], slotAt.data(), n, packets(n), packets(s), s, unknownAt[plan.uppers[k].unknowns[0]]});
        }
        context->X = X.get();
        context->arena = arena.get();
        context->waves = waves.data();
    }

    // vertex -> index within a leaf, while the object lives
    class LocalIndex {
        std::vector<int>& index;
        const Leaf& leaf;
      public:
        LocalIndex(Engine& e, const Leaf& l) : index(e.localScratch), leaf(l) {
            index.resize(e.net.vertices, -1);
            for (size_t k = 0; k < leaf.inner.size(); ++k) { index[leaf.inner[k]] = static_cast<int>(k); }
            for (size_t k = 0; k < leaf.boundary.size(); ++k) { index[leaf.boundary[k]] = static_cast<int>(leaf.inner.size() + k); }
        }
        ~LocalIndex() { for (const int v : leaf.inner) { index[v] = -1; } for (const int v : leaf.boundary) { index[v] = -1; } }
        LocalIndex(const LocalIndex&) = delete;
        LocalIndex& operator=(const LocalIndex&) = delete;
        int operator[](int v) const { return v < 0 ? -1 : index[v]; }
    };
    std::vector<int> localScratch;

    // Lines with the same delay share a ring. Their ports are numbered in the order in which they send.
    std::vector<size_t> build_lines() {
        const size_t lines = net.lineDelay.size();
        std::vector<int> order(lines), first(lines, std::numeric_limits<int>::max());
        std::iota(order.begin(), order.end(), 0);
        int seen = 0;
        for (int k = 0; k < plan.withLines; ++k) { for (const int i : plan.groups[k].leaves) { for (const int b : plan.leaves[i].branches) { if (const int port = net.branches[b].port; port >= 0) { int& f = first[port / 2]; f = std::min(f, seen++); } } } }
        std::sort(order.begin(), order.end(), [&](int a, int b) { return std::pair(net.lineDelay[a], first[a]) < std::pair(net.lineDelay[b], first[b]); });
        std::vector<Port> place(2 * lines);
        scratch = make_buffer(2 * lines + 8);
        for (size_t b = 0; b < lines;) {
            const int64_t delay = net.lineDelay[order[b]];
            size_t e = b;
            while (e < lines && net.lineDelay[order[e]] == delay) { ++e; }
            Wave w{nullptr, static_cast<int>(2 * (e - b)), delay, scratch.get(), nullptr};
            if (delay < steps) { rings.push_back(make_buffer(static_cast<size_t>(delay) * w.ports)); w.ring = rings.back().get(); }
            for (size_t k = b; k < e; ++k) { for (const int side : {0, 1}) { place[2 * order[k] + side] = {static_cast<int>(waves.size()), static_cast<int>(2 * (k - b)) + side}; } }
            waves.push_back(w);
            ringAt.push_back(0);
            b = e;
        }
        waves.push_back({nullptr, 2, 0, scratch.get(), nullptr}); // for lanes without a port
        std::vector<size_t> portsOf;
        for (const auto& p : plan.groups) {
            const size_t at = ports.size();
            portsOf.push_back(at);
            ports.resize(at + 4 * p.layout->ports, Port{static_cast<int>(waves.size()) - 1, 0});
            for (size_t q = 0; q < p.leaves.size(); ++q) {
                const auto& branches = plan.leaves[p.leaves[q]].branches;
                for (size_t j = 0; j < branches.size(); ++j) {
                    if (const int port = net.branches[branches[j]].port; port >= 0) { const Place& x = p.layout->place[j]; ports[at + 4 * x.port + (p.stack ? static_cast<int>(q) : x.lane)] = place[port]; }
                }
            }
        }
        return portsOf;
    }

    struct Whereabouts { int group; Place place; const Member& member; };
    Whereabouts place_of(int branch) const {
        const int leaf = plan.leafOfPair[net.branches[branch].pair], k = groupOf[leaf];
        const auto& branches = plan.leaves[leaf].branches;
        const size_t j = std::find(branches.begin(), branches.end(), branch) - branches.begin();
        Place x = plan.groups[k].layout->place[j];
        if (x.lane < 0) { x.lane = laneOf[leaf]; }
        return {k, x, plan.domains[plan.leaves[leaf].domain]->members[j]};
    }
    Watch& watch(int k) {
        if (groups[k].watch < 0) { groups[k].watch = static_cast<int>(watches.size()); watches.emplace_back(); }
        return watches[groups[k].watch];
    }
    void build_outputs(const std::vector<Observation>& observed) {
        struct Row { int slot; const Observation* value; };
        std::map<int, std::vector<Row>> rowsOf; // per leaf
        int slots = 0;
        for (const auto& value : observed) {
            Output out{slots, slots, {}, {}};
            Terms sources = value.sources;
            for (const auto& [v, c] : value.vertices) {
                const int i = plan.innerOf[v];
                if (i < 0) {
                    if (shared.empty() || shared.back().slot < out.first) { shared.push_back({slots++, {}}); }
                    shared.back().x.push_back({unknownAt[v], static_cast<double>(c)});
                    continue;
                }
                auto& rows = rowsOf[i];
                if (rows.empty() || rows.back().value != &value) { rows.push_back({slots++, &value}); }
                const Leaf& leaf = plan.leaves[i];
                const Domain& d = *plan.domains[leaf.domain];
                const LocalIndex local(*this, leaf);
                for (int q = 0; q < d.inner; ++q) { for (const auto& t : net.injected[leaf.inner[q]]) { sources.push_back({t.signal, c * d.response(local[v], q, -1) * t.factor}); } }
            }
            for (const auto& [branch, weights] : value.inside) {
                const auto [k, x, m] = place_of(branch);
                watch(k).branches.push_back({slots++, m.kind, x.row, x.lane, x.state, m.a, m.b, weights});
                watch(k).branches.back().w.J /= m.a; // the state holds a * J
            }
            out.last = slots;
            std::map<int, real> weight;
            for (const auto& t : sources) { weight[t.signal] += t.factor; }
            for (const auto& [k, c] : weight) { if (c != 0) { out.sources.push_back({k, static_cast<double>(c)}); } }
            for (const auto& t : value.noise) { if (net.noise[t.signal].amplitude != 0) { out.noise.push_back({t.signal, static_cast<double>(t.factor)}); } }
            outputs.push_back(std::move(out));
        }
        for (const auto& [i, rows] : rowsOf) {
            const Leaf& leaf = plan.leaves[i];
            const Domain& d = *plan.domains[leaf.domain];
            const LocalIndex local(*this, leaf);
            const int columns = d.n + d.s, count = static_cast<int>(rows.size());
            LeafTap tap{laneOf[i], d.n, d.s, {}, make_buffer(4 * static_cast<size_t>(packets(count)) * columns), make_buffer(columns)};
            for (int r = 0; r < count; ++r) { // four at a time have a matrix of their own, so that no value depends on how many others there are
                double* to = tap.matrix.get() + 4 * columns * static_cast<size_t>(r / 4) + r % 4;
                const auto sum = [&](auto part) { real x = 0; for (const auto& [v, c] : rows[r].value->vertices) { if (plan.innerOf[v] == i) { x += c * part(local[v]); } } return static_cast<double>(x); };
                for (int j = 0; j < d.n; ++j) { to[4 * j] = sum([&](int v) { return d.response(v, local[net.pairs[leaf.pairs[j]].positive], local[net.pairs[leaf.pairs[j]].negative]); }); }
                for (int b = 0; b < d.s; ++b) { to[4 * (d.n + b)] = sum([&](int v) { return d.follows(v, b); }); }
                tap.slots.push_back(rows[r].slot);
            }
            watch(groupOf[i]).leaves.push_back(std::move(tap));
        }
        slotValue.assign(slots, 0.0);
        sourceValue.assign(outputs.size(), 0.0);
        tape.resize(tapeRows * std::max<size_t>(outputs.size(), 1));
    }

    void build_sources(const std::vector<Function>& functions) {
        const size_t count = groups.size();
        mixOf.assign(count, -1);
        feeds.resize(count);
        restless.assign(count, 0);
        driveOf.assign(net.branches.size(), -1);
        std::vector<size_t> at(count, 0);
        size_t room = 0;
        for (size_t k = 0; k < count; ++k) {
            const Group& g = groups[k];
            const GroupPlan& p = plan.groups[k];
            const Domain& d = *plan.domains[p.domain];
            Mix mix;
            mix.rows = g.R + g.S;
            const size_t stride = 4 * static_cast<size_t>(mix.rows);
            std::map<int, size_t> column;
            const auto weights = [&](int signal) {
                const auto [it, fresh] = column.try_emplace(signal, mix.signal.size());
                if (fresh) { mix.signal.push_back(signal); mix.weight.resize(mix.weight.size() + stride, 0.0); }
                return mix.weight.data() + it->second * stride;
            };
            for (size_t lane = 0; lane < p.leaves.size(); ++lane) {
                const int i = p.leaves[lane];
                const Leaf& leaf = plan.leaves[i];
                const LocalIndex local(*this, leaf);
                const auto cell = [&](double* w, int r) -> double& { return p.stack ? w[4 * r + lane] : w[r]; };
                const auto inject = [&](int v, int q) { // a current into vertex v, which has index q
                    for (const auto& t : net.injected[v]) {
                        double* w = weights(t.signal);
                        if (q >= d.inner) { cell(w + 4 * g.R, q - d.inner) += static_cast<double>(t.factor); continue; }
                        for (int r = 0; r < d.n; ++r) { cell(w, r) += static_cast<double>((d.response(local[net.pairs[leaf.pairs[r]].positive], q, -1) - d.response(local[net.pairs[leaf.pairs[r]].negative], q, -1)) * t.factor); }
                        for (int b = 0; b < d.s; ++b) { cell(w + 4 * g.R, b) += static_cast<double>(d.share[q * d.s + b] * t.factor); }
                    }
                };
                for (int q = 0; q < d.inner; ++q) { inject(leaf.inner[q], q); }
                for (int q = 0; q < d.s; ++q) { if (plan.seenBy[leaf.boundary[q]] == i) { inject(leaf.boundary[q], d.inner + q); } }
                for (size_t j = 0; j < leaf.branches.size(); ++j) {
                    const auto& b = net.branches[leaf.branches[j]];
                    const Place& x = p.layout->place[j];
                    for (const auto& t : b.phaseOffset) { cell(weights(t.signal), d.members[j].pair) += static_cast<double>(t.factor); }
                    if (!b.noisy && b.current.empty()) { continue; }
                    if (x.drive < 0) { throw NotCovered{"driven capacitor"}; }
                    driveOf[leaf.branches[j]] = static_cast<int>(drives.size());
                    for (const auto& t : b.current) { feeds[k].push_back({static_cast<int>(drives.size()), t.signal, static_cast<double>(b.a * t.factor)}); }
                    drives.push_back(g.state + 4 * x.drive + (x.lane < 0 ? static_cast<int>(lane) : x.lane));
                    restless[k] |= b.noisy;
                }
            }
            if (mix.signal.empty()) { continue; }
            mixOf[k] = static_cast<int>(mixes.size());
            mixes.push_back(std::move(mix));
            at[k] = room;
            room += padded(stride);
        }
        fed.assign(drives.size(), 0.0);
        sourceVectors = make_buffer(room);
        for (size_t k = 0; k < count; ++k) { if (mixOf[k] >= 0) { groups[k].source = sourceVectors.get() + at[k]; } }
        size_t weights = 0;
        for (const auto& m : mixes) { weights += padded(m.weight.size()); }
        sourceWeights = make_buffer(weights);
        weights = 0;
        for (auto& m : mixes) {
            m.packed = std::copy(m.weight.begin(), m.weight.end(), sourceWeights.get() + weights) - m.weight.size();
            weights += padded(m.weight.size());
            std::vector<double>().swap(m.weight);
        }

        for (int v = 0; v < net.vertices; ++v) {
            if (plan.seenBy[v] >= 0) { continue; }
            for (const auto& t : net.injected[v]) {
                if (plan.upperOf[v] < 0) { throw NotCovered{"source without a circuit"}; }
                upperSources.push_back({plan.upperOf[v], unknownAt[v] - uppers[plan.upperOf[v]].at, t.signal, static_cast<double>(t.factor)});
            }
        }
        std::stable_sort(upperSources.begin(), upperSources.end(), [](const UpperSource& a, const UpperSource& b) { return a.upper < b.upper; });
        for (size_t k = 0, q = 0; k <= uppers.size(); ++k) { while (q < upperSources.size() && upperSources[q].upper < static_cast<int>(k)) { ++q; } upperSourceFirst.push_back(static_cast<int>(q)); }

        signals.assign(net.signals.size(), 0.0);
        groupsWith.resize(signals.size());
        uppersWith.resize(signals.size());
        const auto note = [](std::vector<int>& v, int k) { if (v.empty() || v.back() != k) { v.push_back(k); } };
        for (int k = 0; k < static_cast<int>(count); ++k) {
            if (mixOf[k] >= 0) { for (const int s : mixes[mixOf[k]].signal) { note(groupsWith[s], k); } }
            for (const auto& f : feeds[k]) { note(groupsWith[f.signal], k); }
        }
        for (const auto& s : upperSources) { note(uppersWith[s.signal], s.upper); }
        stale.assign(count, 0);
        for (size_t k = 0; k < functions.size(); ++k) { sources.push_back({functions[k]}); sources.back().type = net.sourceType[k]; }
        for (size_t s = 0; s < net.signals.size(); ++s) { sources[net.signals[s].source].signal[static_cast<int>(net.signals[s].kind)] = static_cast<int>(s); }
        for (size_t k = 0; k < sources.size(); ++k) {
            const auto& s = sources[k];
            const bool recorded = std::any_of(request.sources.begin(), request.sources.end(), [&](const auto& r) { return r.first == k; });
            if (recorded || s.signal[0] >= 0 || s.signal[1] >= 0 || s.signal[2] >= 0) { live.push_back(static_cast<int>(k)); }
        }
    }

    void build_noise() {
        const size_t count = net.noise.size();
        from.resize(count); to.resize(count); gain.resize(count); drawn.resize(count);
        into.assign(count, -1);
        level.assign(drives.size(), 0.0);
        goal = rise = level;
        for (size_t k = 0; k < count; ++k) {
            const auto& s = net.noise[k];
            from[k] = s.from; to[k] = s.to;
            loudness.push_back(s.amplitude);
            noisy = noisy || s.amplitude != 0;
            if (s.branch < 0) { continue; }
            into[k] = driveOf[s.branch];
            gain[k] = static_cast<double>(net.branches[s.branch].a * s.gain * s.amplitude);
            loud.push_back(into[k]);
        }
        std::sort(loud.begin(), loud.end());
        loud.erase(std::unique(loud.begin(), loud.end()), loud.end());
    }

    void build_rest() {
        const int count = static_cast<int>(groups.size()), blocks = static_cast<int>(uppers.size());
        awake.assign(count, 1);
        watched.assign(count, 0);
        lastChange.assign(count, 0.0);
        limit.assign(count + blocks, stirring);
        fedAt.assign(count, std::numeric_limits<int64_t>::min());
        size_t widest = 0;
        for (const auto& p : plan.groups) { cost.push_back(p.cost); totalCost += cost.back(); widest = std::max(widest, p.layout->past.size()); }
        stateBefore = make_buffer(4 * widest);
        heldBoundary.assign(boundaryAt.size(), 0.0);
        busyBelow.assign(blocks, 0);
        upperChanged.assign(blocks, 0);
        solved.assign(blocks, 1);
        std::vector<int> blockOf(unknowns, -1);
        for (int k = 0; k < blocks; ++k) { std::fill_n(blockOf.begin() + uppers[k].at, uppers[k].n, k); }
        for (int k = 0; k < count + blocks; ++k) {
            const int* b = k < count ? groups[k].boundary : uppers[k - count].boundary;
            std::vector<int> above;
            for (int j = 0; j < (k < count ? width(k) : uppers[k - count].s); ++j) { above.push_back(blockOf[b[j]]); }
            std::sort(above.begin(), above.end());
            above.erase(std::unique(above.begin(), above.end()), above.end());
            if (k < count || busyBelow[k - count]) { for (const int p : above) { ++busyBelow[p]; } }
            parent.insert(parent.end(), above.begin(), above.end());
            parentFirst.push_back(static_cast<int>(parent.size()));
        }
    }
    int width(int k) const { return groups[k].s * (groups[k].stack ? 4 : 1); }

    void build_gaps() {
        for (size_t k = 0; k < groups.size(); ++k) {
            const auto& p = plan.groups[k];
            const auto& members = plan.domains[p.domain]->members;
            gapsOf.push_back(gapAt.size());
            if (std::none_of(members.begin(), members.end(), [](const Member& m) { return std::isfinite(m.subgap); })) { continue; }
            gapAt.resize(gapAt.size() + 4 * p.layout->checks.size(), -1);
            for (size_t j = 0; j < members.size(); ++j) {
                const Member& m = members[j];
                if (!std::isfinite(m.subgap)) { continue; }
                const Place& x = p.layout->place[j];
                size_t check = 0;
                while (p.layout->checks[check].state != x.state) { ++check; }
                for (size_t q = 0; q < p.leaves.size(); ++q) {
                    const Branch& b = net.branches[plan.leaves[p.leaves[q]].branches[j]];
                    const int lane = x.lane < 0 ? static_cast<int>(q) : x.lane, noise = b.noise >= 0 && net.noise[b.noise].amplitude != 0 ? b.noise : -1;
                    gapAt[gapsOf.back() + 4 * check + lane] = static_cast<int>(gaps.size());
                    gaps.push_back({static_cast<int>(k), lane, 4 * x.row + lane, m.pair, x.folded ? 4 * (x.state + 4) + lane : -1, m.a, m.b, b.normal, {b.beyond[0], b.beyond[1]}, noise, noise >= 0 && net.noise[noise].branch >= 0 ? -net.noise[noise].gain : 0});
                }
            }
        }
        context->crossings = &crossings;
        reached.assign(uppers.size(), 0);
    }

    // ------------------------------------------------------------------------------------------------ recording
    // Right after a group has taken a step: what its inner vertices will follow from once the boundary values are known.
    void note_currents(const Group& g) {
        const double* J = context->current;
        for (auto& t : watches[g.watch].leaves) { for (int j = 0; j < t.n; ++j) { t.x[j] = g.stack ? J[4 * j + t.lane] : J[j]; } }
    }
    // turn: of the last step the group took
    void observe(const Group& g, int turn) {
        Watch& w = watches[g.watch];
        for (auto& t : w.leaves) {
            for (int b = 0; b < t.s; ++b) { t.x[t.n + b] = X[g.boundary[g.stack ? 4 * b + t.lane : b]]; }
            for (size_t r = 0; r < t.slots.size(); r += 4) {
                alignas(32) double y[4];
                combine(t.matrix.get() + r * (t.n + t.s), 1, t.x.get(), t.n + t.s, zeros.get(), y);
                for (size_t k = r; k < std::min(r + 4, t.slots.size()); ++k) { slotValue[t.slots[k]] = y[k - r]; }
            }
        }
        for (const auto& t : w.branches) {
            const double* z = g.state + 4 * t.state + t.lane;
            const bool ring = is_junction(t.kind) || t.kind == PlainCapacitor;
            const double J = ring ? z[16] : is_line(t.kind) ? z[8] : z[4], phase = t.a * g.phase[4 * t.row + t.lane] + t.b * J;
            double value = t.w.phase * phase + t.w.J * J;
            if (ring) {
                const double a = z[4 * (turn & 3)], b = z[4 * ((turn - 1) & 3)], c = z[4 * ((turn - 2) & 3)], d = z[4 * ((turn - 3) & 3)];
                value += t.w.past * ((4 * a - b) / 3) + t.w.rate1 * (a - (4 * b - c) / 3) + t.w.rate2 * (b - (4 * c - d) / 3);
            } else if (is_line(t.kind)) { value += t.w.past * z[12] + t.w.wave * z[16]; }
            slotValue[t.slot] = value;
        }
    }
    // What a recorded value takes from the separators, sources and noise of the last step, before these move on.
    void observe_shared() {
        for (const auto& t : shared) { double v = 0; for (const auto& [k, c] : t.x) { v += c * X[k]; } slotValue[t.slot] = v; }
        for (size_t o = 0; o < outputs.size(); ++o) {
            const auto& out = outputs[o];
            if (out.sources.empty() && out.noise.empty()) { continue; }
            double v = 0;
            for (const auto& [k, c] : out.sources) { v += c * signals[k]; }
            for (const auto& [k, c] : out.noise) { v += c * loudness[k] * noise_now(k); }
            sourceValue[o] = v;
        }
    }
    void record(int64_t step) {
        double* row = tape.data() + static_cast<size_t>(taped) * outputs.size();
        for (size_t o = 0; o < outputs.size(); ++o) { double v = sourceValue[o]; for (int k = outputs[o].first; k < outputs[o].last; ++k) { v += slotValue[k]; } row[o] = v; }
        if (step < 0) { for (size_t o = 0; o < outputs.size(); ++o) { request.before[o][static_cast<size_t>(-step - 1)] = row[o]; } }
        else if (++taped == tapeRows) { write_tape(); }
    }
    void write_tape() { // turned from steps to histories, a block at a time
        double sum = 0; // zero unless something is not a finite number
        for (size_t o = 0; o < outputs.size(); ++o) { auto& v = *request.histories[o]; const size_t n = v.size(); v.resize(n + taped); for (int t = 0; t < taped; ++t) { v[n + t] = tape[t * outputs.size() + o]; sum += v[n + t] * 0.0; } }
        overflow = overflow || sum != 0;
        taped = 0;
    }

    // ------------------------------------------------------------------------------------------------ one step
    double* held(const int* boundary) { return heldBoundary.data() + (boundary - boundaryAt.data()); }
    // Rounding keeps large phases in motion, so no limit is smaller than that.
    static double at_least_rounding(double x, double size) { return std::max(x, 32 * std::numeric_limits<double>::epsilon() * size); }
    void hold_block(int q) { limit[groups.size() + q] = at_least_rounding(stirring, hold_boundary(X.get(), uppers[q].boundary, uppers[q].s, held(uppers[q].boundary))); }
    // The block that uses the result of a group or block (numbered after the groups) has one more or less to wait for.
    void count_busy(int k, int by) {
        for (int q = parentFirst[k]; q < parentFirst[k + 1]; ++q) {
            int& busy = busyBelow[parent[q]];
            const bool before = busy > 0;
            busy += by;
            if (before == (busy > 0)) { continue; }
            if (before) { hold_block(parent[q]); }
            count_busy(static_cast<int>(groups.size()) + parent[q], by);
        }
    }
    void wake(int k) { // its past phases need no care: they were all the same when it went to rest
        if (awake[k]) { return; }
        awake[k] = 1;
        --asleep;
        restingCost -= cost[k];
        resting.erase(std::find(resting.begin(), resting.end(), k));
        segmentsStale = true;
        watched[k] = 0;
        count_busy(k, 1);
    }
    void put_to_rest() { // once the step is complete
        // The state has settled with the separator values of the last step. If they move just now, so will the state.
        settled.erase(std::remove_if(settled.begin(), settled.end(), [&](int k) { return boundary_stirs(X.get(), groups[k].boundary, width(k), held(groups[k].boundary), limit[k]); }), settled.end());
        double saved = restingCost;
        for (const int k : settled) { saved += cost[k]; }
        if (saved >= 0.05 * totalCost) { // otherwise not worth the trouble
            if (!asleep) { for (int q = 0; q < static_cast<int>(uppers.size()); ++q) { hold_block(q); } }
            for (const int k : settled) {
                awake[k] = 0;
                ++asleep;
                resting.push_back(k);
                count_busy(k, -1);
                if (k < plan.withLines) { note_waves(*context, groups[k].port, plan.groups[k].layout->ports, heldWaves.get() + heldAt[k]); }
            }
            restingCost = saved;
            segmentsStale = true;
        }
        settled.clear();
    }
    void find_segments() {
        segments.clear();
        segmentsStale = false;
        for (int k = 0; k < static_cast<int>(groups.size()); ++k) {
            if (!awake[k]) { continue; }
            const bool near = k < plan.near, seen = groups[k].watch >= 0;
            if (!segments.empty() && segments.back().last == k && segments.back().near == near && segments.back().watched == seen) { ++segments.back().last; }
            else { segments.push_back({k, k + 1, near, seen}); }
        }
    }
    // Called every `checkEvery` steps with the largest change since the last call. When only the slowest motion of a
    // group is left, its changes shrink by a constant factor, so what is still to come is change^2 / (before - change).
    bool has_settled(int k, double change, double still) {
        const double before = std::exchange(lastChange[k], change);
        if (watched[k] < 2) { ++watched[k]; return false; }
        return change <= still && (change <= 0.01 * still || change * change <= still * (before - change));
    }

    void update_sources(double time, int64_t step) {
        if (time >= nextWake) {
            nextWake = std::numeric_limits<double>::infinity();
            for (size_t z = 0; z < constant.size();) {
                const int k = constant[z];
                if (time >= sources[k].wake) { live.push_back(k); sources[k].same = 0; constant[z] = constant.back(); constant.pop_back(); }
                else { nextWake = std::min(nextWake, sources[k].wake); ++z; }
            }
        }
        for (size_t z = 0; z < live.size();) {
            const int k = live[z];
            Source& s = sources[k];
            // 4/3 of the last value minus 1/3 of the one before, in a form that stays put when both are equal.
            const auto history = [](double last, double older) { return last + (last - older) / 3.0; };
            const double before = s.value, past = history(s.phase1, s.phase2);
            s.value = s.f.value(time);
            double now[3];
            if (s.type == SourceType::Phase) { now[1] = s.value; now[0] = (now[1] - past) / phasePerVolt; } else { now[0] = s.value; now[1] = phasePerVolt * now[0] + past; }
            now[2] = (3.0 / (2.0 * h)) * (now[0] - history(s.volt1, s.volt2));
            s.phase2 = s.phase1; s.phase1 = now[1];
            s.volt2 = s.volt1; s.volt1 = now[0];
            bool changed = s.value != before;
            for (int q = 0; q < 3; ++q) {
                const int signal = s.signal[q];
                if (signal < 0 || signals[signal] == now[q]) { continue; }
                signals[signal] = now[q];
                changed = true;
                for (const int g : groupsWith[signal]) { if (!stale[g]) { stale[g] = 1; staleGroups.push_back(g); } }
                for (const int u : uppersWith[signal]) { upperChanged[u] = 1; }
            }
            s.same = changed ? 0 : s.same + 1;
            // Once everything derived from it repeats, a source need not be looked at while it is constant.
            if (s.same >= 4 && (s.wake = s.f.held_until(time)) > time) {
                if (std::isfinite(s.wake)) { constant.push_back(k); nextWake = std::min(nextWake, s.wake); }
                live[z] = live.back();
                live.pop_back();
            } else { ++z; }
        }
        for (const int k : staleGroups) {
            stale[k] = 0;
            fedAt[k] = step;
            wake(k);
            if (mixOf[k] >= 0) {
                const Mix& m = mixes[mixOf[k]];
                scratchSignals.resize(std::max(scratchSignals.size(), m.signal.size()));
                for (size_t j = 0; j < m.signal.size(); ++j) { scratchSignals[j] = signals[m.signal[j]]; }
                combine(m.packed, m.rows, scratchSignals.data(), static_cast<int>(m.signal.size()), zeros.get(), const_cast<double*>(groups[k].source));
            }
            for (const auto& f : feeds[k]) { fed[f.drive] = 0; }
            for (const auto& f : feeds[k]) { fed[f.drive] += f.weight * signals[f.signal]; }
            for (const auto& f : feeds[k]) { drives[f.drive][0] = fed[f.drive] + level[f.drive]; }
        }
        staleGroups.clear();
    }

    void update_noise(double time) {
        auto& clock = net.clock;
        if (!noisy || time < clock.delay) { return; }
        size_t ticks = 0;
        if (clock.end <= clock.begin) { clock.end = clock.begin + clock.interval; }
        while (time >= clock.end) { clock.begin = clock.end; clock.end = clock.begin + clock.interval; ++ticks; }
        if (ticks || !noiseBegun) {
            const size_t count = from.size();
            if (ticks) { // each device draws all its numbers before the next one
                drawn.resize(std::max(drawn.size(), count * ticks));
                Rng::normals_noise(drawn.data(), count * ticks);
                if (ticks == 1) { from.swap(to); for (size_t k = 0; k < count; ++k) { to[k] = drawn[k] / clock.scale; } }
                else { for (size_t k = 0; k < count; ++k) { from[k] = drawn[(k + 1) * ticks - 2] / clock.scale; to[k] = drawn[(k + 1) * ticks - 1] / clock.scale; } }
            }
            for (const int d : loud) { level[d] = goal[d]; goal[d] = 0; }
            if (ticks != 1 || !noiseBegun) { for (const int d : loud) { level[d] = 0; } for (size_t k = 0; k < count; ++k) { if (into[k] >= 0) { level[into[k]] += gain[k] * from[k]; } } }
            for (size_t k = 0; k < count; ++k) { if (into[k] >= 0) { goal[into[k]] += gain[k] * to[k]; } }
            for (const int d : loud) { drives[d][0] = fed[d] + level[d]; drives[d][4] = goal[d] - level[d]; }
            noiseBegun = true;
        }
        ramp = (time - clock.begin) / (clock.end - clock.begin);
        std::fill_n(context->ramp, 4, ramp);
    }

    double noise_now(int k) const { return noiseBegun ? from[k] + (to[k] - from[k]) * ramp : 0; }

    void turn_rings(int64_t step) {
        if (step <= 0) { return; }
        std::fill_n(context->begun, 4, ~uint64_t(0));
        for (size_t k = 0; k < ringAt.size(); ++k) {
            Wave& w = waves[k];
            if (!w.ring) { continue; }
            w.out = w.ring + ringAt[k] * w.ports; // the last step leaves here; what left `delay` steps before the coming one arrives
            if (++ringAt[k] == w.delay) { ringAt[k] = 0; }
            w.in = w.ring + ringAt[k] * w.ports;
        }
    }

    void solve_separators() {
        Context& c = *context;
        const int blocks = static_cast<int>(uppers.size()), count = static_cast<int>(groups.size());
        for (int k = 0; k < blocks; ++k) {
            if (asleep) {
                if (upperChanged[k]) { for (int q = parentFirst[count + k]; q < parentFirst[count + k + 1]; ++q) { upperChanged[parent[q]] = 1; } }
                else if (!busyBelow[k]) { continue; }
            }
            const Upper& u = uppers[k];
            gather_slots(c.arena, u, c.z);
            for (int q = upperSourceFirst[k]; q < upperSourceFirst[k + 1]; ++q) { c.z[upperSources[q].row] += upperSources[q].weight * signals[upperSources[q].signal]; }
            combine(u.F, u.R + u.S, c.z, u.n, zeros.get(), u.result);
        }
        for (int k = blocks; k-- > 0;) {
            const Upper& u = uppers[k];
            if (asleep && !busyBelow[k]) {
                solved[k] = upperChanged[k] || stirs(count + k, u.boundary, u.s);
                if (!solved[k]) { continue; }
                hold_block(k);
            }
            solved[k] = 1;
            upperChanged[k] = 0;
            solve_upper(c, u);
        }
    }
    void stir_groups() {
        for (size_t z = 0; z < resting.size();) {
            const int k = resting[z];
            if (stirs(k, groups[k].boundary, width(k))) { wake(k); } else { ++z; }
        }
    }

    // How the separator values change per unit of J of a junction.
    const std::vector<double>& answer(int id) {
        const auto [it, fresh] = answers.try_emplace(id);
        if (!fresh) { return it->second; }
        const Gap& q = gaps[id];
        const Group& g = groups[q.group];
        const int count = static_cast<int>(groups.size()), blocks = static_cast<int>(uppers.size());
        std::vector<double> x(unknowns + 8, 0.0);
        if (!quietArena) { // calloc: only the parts in use take memory
            quietArena.reset(static_cast<double*>(std::calloc(arenaSize + 8, sizeof(double))));
            if (!quietArena) { throw std::bad_alloc(); }
            other = std::make_unique<Context>();
        }
        double* quiet = reinterpret_cast<double*>((reinterpret_cast<uintptr_t>(quietArena.get()) + 63) & ~uintptr_t(63));
        double* slot = quiet + (g.slot - arena.get());
        const auto spread = [&](int k) { for (int p = parentFirst[k]; p < parentFirst[k + 1]; ++p) { reached[parent[p]] = 1; } };
        for (int b = 0; b < g.s; ++b) { slot[g.stack ? 4 * b + q.lane : b] = g.N[4 * g.R * b + q.row]; }
        spread(q.group);
        Context& c = *other;
        const auto shifted = [&](const Upper& u) { Upper v = u; v.result = quiet + (u.result - arena.get()); return v; };
        for (int k = 0; k < blocks; ++k) {
            if (!reached[k]) { continue; }
            const Upper u = shifted(uppers[k]);
            gather_slots(quiet, u, c.z);
            combine(u.F, u.R + u.S, c.z, u.n, zeros.get(), u.result);
            spread(count + k);
        }
        Buffer values = make_buffer(unknowns + 4);
        c.X = values.get();
        for (int k = blocks; k-- > 0;) { solve_upper(c, shifted(uppers[k])); }
        std::copy_n(values.get(), unknowns, x.begin());
        for (int k = 0; k < blocks; ++k) { if (reached[k]) { std::fill_n(quiet + (uppers[k].result - arena.get()), 4 * (uppers[k].R + uppers[k].S), 0.0); reached[k] = 0; } }
        std::fill_n(slot, 4 * g.S, 0.0);
        answered += x.size() * sizeof(double);
        it->second = std::move(x);
        return it->second;
    }
    // Sum over the boundary of the group of a junction: operator row times separator values.
    double from_boundary(const Gap& q, const double* x) const {
        const Group& g = groups[q.group];
        double sum = 0;
        for (int b = 0; b < g.s; ++b) { sum += g.N[4 * g.R * b + q.row] * x[g.boundary[g.stack ? 4 * b + q.lane : b]]; }
        return sum;
    }
    const double* column(const Gap& q) const { return groups[q.group].F + 4 * groups[q.group].R * static_cast<ptrdiff_t>(q.column); }

    // The step has been solved as if every junction were below its gap. Those that are not pass an additional current
    //     u = extra * (phase - past) + shift + noise,
    // which in turn changes their phases, through the circuit, by -W u. That leaves a few equations for u; the rest of
    // the circuit then follows from its response to these currents. The result is that of a matrix with the changed
    // conductances, without having to factor it. False: too many at once.
    bool cross_gaps() {
        constexpr size_t most = 200, memory = size_t(1) << 26;
        if (crossings.size() > most) { return false; }
        ++gapSteps;
        const size_t m = crossings.size();
        active.clear();
        extra.clear();
        for (const auto& x : crossings) {
            const int id = gapAt[gapsOf[x.group - groups.data()] + 4 * x.check + x.lane];
            const Gap& q = gaps[id];
            const bool normal = !(std::fabs(x.ahead) < q.normal);
            const auto& r = q.region[normal];
            const Group& g = groups[q.group];
            const double phase = q.a * (g.phase[q.row] + from_boundary(q, X.get())) + (q.state < 0 ? 0 : q.b * g.state[q.state]);
            double current = r.extra * (phase - x.past) + (x.ahead < 0 ? -r.shift : r.shift);
            if (q.noise >= 0) {
                current += q.share * (r.amplitude - net.noise[q.noise].amplitude) * noise_now(q.noise);
                loudness[q.noise] = r.amplitude;
                changedLoudness.push_back(q.noise);
            }
            active.push_back(2 * id + normal);
            extra.push_back(current);
        }
        if (active != activeBefore) { // the equations have changed
            if (answered + m * unknowns * sizeof(double) > memory) { answers.clear(); answered = 0; }
            feedback.assign(m * m, 0.0);
            pivots.assign(m, 0);
            for (size_t c = 0; c < m; ++c) {
                const Gap& from = gaps[active[c] / 2];
                const auto& x = answer(active[c] / 2);
                for (size_t r = 0; r < m; ++r) {
                    const Gap& to = gaps[active[r] / 2];
                    double w = from_boundary(to, x.data());
                    if (to.group == from.group && (!groups[to.group].stack || to.lane == from.lane)) { w += column(from)[to.row]; }
                    w *= to.a * from.a;
                    if (r == c) { w += to.a * to.b; }
                    feedback[r * m + c] = to.region[active[r] & 1].extra * w + (r == c);
                }
            }
            for (size_t k = 0; k < m; ++k) {
                size_t p = k;
                for (size_t r = k + 1; r < m; ++r) { if (std::fabs(feedback[r * m + k]) > std::fabs(feedback[p * m + k])) { p = r; } }
                pivots[k] = static_cast<int>(p);
                if (p != k) { std::swap_ranges(feedback.begin() + k * m, feedback.begin() + (k + 1) * m, feedback.begin() + p * m); }
                for (size_t r = k + 1; r < m; ++r) {
                    const double f = feedback[r * m + k] /= feedback[k * m + k];
                    if (f != 0) { for (size_t c = k + 1; c < m; ++c) { feedback[r * m + c] -= f * feedback[k * m + c]; } }
                }
            }
            activeBefore = active;
        }
        for (size_t k = 0; k < m; ++k) { std::swap(extra[k], extra[pivots[k]]); }
        for (size_t k = 0; k < m; ++k) { for (size_t r = k + 1; r < m; ++r) { extra[r] -= feedback[r * m + k] * extra[k]; } }
        for (size_t k = m; k-- > 0;) { for (size_t c = k + 1; c < m; ++c) { extra[k] -= feedback[k * m + c] * extra[c]; } extra[k] /= feedback[k * m + k]; }

        for (size_t c = 0; c < m; ++c) {
            const Gap& q = gaps[active[c] / 2];
            Group& g = groups[q.group];
            const double change = -q.a * extra[c], *F = column(q);
            if (q.state >= 0) { g.state[q.state] += change; }
            if (g.watch >= 0) { for (auto& t : watches[g.watch].leaves) { if (!g.stack || t.lane == q.lane) { t.x[q.column] += change; } } }
            const int by = g.stack ? 4 : 1;
            for (int r = g.stack ? q.lane : 0; r < 4 * g.R; r += by) { g.phase[r] += F[r] * change; }
            for (int b = 0; b < g.s; ++b) { g.slot[g.stack ? 4 * b + q.lane : b] += g.N[4 * g.R * b + q.row] * change; }
            settled.erase(std::remove(settled.begin(), settled.end(), q.group), settled.end());
            extra[c] = change;
        }
        for (int k = static_cast<int>(uppers.size()); k-- > 0;) {
            const Upper& u = uppers[k];
            if (solved[k]) { for (size_t c = 0; c < m; ++c) { const double* x = answer(active[c] / 2).data(); for (int j = u.at; j < u.at + u.n; ++j) { X[j] += x[j] * extra[c]; } } }
            else if (stirs(static_cast<int>(groups.size()) + k, u.boundary, u.s)) { hold_block(k); solved[k] = 1; solve_upper(*context, u); }
        }
        return true;
    }
    // Whether a boundary value of a group or block at rest has moved. Only blocks solved in this step can do that.
    bool stirs(int k, const int* boundary, int n) {
        for (int q = parentFirst[k]; q < parentFirst[k + 1]; ++q) { if (solved[parent[q]]) { return boundary_stirs(X.get(), boundary, n, held(boundary), limit[k]); } }
        return false;
    }

    // recording: note what was recorded of the last step; next: this step will be recorded
    int step_domains(int64_t step, bool recording, bool next) {
        constexpr int64_t checkEvery = 64;
        next = next || (step + 1) % checkEvery == 0; // for groups that may go to rest then
        Context& c = *context;
        const int turn = static_cast<int>(step & 3), count = static_cast<int>(groups.size());
        const RowFunction* rows = row_functions(turn);
        // Waves that arrive within the step leave before anything is received.
        for (int k = 0; k < plan.near; ++k) {
            if (!awake[k]) { continue; }
            groups[k].finish(c.X, groups[k]);
            const auto& near = plan.groups[k].layout->near;
            send_near(c, groups[k], near.data(), near.size());
        }
        if (plan.withLines) {
            for (size_t z = 0; z < resting.size();) {
                const int k = resting[z];
                if (k >= plan.withLines || !repeat_waves(c, groups[k].port, plan.groups[k].layout->ports, heldWaves.get() + heldAt[k], limit[k])) { ++z; continue; }
                wake(k);
                if (k < plan.near) { groups[k].finish(c.X, groups[k]); }
            }
        }
        if (segmentsStale) { find_segments(); }
        visits += count - asleep;
        int limits = 0;
        if (tolerance > 0 && step > 0 && step % checkEvery == 0) { // see who has come to rest
            for (const auto& s : segments) {
                for (int k = s.first; k < s.last; ++k) {
                    Group& g = groups[k];
                    if (!s.near) { g.finish(c.X, g); }
                    if (s.watched) { observe(g, turn + 3); } // what it shows from now on, should it go to rest
                    bool quiet = false;
                    double still = 0;
                    const Layout& l = *plan.groups[k].layout;
                    if (!restless[k]) {
                        const Motion motion = moved(g.phase, restPhases.get() + restAt[k], g.R);
                        const double size = std::max(motion.size, hold_boundary(X.get(), g.boundary, width(k), held(g.boundary)));
                        limit[k] = at_least_rounding(stirring, size);
                        still = at_least_rounding(tolerance, size);
                        quiet = has_settled(k, motion.change, still) && fedAt[k] != step; // the state shows a source only one step later
                    }
                    if (quiet) { note_state(g.state, l.past.data(), l.past.size(), stateBefore.get()); }
                    limits |= step_group(c, g, rows, turn);
                    if (s.watched) { note_currents(g); }
                    if (quiet && repeats(g.state, l.rings.data(), l.rings.size(), l.past.data(), l.past.size(), stateBefore.get(), 0.1 * still)) { settled.push_back(k); }
                }
            }
            return limits;
        }
        for (const auto& s : segments) {
            Group *g = groups.data() + s.first, *end = groups.data() + s.last;
            if (!s.watched || !(recording || next)) { limits |= s.near ? step_groups<false>(c, g, end, rows, turn) : step_groups<true>(c, g, end, rows, turn); continue; }
            for (; g != end; ++g) {
                if (!s.near) { g->finish(c.X, *g); }
                if (recording) { observe(*g, turn + 3); }
                limits |= step_group(c, *g, rows, turn);
                if (next) { note_currents(*g); }
            }
        }
        return limits;
    }

    // Values that are not numbers spread but never go away, so looking once at the end is enough.
    bool is_finite() const {
        for (int k = 0; k < unknowns; ++k) { if (!std::isfinite(X[k])) { return false; } }
        return std::all_of(groups.begin(), groups.end(), [](const Group& g) { return std::all_of(g.phase, g.phase + 4 * g.R, [](double x) { return std::isfinite(x); }); });
    }

  public:
    Engine(Network&& network, Plan&& division, const std::vector<Observation>& observed, const std::vector<Function>& functions, Request& r)
        : net(std::move(network)), plan(std::move(division)), request(r), h(r.h), tolerance(r.restTolerance), stirring(0.1 * tolerance * std::min(1.0, (h / 0.05e-12) * (h / 0.05e-12))), steps(static_cast<int64_t>(r.steps)) {
        groupOf.assign(plan.leaves.size(), -1);
        laneOf = groupOf;
        for (size_t k = 0; k < plan.groups.size(); ++k) { const auto& v = plan.groups[k].leaves; for (size_t q = 0; q < v.size(); ++q) { groupOf[v[q]] = static_cast<int>(k); laneOf[v[q]] = static_cast<int>(q); } }
        for (const auto& value : observed) { for (const auto& x : value.inside) { if (const auto at = place_of(x.branch); !at.place.folded) { keep_currents(plan, at.group); } } }
        build_memory();
        build_outputs(observed);
        build_sources(functions);
        build_noise();
        build_rest();
        build_gaps();
        // The time loop needs neither the matrices nor the bookkeeping that led to them.
        plan.domains.clear();
        plan.uppers.clear();
        plan.leaves.clear();
        net.stamps.clear();
        net.pairs.clear();
        net.branches.clear();
        net.injected.clear();
    }

    Ending run() {
        // Fading states must not turn into denormal numbers, which are slow.
        struct FlushToZero { unsigned saved = _mm_getcsr(); FlushToZero() { _mm_setcsr(saved | 0x8040); } ~FlushToZero() { _mm_setcsr(saved); } } guard;
        const auto* stored = request.stored;
        size_t place = 0; // position in the list of stored steps
        const auto wanted = [&](int64_t step) {
            if (step < 0) { return step >= -2 && !request.before.empty(); }
            if (!stored) { return true; }
            if (place == stored->size() || (*stored)[place] != step) { return false; }
            ++place;
            return true;
        };
        bool recording = false;
        for (int64_t i = -static_cast<int64_t>(request.startup); i < steps; ++i) {
            // The solution of step i - 1 becomes complete during step i.
            if (recording) { observe_shared(); }
            for (const int k : changedLoudness) { loudness[k] = net.noise[k].amplitude; }
            changedLoudness.clear();
            const double time = static_cast<double>(i) * h;
            update_sources(time, i);
            update_noise(time);
            turn_rings(i);
            const bool next = wanted(i);
            const int limits = step_domains(i, recording, next);
            if (limits) {
                if (limits & NotFinite) { return Ending::NotFinite; }
                if ((limits & StepTooLarge) && static_cast<double>(i) / static_cast<double>(steps) > 0.01) { return Ending::StepTooLarge; } // start-up transients may be coarse
            }
            if (recording) { record(i - 1); if (overflow) { return Ending::NotFinite; } }
            solve_separators();
            if (!crossings.empty()) { if (!cross_gaps()) { return Ending::LeftSubgap; } crossings.clear(); }
            stir_groups();
            if (!settled.empty()) { put_to_rest(); }
            recording = next;
            if (recording && i >= 0) { for (const auto& [k, history] : request.sources) { history->push_back(sources[k].value); } }
        }
        for (size_t k = 0; k < groups.size(); ++k) {
            if (!awake[k]) { continue; }
            groups[k].finish(X.get(), groups[k]);
            if (recording && groups[k].watch >= 0) { observe(groups[k], static_cast<int>((steps - 1) & 3)); }
        }
        if (recording) { observe_shared(); record(steps - 1); }
        write_tape();
        return !overflow && is_finite() ? Ending::Complete : Ending::NotFinite;
    }

    int64_t gap_steps() const { return gapSteps; }
    double awake_share() const { return static_cast<double>(visits) / std::max(1.0, static_cast<double>(groups.size()) * static_cast<double>(request.steps + request.startup)); }
};

} // namespace
} // namespace JoSIM::domains
#endif // JOSIM_DOMAIN_ENGINE

Simulation::DomainRun Simulation::run_domains(Matrix& matrix) {
    statistics_.domains = 0;
    if (!options_.domains || options_.referenceMode || atyp_ != AnalysisType::Phase) { return DomainRun::NotUsed; }
    const auto declined = [&](std::string why) { statistics_.domainsDeclined = std::move(why); return DomainRun::NotUsed; };
#ifdef JOSIM_DOMAIN_ENGINE
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("fma")) { return declined("needs a CPU with AVX2 and FMA"); }
    // Voltages follow from differences of phases here, and their rounding errors grow with 1 / step^2.
    if (stepSize_ < 0.999e-15) { return declined("a time step below 1 fs"); }
    const auto& c = matrix.components;
    if (c.devices.size() != c.junctionIndices.size() + c.resistorIndices.size() + c.inductorIndices.size() + c.capacitorIndices.size() + c.vsIndices.size() + c.psIndices.size() + c.txIndices.size()) { return declined("controlled sources"); }
    if (matrix.relevantTraces.empty()) { return declined("records every unknown"); }
    bool quiet = true; // nothing can happen before the start
    for (const auto& source : matrix.sourcegen) {
        if (source.stochastic()) { return declined("random source"); }
        quiet = quiet && source.zero_before_start();
    }
    for (const auto k : c.junctionIndices) { quiet = quiet && std::get<JJ>(c.devices[k]).model_.phiOff() == 0; }
    domains::Request request;
    request.h = stepSize_;
    request.steps = static_cast<size_t>(simSize_);
    request.restTolerance = options_.restTolerance;
    if (startup_ && !quiet) { request.startup = static_cast<size_t>(startup_steps()); }
    if (!results.storedSteps.empty()) { request.stored = &results.storedSteps; }

    // Histories of lines are kept for the solver's sake; only what a trace asks for is of interest here.
    std::vector<char> traced(matrix.branchIndex, 0);
    const auto mark = [&](const RelevantTrace& t) { for (const auto& k : {t.index1, t.index2, t.variableIndex}) { if (k) { traced[*k] = 1; } } };
    for (const auto& t : matrix.relevantTraces) { mark(t); if (t.subtract) { mark(*t.subtract); } }
    if (options_.retainLineHistories && !c.txIndices.empty()) { return declined("records the histories of lines"); }
    std::vector<int64_t> columns;
    for (const auto k : retainedIndices_) { if (traced[k]) { columns.push_back(static_cast<int64_t>(k)); } }

    std::unique_ptr<domains::Engine> engine;
    try {
        auto [net, observed] = domains::reduce(matrix, stepSize_, request.startup == 0, columns);
        domains::Plan plan = domains::make_plan(net);
        statistics_.domains = plan.leaves.size();
        statistics_.domainGroups = plan.groups.size();
        statistics_.separators = static_cast<size_t>(plan.separators);
        for (const auto k : columns) { request.histories.push_back(&results.xVector[k].value()); }
        if (request.startup) { request.before.resize(columns.size()); }
        for (size_t k = 0; k < results.sourceCurrents.size(); ++k) { if (results.sourceCurrents[k]) { request.sources.push_back({k, &results.sourceCurrents[k].value()}); } }
        engine = std::make_unique<domains::Engine>(std::move(net), std::move(plan), observed, matrix.sourcegen, request);
    } catch (const domains::NotCovered& reason) {
        statistics_.domains = 0;
        return declined(reason.reason);
    }
    for (const auto k : retainedIndices_) { if (!traced[k]) { results.xVector[k].reset(); } }
    if (options_.releaseComponentsAfterPrepare) { matrix.components = Components{}; matrix.lm.clear(); matrix.nc.clear(); matrix.nm.clear(); }
    const auto ending = engine->run();
    statistics_.awakeShare = engine->awake_share();
    statistics_.gapSteps = engine->gap_steps();
    switch (ending) {
        case domains::Ending::StepTooLarge: return DomainRun::StepTooLarge;
        case domains::Ending::LeftSubgap: statistics_.domains = 0; statistics_.domainsDeclined = "too many junctions beyond their gap at once"; return DomainRun::Abandoned;
        case domains::Ending::NotFinite: statistics_.domains = 0; statistics_.domainsDeclined = "the solution is not finite"; return DomainRun::Abandoned;
        default: break;
    }
    for (size_t k = 0; k < request.before.size(); ++k) { if (const auto it = results.phaseBefore.find(columns[k]); it != results.phaseBefore.end()) { it->second = request.before[k]; } }
    results.timeAxis.clear();
    if (request.stored) { for (const auto k : results.storedSteps) { results.timeAxis.push_back(static_cast<double>(k) * stepSize_); } }
    else { for (int64_t i = 0; i < simSize_; ++i) { results.timeAxis.push_back(static_cast<double>(i) * stepSize_); } }
    statistics_.solverUnknowns = statistics_.separators;
    statistics_.originalUnknowns = static_cast<size_t>(matrix.branchIndex);
    statistics_.domainsDeclined.clear();
    return DomainRun::Complete;
#else
    return declined("not available on this platform");
#endif
}
