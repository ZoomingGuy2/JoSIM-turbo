// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

#include "DomainNetwork.hpp"

#include "JoSIM/Constants.hpp"
#include "JoSIM/Noise.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <deque>
#include <map>
#include <numeric>
#include <unordered_map>
#include <unordered_set>

namespace JoSIM::domains {

using std::fabs; // for every kind of `real`

// Gauss-Jordan elimination that always takes the largest remaining diagonal entry.
bool invert(int n, std::vector<real>& a) {
    std::vector<char> used(n, 0);
    for (int k = 0; k < n; ++k) {
        int p = -1;
        real best = 0, widest = 0;
        for (int i = 0; i < n; ++i) { if (!used[i] && fabs(a[i * n + i]) > best) { best = fabs(a[i * n + i]); p = i; } }
        if (p < 0) { return false; }
        for (int i = 0; i < n; ++i) { if (!used[i]) { widest = std::max(widest, fabs(a[p * n + i])); } }
        if (!(best >= real(1e-13L) * widest)) { return false; }
        used[p] = 1;
        const real d = 1 / a[p * n + p];
        a[p * n + p] = 1;
        for (int c = 0; c < n; ++c) { a[p * n + c] *= d; }
        for (int r = 0; r < n; ++r) {
            const real f = a[r * n + p];
            if (r == p || f == 0) { continue; }
            a[r * n + p] = 0;
            for (int c = 0; c < n; ++c) { a[r * n + c] -= f * a[p * n + c]; }
        }
    }
    return true;
}

namespace {

void add(Terms& to, int signal, real factor) {
    for (auto& t : to) { if (t.signal == signal) { t.factor += factor; return; } }
    to.push_back({signal, factor});
}
void add(Terms& to, const Terms& from, real factor) { for (const auto& t : from) { add(to, t.signal, t.factor * factor); } }
void add(Observation& to, int vertex, real factor) { if (vertex >= 0) { to.vertices[vertex] += factor; } }
void clean(Terms& t) { t.erase(std::remove_if(t.begin(), t.end(), [](const Term& x) { return x.factor == 0; }), t.end()); }

class Reduction {
    const Matrix& matrix;
    const Components& c;
    const double h;
    const bool fromRest;
    const std::vector<int64_t>& columns;
    const int nodes, ground;
    const real sigma = Constants::SIGMA, phasePerVolt; // phasePerVolt: what a volt adds to a phase in one BDF2 step
    Network net;

    // ---- nodes tied together: phase(node) = phase(root) + offset, with the offset in terms of sources
    struct Tie { int other, source, sign; size_t device; }; // source -1: no difference at all
    std::vector<std::vector<Tie>> ties;
    std::vector<int> root, above, behind;                   // above: next node towards the root; behind: per device, the node it leads to
    std::vector<Terms> offset;
    std::vector<char> tied;                                 // devices without an impedance

    // ---- devices with a memory or a nonlinearity
    struct Place { int branch = -1, sign = 1; real g = 0, Y = 0, c1 = 0, c2 = 0; Terms sources; }; // which branch a device became part of, and its share
    struct Merged { real resistor = 0, capacitor = 0, c1 = 0, c2 = 0; };                           // shunts inside a junction branch
    std::vector<Place> place, farPlace;                     // farPlace: second ports of lines
    std::vector<int> farIndex, noiseOf;
    std::vector<Merged> merged;
    std::vector<Terms> branchNoise;                         // per branch: the noise added to its J
    std::unordered_map<uint64_t, int> junctionAt, capacitorAt, resistorAt, portAt;
    std::vector<int> attached;                              // number of branch ends per node
    std::vector<Terms> injected;

    // ---- inductors, after merging series chains
    struct Coil { int p, n; bool known = false, folded = false; Terms current{}, flux{}; real L = 0; int branch = -1, sign = 1; };
    std::vector<Coil> coils;
    std::vector<int> coilOf, coilSign;
    std::vector<std::vector<std::pair<int, real>>> coupled;
    struct Group { std::vector<int> coils, hubs; std::vector<real> gamma, toHub; }; // gamma: inverse inductance; hubs: coils whose current is an unknown
    std::vector<Group> groups;
    std::vector<int> groupOf, hubVertex, vertexOf;
    std::vector<char> isHub;
    struct Way { size_t device; int to, sign; };
    std::vector<std::vector<Way>> ways;                     // per node, the inductors that lead to others; collected when first needed

    std::map<std::pair<int, int>, int> signalIndex;

    int node(int_o index) const { return index ? static_cast<int>(*index) : ground; }
    static uint64_t between(int a, int b) { return (static_cast<uint64_t>(static_cast<uint32_t>(std::min(a, b))) << 32) | static_cast<uint32_t>(std::max(a, b)); }
    int signal(int source, SignalKind kind) {
        const auto [it, fresh] = signalIndex.try_emplace({source, static_cast<int>(kind)}, static_cast<int>(net.signals.size()));
        if (fresh) { net.signals.push_back({source, kind}); }
        return it->second;
    }
    Terms difference(int p, int n) const { Terms t = offset[p]; add(t, offset[n], -1); clean(t); return t; }
    Terms asSignals(const Terms& t, SignalKind kind, real factor) { Terms r; for (const auto& x : t) { add(r, signal(x.signal, kind), x.factor * factor); } return r; }
    void inject(int p, int n, const Terms& t, real factor) {
        if (p != ground) { add(injected[p], t, factor); }
        if (n != ground) { add(injected[n], t, -factor); }
    }

    void join_nodes() {
        ties.resize(nodes + 1);
        size_t sources = 0;
        const auto source = [&](const IndexInfo& i, int index, size_t device, SourceType type) {
            const int p = node(i.posIndex_), n = node(i.negIndex_);
            net.sourceType[index] = type;
            if (p == n) { throw NotCovered{"shorted source"}; }
            ties[p].push_back({n, index, 1, device});
            ties[n].push_back({p, index, -1, device});
            ++sources;
        };
        for (const auto k : c.vsIndices) { const auto& d = std::get<VoltageSource>(c.devices[k]); source(d.indexInfo, d.sourceIndex_, k, SourceType::Voltage); }
        for (const auto k : c.psIndices) { const auto& d = std::get<PhaseSource>(c.devices[k]); source(d.indexInfo, d.sourceIndex_, k, SourceType::Phase); }
        const auto tie = [&](const IndexInfo& i, size_t device) {
            const int p = node(i.posIndex_), n = node(i.negIndex_);
            if (p == n) { return; }
            tied[device] = 1;
            ties[p].push_back({n, -1, 1, device});
            ties[n].push_back({p, -1, -1, device});
        };
        for (const auto k : c.resistorIndices) { const auto& d = std::get<Resistor>(c.devices[k]); if (d.netlistInfo.value_ == 0) { tie(d.indexInfo, k); } }
        for (const auto k : c.inductorIndices) { const auto& d = std::get<Inductor>(c.devices[k]); if (d.netlistInfo.value_ == 0 && d.mutualInductances_.empty()) { tie(d.indexInfo, k); } }

        root.resize(nodes + 1);
        std::iota(root.begin(), root.end(), 0);
        offset.resize(nodes + 1);
        above.assign(nodes + 1, -1);
        std::vector<char> seen(nodes + 1, 0);
        size_t used = 0;
        const auto spread = [&](int from) {
            std::vector<int> queue{from};
            seen[from] = 1;
            for (size_t k = 0; k < queue.size(); ++k) {
                const int a = queue[k];
                for (const auto& t : ties[a]) {
                    if (seen[t.other]) { continue; }
                    seen[t.other] = 1;
                    root[t.other] = from;
                    offset[t.other] = offset[a];
                    if (t.source >= 0) { add(offset[t.other], t.source, -t.sign); ++used; }
                    behind[t.device] = t.other;
                    above[t.other] = a;
                    queue.push_back(t.other);
                }
            }
        };
        spread(ground);
        for (int k = 0; k < nodes; ++k) { if (!seen[k] && !ties[k].empty()) { spread(k); } }
        if (used != sources) { throw NotCovered{"loop of voltage sources"}; }
    }

    int add_branch(Branch b) {
        ++attached[b.positive];
        ++attached[b.negative];
        net.branches.push_back(std::move(b));
        return static_cast<int>(net.branches.size()) - 1;
    }
    Merged& shunts(int branch) { if (merged.size() <= static_cast<size_t>(branch)) { merged.resize(branch + 1); } return merged[branch]; }
    int orientation(int branch, int p) const { return net.branches[branch].positive == p ? 1 : -1; }

    // A device draws its numbers even if they have no effect, because all devices share one sequence.
    void add_noise(size_t device, const Function& f, double amplitude, int branch, double sign) {
        const auto line = f.noise_line();
        if (!line) { throw NotCovered{"unusual noise source"}; }
        const NoiseClock clock{line->delay, line->begin, line->end, line->interval, line->scale};
        if (net.noise.empty()) { net.clock = clock; }
        else if (!(clock == net.clock)) { throw NotCovered{"noise sources with different clocks"}; }
        noiseOf[device] = static_cast<int>(net.noise.size());
        net.noise.push_back({line->from, line->to, amplitude, amplitude != 0 ? branch : -1, -sign});
        if (branch < 0 || amplitude == 0) { return; }
        net.branches[branch].noisy = true;
        if (branchNoise.size() <= static_cast<size_t>(branch)) { branchNoise.resize(branch + 1); }
        branchNoise[branch].push_back({noiseOf[device], -sign});
    }

    void add_junctions() {
        for (const auto k : c.junctionIndices) {
            const auto& d = std::get<JJ>(c.devices[k]);
            const auto& model = d.model_;
            if (d.icNoise || d.gateIndex_ || model.tDep() || model.cpr_view().size() != 1) { throw NotCovered{"general junction model"}; }
            const int op = node(d.indexInfo.posIndex_), on = node(d.indexInfo.negIndex_);
            const bool fixed = root[op] == root[on]; // sources alone set its voltage; it still has a past
            Branch b;
            b.kind = BranchKind::Junction;
            b.positive = fixed ? ground : root[op];
            b.negative = fixed ? ground : root[on];
            const double C = model.c();
            b.Y = static_cast<real>((1 / model.r0()) + ((3.0 * C) / (2.0 * h))) / phasePerVolt;
            b.c1 = (real(2) * C / h) / phasePerVolt;
            b.c2 = (real(C) / (real(2) * h)) / phasePerVolt;
            b.critical = model.ic() * model.cpr_view().front();
            b.offset = model.phiOff();
            if (model.rtype() == 1) {
                if (!(d.lowerB_ > 0)) { throw NotCovered{"junction without a subgap region"}; }
                b.subgap = static_cast<double>(d.lowerB_ * phasePerVolt);
                b.normal = static_cast<double>(d.upperB_ * phasePerVolt);
                b.beyond[0] = {static_cast<double>((d.gLarge_ - 1 / model.r0()) / phasePerVolt), d.lowerB_ * (1 / model.r0() - d.gLarge_), 0};
                b.beyond[1] = {static_cast<double>((1 / model.rn() - 1 / model.r0()) / phasePerVolt), 0, 0};
                if (d.thermalNoise) {
                    b.beyond[0].amplitude = Noise::determine_spectral_amplitude(d.gLarge_ == 0 ? std::numeric_limits<double>::infinity() : 1.0 / d.gLarge_, *d.temp_);
                    b.beyond[1].amplitude = Noise::determine_spectral_amplitude(model.rn(), *d.temp_);
                }
            }
            const Terms t = difference(op, on);
            if (!t.empty()) { b.phaseOffset = asSignals(t, SignalKind::Phase, 1); inject(b.positive, b.negative, b.phaseOffset, -b.Y); }
            const int p = b.positive, n = b.negative, id = add_branch(std::move(b));
            place[k].branch = id;
            if (t.empty() && !fixed) { junctionAt.try_emplace(between(p, n), id); }
            if (d.thermalNoise) {
                add_noise(k, *d.thermalNoise, Noise::determine_spectral_amplitude(model.r0(), *d.temp_), fixed ? -1 : id, 1);
                net.branches[id].noise = noiseOf[k];
            }
        }
    }

    void add_lines() {
        for (const auto k : c.txIndices) {
            const auto& d = std::get<TransmissionLine>(c.devices[k]);
            if (d.fractionalDelay_ || d.timestepDelay_ < 1) { throw NotCovered{"line delay between steps"}; }
            const real Y = 1 / ((real(2) * h / 3) * (d.netlistInfo.value_ / sigma));
            const int line = static_cast<int>(net.lineDelay.size());
            net.lineDelay.push_back(d.timestepDelay_);
            for (const int side : {0, 1}) {
                const int op = node(side ? d.posIndex2_ : d.indexInfo.posIndex_), on = node(side ? d.negIndex2_ : d.indexInfo.negIndex_);
                const bool fixed = root[op] == root[on];
                Branch b;
                b.kind = BranchKind::Line;
                b.positive = fixed ? ground : root[op];
                b.negative = fixed ? ground : root[on];
                b.Y = b.lineY = Y;
                b.port = 2 * line + side;
                const Terms t = difference(op, on);
                if (!t.empty()) { b.phaseOffset = asSignals(t, SignalKind::Phase, 1); inject(b.positive, b.negative, b.phaseOffset, -Y); }
                const int p = b.positive, n = b.negative, id = add_branch(std::move(b));
                if (side == 0) { place[k].branch = id; }
                else { farIndex[k] = static_cast<int>(farPlace.size()); farPlace.emplace_back(); farPlace.back().branch = id; }
                if (t.empty() && !fixed) { portAt.try_emplace(between(p, n), id); }
            }
        }
    }

    void add_capacitors() {
        // The front end joins parallel capacitors unless one of them is recorded. Add up the ones it left alone in just the
        // same way, or else recording one would change the last digit of everything.
        struct Joined { size_t first; double sum; };
        std::unordered_map<uint64_t, Joined> joined;
        const auto alike = [&](const Capacitor& d) { return between(node(d.indexInfo.posIndex_), node(d.indexInfo.negIndex_)); };
        const auto usual = [](const Capacitor& d) { return d.netlistInfo.value_ > 0 && std::isfinite(d.netlistInfo.value_); };
        for (const auto k : c.capacitorIndices) { if (const auto& d = std::get<Capacitor>(c.devices[k]); usual(d)) { joined.try_emplace(alike(d), Joined{static_cast<size_t>(k), 0.0}).first->second.sum += d.netlistInfo.value_; } }
        for (const auto k : c.capacitorIndices) {
            const auto& d = std::get<Capacitor>(c.devices[k]);
            if (d.initialVoltage_) { throw NotCovered{"initial voltage of a capacitor"}; }
            const int op = node(d.indexInfo.posIndex_), on = node(d.indexInfo.negIndex_), p = root[op], n = root[on];
            const Joined all = usual(d) ? joined.at(alike(d)) : Joined{static_cast<size_t>(k), d.netlistInfo.value_};
            const auto share = [&](real C) { return Merged{0, (3 * C / (real(2) * h)) / phasePerVolt, (2 * C / h) / phasePerVolt, (C / (real(2) * h)) / phasePerVolt}; };
            const Merged own = share(d.netlistInfo.value_), sum = all.first == static_cast<size_t>(k) ? share(all.sum) : Merged{};
            Place& w = place[k];
            w.Y = own.capacitor; w.c1 = own.c1; w.c2 = own.c2;
            const Terms t = difference(op, on);
            if (!t.empty()) { w.sources = asSignals(t, SignalKind::Rate, d.netlistInfo.value_); }
            if (p == n) { continue; }
            if (!t.empty() && sum.capacitor != 0) { inject(p, n, asSignals(t, SignalKind::Rate, all.sum), -1); }
            if (const auto it = junctionAt.find(between(p, n)); it != junctionAt.end()) {
                w.branch = it->second;
                auto& s = shunts(w.branch);
                s.capacitor += sum.capacitor; s.c1 += sum.c1; s.c2 += sum.c2;
            } else if (const auto at = capacitorAt.find(between(p, n)); at != capacitorAt.end()) { w.branch = at->second; }
            else {
                Branch b;
                b.kind = BranchKind::Capacitor; b.positive = p; b.negative = n;
                w.branch = add_branch(std::move(b));
                capacitorAt.emplace(between(p, n), w.branch);
            }
            auto& b = net.branches[w.branch];
            b.Y += sum.capacitor; b.c1 += sum.c1; b.c2 += sum.c2;
            w.sign = orientation(w.branch, p);
        }
    }

    void add_resistors() {
        for (const auto k : c.resistorIndices) {
            const auto& d = std::get<Resistor>(c.devices[k]);
            const double loud = d.thermalNoise ? d.thermalNoise->ampValues()[0] : 0;
            if (tied[k]) { if (d.thermalNoise) { add_noise(k, *d.thermalNoise, loud, -1, 1); } continue; }
            const int op = node(d.indexInfo.posIndex_), on = node(d.indexInfo.negIndex_), p = root[op], n = root[on];
            Place& w = place[k];
            w.g = real(1) / d.netlistInfo.value_;
            const Terms t = difference(op, on);
            if (!t.empty()) { w.sources = asSignals(t, SignalKind::Value, w.g); }
            if (p != n) {
                bool own = false; // in a branch of its own the source current can be part of the branch
                const auto key = between(p, n);
                if (const auto j = junctionAt.find(key); j != junctionAt.end()) { w.branch = j->second; shunts(w.branch).resistor += w.g / phasePerVolt; }
                else if (const auto q = capacitorAt.find(key); loud == 0 && q != capacitorAt.end()) { w.branch = q->second; } // capacitor branches have no room for noise
                else if (const auto l = portAt.find(key); fromRest && l != portAt.end()) { w.branch = l->second; }              // while settling, lines rest and resistors do not
                else {
                    own = true;
                    if (const auto r = resistorAt.find(key); r != resistorAt.end()) { w.branch = r->second; }
                    else {
                        Branch b;
                        b.positive = p; b.negative = n;
                        w.branch = add_branch(std::move(b));
                        resistorAt.emplace(key, w.branch);
                    }
                }
                net.branches[w.branch].Y += w.g / phasePerVolt;
                w.sign = orientation(w.branch, p);
                if (!t.empty()) { if (own) { add(net.branches[w.branch].current, w.sources, -w.sign); } else { inject(p, n, w.sources, -1); } }
            }
            if (d.thermalNoise) { add_noise(k, *d.thermalNoise, loud, w.branch, w.sign); }
        }
    }

    void add_sources() {
        for (const auto& s : c.currentsources) {
            net.sourceType[s.sourceIndex_] = SourceType::Current;
            const int p = root[node(s.indexInfo.posIndex_)], n = root[node(s.indexInfo.negIndex_)], value = signal(s.sourceIndex_, SignalKind::Value);
            if (p != n) { inject(p, n, Terms{{value, 1}}, -1); }
        }
    }

    // ---- inductors
    void collect_coils() {
        for (const auto k : c.inductorIndices) {
            const auto& d = std::get<Inductor>(c.devices[k]);
            if (d.alpha_ != 0) { throw NotCovered{"nonlinear inductor"}; }
            if (tied[k]) { continue; }
            const int op = node(d.indexInfo.posIndex_), on = node(d.indexInfo.negIndex_);
            Coil b{root[op], root[on]};
            const Terms t = difference(op, on);
            if (!t.empty()) { b.flux = asSignals(t, SignalKind::Phase, 1); }
            b.L = static_cast<real>(d.netlistInfo.value_) / sigma;
            coilOf[k] = static_cast<int>(coils.size());
            coils.push_back(std::move(b));
        }
    }

    // A node whose only unknown current is that of one inductor determines it. Then join inductors in series.
    void reduce_coils() {
        std::vector<std::vector<int>> at(nodes + 1);
        for (size_t b = 0; b < coils.size(); ++b) { if (coils[b].p != coils[b].n) { at[coils[b].p].push_back(b); at[coils[b].n].push_back(b); } }
        std::vector<int> open(nodes + 1, 0);
        for (int k = 0; k <= nodes; ++k) { open[k] = static_cast<int>(at[k].size()); }
        std::deque<int> queue;
        for (int k = 0; k < nodes; ++k) { if (attached[k] == 0 && open[k] == 1) { queue.push_back(k); } }
        while (!queue.empty()) {
            const int k = queue.front();
            queue.pop_front();
            if (open[k] != 1) { continue; }
            auto& b = coils[*std::find_if(at[k].begin(), at[k].end(), [&](int x) { return !coils[x].known; })];
            b.known = true;
            add(b.current, injected[k], b.p == k ? 1 : -1);
            open[k] = 0;
            const int other = b.p == k ? b.n : b.p;
            --open[other];
            if (other != ground) {
                add(injected[other], b.current, other == b.n ? 1 : -1);
                if (attached[other] == 0 && open[other] == 1) { queue.push_back(other); }
            }
            injected[k].clear();
        }

        std::vector<char> pass(nodes + 1, 0), used(coils.size(), 0);
        for (int k = 0; k < nodes; ++k) { pass[k] = attached[k] == 0 && open[k] == 2 && injected[k].empty(); }
        std::vector<int> index(coils.size(), -1), sign(coils.size(), 1);
        std::vector<Coil> joined;
        const auto next = [&](int k, int b) { for (const int x : at[k]) { if (!coils[x].known && x != b) { return x; } } return -1; };
        for (size_t b = 0; b < coils.size(); ++b) {
            if (used[b]) { continue; }
            used[b] = 1;
            if (coils[b].known || coils[b].p == coils[b].n) { index[b] = static_cast<int>(joined.size()); joined.push_back(coils[b]); continue; }
            std::deque<std::pair<int, int>> chain{{static_cast<int>(b), 1}};
            int first = coils[b].p, last = coils[b].n;
            bool loop = false;
            while (pass[first]) {
                const int x = next(first, chain.front().first);
                if (x < 0) { break; }
                if (used[x]) { loop = true; break; }
                used[x] = 1;
                const int s = coils[x].n == first ? 1 : -1;
                chain.push_front({x, s});
                first = s > 0 ? coils[x].p : coils[x].n;
            }
            while (!loop && pass[last]) {
                const int x = next(last, chain.back().first);
                if (x < 0) { break; }
                if (used[x]) { loop = true; break; }
                used[x] = 1;
                const int s = coils[x].p == last ? 1 : -1;
                chain.push_back({x, s});
                last = s > 0 ? coils[x].n : coils[x].p;
            }
            Coil sum{first, last};
            if (loop || first == last) { sum.p = sum.n = ground; }
            for (const auto& [x, s] : chain) { sum.L += coils[x].L; add(sum.flux, coils[x].flux, s); index[x] = static_cast<int>(joined.size()); sign[x] = s; }
            joined.push_back(std::move(sum));
        }
        for (const auto k : c.inductorIndices) { if (!tied[k]) { const int old = coilOf[k]; coilOf[k] = index[old]; coilSign[k] = sign[old]; } }
        coils.swap(joined);
    }

    void couple_coils() {
        struct Entry { int a, b; real L; };
        std::vector<Entry> entries;
        for (const auto k : c.inductorIndices) {
            if (tied[k]) { continue; }
            for (const auto& mutual : std::get<Inductor>(c.devices[k]).mutualInductances_) {
                const int a = coilOf[k], b = coilOf[mutual.first];
                const real L = static_cast<real>(mutual.second) / sigma * coilSign[k] * coilSign[mutual.first];
                if (a == b) { coils[a].L += L; } else { entries.push_back({a, b, L}); }
            }
        }
        std::sort(entries.begin(), entries.end(), [](const Entry& x, const Entry& y) { return std::pair(x.a, x.b) < std::pair(y.a, y.b); });
        coupled.resize(coils.size());
        for (const auto& e : entries) { auto& v = coupled[e.a]; if (!v.empty() && v.back().first == e.b) { v.back().second += e.L; } else { v.push_back({e.b, e.L}); } }
        for (size_t b = 0; b < coils.size(); ++b) {
            if (coils[b].known) { continue; }
            for (const auto& [other, L] : coupled[b]) { if (coils[other].known) { add(coils[b].flux, coils[other].current, -L); } }
        }
    }

    // An inductor between a branch and the rest of the circuit, with nothing else on the node in between,
    // belongs to the branch: current = Y * phase - J and phase + L * current = outer phase.
    void fold_coils() {
        std::vector<std::vector<int>> at(nodes + 1);
        for (size_t b = 0; b < coils.size(); ++b) { if (!coils[b].known && coils[b].p != coils[b].n) { at[coils[b].p].push_back(b); at[coils[b].n].push_back(b); } }
        std::vector<int> count(nodes + 1, 0);
        for (int k = 0; k <= nodes; ++k) { count[k] = static_cast<int>(at[k].size()); }
        for (size_t e = 0; e < net.branches.size(); ++e) {
            auto& x = net.branches[e];
            if (!x.phaseOffset.empty() || (x.positive == ground && x.negative == ground)) { continue; }
            real L = 0;
            for (const bool side : {false, true}) {
                for (;;) {
                    int& end = side ? x.negative : x.positive;
                    const int t = end, other = side ? x.positive : x.negative;
                    if (t == ground || attached[t] != 1 || count[t] != 1 || !injected[t].empty()) { break; }
                    const int b = *std::find_if(at[t].begin(), at[t].end(), [&](int q) { return !coils[q].folded; });
                    auto& coil = coils[b];
                    const int far = coil.p == t ? coil.n : coil.p;
                    if (!coupled[b].empty() || !coil.flux.empty() || far == other || far == t) { break; }
                    coil.folded = true;
                    coil.branch = static_cast<int>(e);
                    coil.sign = (side ? coil.p : coil.n) == t ? 1 : -1;
                    --count[t]; --count[far];
                    attached[t] = 0; ++attached[far];
                    L += coil.L;
                    end = far;
                }
            }
            if (L != 0) { x.a = 1 / (1 + L * x.Y); x.b = L * x.a; }
        }
        // What is left has 1 / L in the matrix, which would drown everything else.
        for (const auto& b : coils) { if (!b.known && !b.folded && b.p != b.n && fabs(b.L) < real(1e-3L)) { throw NotCovered{"inductance too small"}; } }
    }

    // Coupled inductors are inverted together. An inductor coupled to very many others would make that group
    // large, so its current stays an unknown ("hub").
    void group_coils() {
        const auto gone = [&](int b) { return coils[b].known || coils[b].folded; };
        const auto degree = [&](int b) { return std::count_if(coupled[b].begin(), coupled[b].end(), [&](const auto& x) { return !coils[x.first].known; }); };
        isHub.assign(coils.size(), 0);
        for (size_t b = 0; b < coils.size(); ++b) { if (!gone(b) && degree(b) > 10) { isHub[b] = 1; } }
        std::vector<int> todo;
        for (size_t b = 0; b < coils.size(); ++b) { if (!gone(b) && !isHub[b]) { todo.push_back(b); } }
        groupOf.assign(coils.size(), -1);
        std::vector<char> seen(coils.size(), 0);
        for (size_t t = 0; t < todo.size(); ++t) {
            if (seen[todo[t]] || isHub[todo[t]]) { continue; }
            std::vector<int> g{todo[t]};
            seen[todo[t]] = 1;
            for (size_t k = 0; k < g.size(); ++k) { for (const auto& [other, L] : coupled[g[k]]) { if (!coils[other].known && !isHub[other] && !seen[other]) { seen[other] = 1; g.push_back(other); } } }
            if (g.size() > 40) {
                const int widest = *std::max_element(g.begin(), g.end(), [&](int a, int b) { return degree(a) < degree(b); });
                isHub[widest] = 1;
                for (const int b : g) { seen[b] = 0; if (b != widest) { todo.push_back(b); } }
                continue;
            }
            std::sort(g.begin(), g.end());
            for (const int b : g) { groupOf[b] = static_cast<int>(groups.size()); }
            groups.push_back({std::move(g), {}, {}, {}});
        }
    }

    // ---- unknowns and matrix
    int vertex(int k) {
        if (k == ground) { return -1; }
        if (vertexOf[k] < 0) { vertexOf[k] = net.vertices++; net.isCurrent.push_back(0); }
        return vertexOf[k];
    }

    void number_vertices() {
        vertexOf.assign(nodes + 1, -1);
        for (auto& b : net.branches) { b.positive = vertex(b.positive); b.negative = vertex(b.negative); }
        std::unordered_map<uint64_t, int> shared;
        for (size_t k = 0; k < net.branches.size(); ++k) {
            auto& b = net.branches[k];
            const bool alone = !b.phaseOffset.empty() || (b.positive < 0 && b.negative < 0), shifted = b.offset != 0;
            const uint64_t key = between(b.positive + 1, b.negative + 1);
            int at = -1;
            if (!alone) { if (const auto it = shared.find(key); it != shared.end()) { at = it->second; } }
            if (at >= 0 && b.kind == BranchKind::Junction) { // a pair has room for two plain junctions and one with a phase offset
                const auto same = std::count_if(net.pairs[at].branches.begin(), net.pairs[at].branches.end(), [&](int q) {
                    return net.branches[q].kind == BranchKind::Junction && (net.branches[q].offset != 0) == shifted; });
                if (same >= (shifted ? 1 : 2)) { at = -1; shared.erase(key); }
            }
            if (at < 0) {
                at = static_cast<int>(net.pairs.size());
                net.pairs.push_back({b.positive, b.negative, {}});
                if (!alone) { shared.emplace(key, at); }
            }
            b.pair = at;
            net.pairs[at].branches.push_back(static_cast<int>(k));
            if (net.pairs[at].positive != b.positive) { b.a = -b.a; }
        }
        for (size_t b = 0; b < coils.size(); ++b) { if (!coils[b].known && !coils[b].folded && coils[b].p != coils[b].n) { vertex(coils[b].p); vertex(coils[b].n); } }
        hubVertex.assign(coils.size(), -1);
        for (size_t b = 0; b < coils.size(); ++b) { if (isHub[b]) { hubVertex[b] = net.vertices++; net.isCurrent.push_back(1); } }
        net.injected.resize(net.vertices);
        for (int k = 0; k < nodes; ++k) {
            clean(injected[k]);
            if (injected[k].empty()) { continue; }
            if (vertexOf[k] < 0) { throw NotCovered{"source into a floating node"}; }
            add(net.injected[vertexOf[k]], injected[k], 1);
        }
    }

    void stamp_pairs() {
        for (size_t k = 0; k < net.pairs.size(); ++k) {
            const auto& pair = net.pairs[k];
            Stamp s;
            s.pair = static_cast<int>(k);
            real Y = 0;
            for (const int q : pair.branches) { Y += fabs(net.branches[q].a) * net.branches[q].Y; }
            for (const int v : {pair.positive, pair.negative}) { if (v >= 0) { s.vertices.push_back(v); } }
            const size_t n = s.vertices.size();
            s.matrix.assign(n * n, -Y);
            for (size_t i = 0; i < n; ++i) { s.matrix[i * n + i] = Y; }
            net.stamps.push_back(std::move(s));
        }
    }

    void stamp_coils() {
        for (auto& group : groups) {
            const int n = static_cast<int>(group.coils.size());
            std::map<int, int> hubAt;
            struct ToHub { int coil, hub; real L; };
            std::vector<ToHub> toHub;
            group.gamma.assign(n * n, 0);
            for (int i = 0; i < n; ++i) {
                const int b = group.coils[i];
                group.gamma[i * n + i] = coils[b].L;
                for (const auto& [other, L] : coupled[b]) {
                    if (coils[other].known) { continue; }
                    if (isHub[other]) {
                        const auto [it, fresh] = hubAt.try_emplace(other, static_cast<int>(group.hubs.size()));
                        if (fresh) { group.hubs.push_back(other); }
                        toHub.push_back({i, it->second, L});
                    } else { group.gamma[i * n + (std::lower_bound(group.coils.begin(), group.coils.end(), other) - group.coils.begin())] += L; }
                }
            }
            if (!invert(n, group.gamma)) { throw NotCovered{"singular group of inductors"}; }
            const int hubs = static_cast<int>(group.hubs.size());
            group.toHub.assign(n * hubs, 0);
            for (const auto& x : toHub) { group.toHub[x.coil * hubs + x.hub] += x.L; }

            // The currents are gamma * (A' phase - toHub * hub current - flux); the matrix is C gamma C' with C = [A; -toHub'].
            Stamp s;
            std::map<int, int> local;
            const auto row = [&](int k) {
                if (k == ground) { return -1; }
                const auto [it, fresh] = local.try_emplace(vertexOf[k], static_cast<int>(s.vertices.size()));
                if (fresh) { s.vertices.push_back(vertexOf[k]); }
                return it->second;
            };
            std::vector<std::pair<int, int>> ends(n, {-1, -1});
            for (int i = 0; i < n; ++i) { const auto& b = coils[group.coils[i]]; if (b.p != b.n) { const int p = row(b.p); ends[i] = {p, row(b.n)}; } }
            const int potentials = static_cast<int>(s.vertices.size());
            for (const int b : group.hubs) { s.vertices.push_back(hubVertex[b]); }
            const int m = static_cast<int>(s.vertices.size());
            std::vector<real> C(m * n, 0), CG(m * n, 0);
            for (int i = 0; i < n; ++i) {
                if (ends[i].first >= 0) { C[ends[i].first * n + i] += 1; }
                if (ends[i].second >= 0) { C[ends[i].second * n + i] -= 1; }
                for (int j = 0; j < hubs; ++j) { C[(potentials + j) * n + i] -= group.toHub[i * hubs + j]; }
            }
            for (int r = 0; r < m; ++r) { for (int i = 0; i < n; ++i) { if (C[r * n + i] != 0) { for (int j = 0; j < n; ++j) { CG[r * n + j] += C[r * n + i] * group.gamma[i * n + j]; } } } }
            s.matrix.assign(m * m, 0);
            for (int r = 0; r < m; ++r) { for (int q = 0; q < m; ++q) { for (int j = 0; j < n; ++j) { s.matrix[r * m + q] += CG[r * n + j] * C[q * n + j]; } } }
            for (int r = 0; r < m; ++r) { for (int j = 0; j < n; ++j) { if (CG[r * n + j] != 0) { add(net.injected[s.vertices[r]], coils[group.coils[j]].flux, -CG[r * n + j]); } } }
            if (m) { net.stamps.push_back(std::move(s)); }
        }
        for (size_t b = 0; b < coils.size(); ++b) {
            if (!isHub[b]) { continue; }
            Stamp s;
            const bool open = coils[b].p != coils[b].n;
            const int p = open ? coils[b].p : ground, n = open ? coils[b].n : ground;
            std::vector<real> sign;
            if (p != ground) { s.vertices.push_back(vertexOf[p]); sign.push_back(1); }
            if (n != ground) { s.vertices.push_back(vertexOf[n]); sign.push_back(-1); }
            s.vertices.push_back(hubVertex[b]);
            const size_t m = s.vertices.size();
            s.matrix.assign(m * m, 0);
            for (size_t k = 0; k + 1 < m; ++k) { s.matrix[k * m + m - 1] = s.matrix[(m - 1) * m + k] = sign[k]; }
            s.matrix[m * m - 1] = -coils[b].L;
            add(net.injected[hubVertex[b]], coils[b].flux, -1);
            net.stamps.push_back(std::move(s));
            for (const auto& [other, L] : coupled[b]) { if (isHub[other] && other > static_cast<int>(b)) { net.stamps.push_back({{hubVertex[b], hubVertex[other]}, {0, -L, -L, 0}, -1}); } }
        }
    }

    // ---- recorded values
    void coil_current(Observation& o, int b, real factor) {
        const auto& coil = coils[b];
        if (coil.known) { add(o.sources, coil.current, factor); }
        else if (coil.folded) {
            BranchWeights w;
            w.J = -static_cast<double>(factor * coil.sign);
            w.phase = -w.J * static_cast<double>(net.branches[coil.branch].Y);
            o.inside.push_back({coil.branch, w});
        } else if (isHub[b]) { add(o, hubVertex[b], factor); }
        else {
            const auto& group = groups[groupOf[b]];
            const size_t n = group.coils.size(), hubs = group.hubs.size(), r = std::lower_bound(group.coils.begin(), group.coils.end(), b) - group.coils.begin();
            for (size_t j = 0; j < n; ++j) {
                const real g = group.gamma[r * n + j] * factor;
                const auto& other = coils[group.coils[j]];
                if (other.p != other.n) { add(o, vertexOf[other.p], g); add(o, vertexOf[other.n], -g); }
                add(o.sources, other.flux, g);
                for (size_t t = 0; t < hubs; ++t) { if (group.toHub[j * hubs + t] != 0) { add(o, hubVertex[group.hubs[t]], -g * group.toHub[j * hubs + t]); } }
            }
        }
    }
    // What the phase loses from the positive to the negative end of an inductor.
    void phase_drop(Observation& o, size_t k, real factor) {
        const auto& d = std::get<Inductor>(c.devices[k]);
        real L = static_cast<real>(d.netlistInfo.value_) / sigma;
        const auto& coil = coils[coilOf[k]];
        if (coil.folded) { // its share of the difference between the outer phase and that of the branch, which loses fewer digits than L * current
            for (const auto& [other, M] : d.mutualInductances_) { L += static_cast<real>(M) / sigma * coilSign[k] * coilSign[other]; } // can only be in the same chain
            const auto& b = net.branches[coil.branch];
            const real share = factor * coilSign[k] * coil.sign * L * fabs(b.a) / b.b;
            add(o, b.positive, share);
            add(o, b.negative, -share);
            BranchWeights w;
            w.phase = -static_cast<double>(share);
            o.inside.push_back({coil.branch, w});
        } else {
            coil_current(o, coilOf[k], factor * coilSign[k] * L);
            for (const auto& [other, M] : d.mutualInductances_) { coil_current(o, coilOf[other], factor * coilSign[other] * (static_cast<real>(M) / sigma)); }
        }
        add(o.sources, asSignals(difference(node(d.indexInfo.posIndex_), node(d.indexInfo.negIndex_)), SignalKind::Phase, 1), -factor);
    }
    // Phase of a node that others may be tied to. If the reduction has removed it, there are only inductors between it
    // and a node that is still there.
    void node_phase(Observation& o, int from) {
        struct Step { int node; size_t before; const Way* way; };
        std::vector<Step> reached{{from, 0, nullptr}};
        std::unordered_set<int> seen{from};
        size_t at = 0;
        while (reached[at].node != ground && vertexOf[reached[at].node] < 0) {
            if (ways.empty()) {
                ways.resize(nodes + 1);
                for (const auto k : c.inductorIndices) {
                    const auto& i = std::get<Inductor>(c.devices[k]).indexInfo;
                    const int p = root[node(i.posIndex_)], n = root[node(i.negIndex_)];
                    if (p != n) { ways[p].push_back({static_cast<size_t>(k), n, 1}); ways[n].push_back({static_cast<size_t>(k), p, -1}); }
                }
            }
            for (const auto& w : ways[reached[at].node]) { if (seen.insert(w.to).second) { reached.push_back({w.to, at, &w}); } }
            if (++at == reached.size()) { throw NotCovered{"recorded node floats"}; }
        }
        add(o, vertexOf[reached[at].node], 1);
        for (; at; at = reached[at].before) { phase_drop(o, reached[at].way->device, reached[at].way->sign); }
    }
    // Current of a device. withNoise: including its own thermal noise, which the recorded current of a device leaves out.
    void device_current(Observation& o, size_t k, bool farSide, real factor, bool withNoise) {
        const auto& device = c.devices[k];
        if (std::holds_alternative<Inductor>(device)) { coil_current(o, coilOf[k], factor * coilSign[k]); return; }
        if (withNoise && !farSide && noiseOf[k] >= 0) { add(o.noise, noiseOf[k], factor); }
        const Place& w = farSide ? farPlace[farIndex[k]] : place[k];
        add(o.sources, w.sources, factor);
        if (w.branch < 0) { return; }
        const auto& b = net.branches[w.branch];
        BranchWeights u;
        const double t = static_cast<double>(factor * w.sign);
        if (std::holds_alternative<Resistor>(device)) {
            u.phase = t * static_cast<double>(w.g / phasePerVolt);
            if (b.kind == BranchKind::Resistor) { // its share of the branch
                const real share = factor * w.sign * (w.g / phasePerVolt) / b.Y;
                u.J = -static_cast<double>(share);
                add(o.sources, b.current, share);
            } else { u.past = -u.phase; }
        } else if (std::holds_alternative<Capacitor>(device)) {
            u.phase = t * static_cast<double>(w.Y);
            u.past = -u.phase;
            u.rate1 = -t * static_cast<double>(w.c1);
            u.rate2 = t * static_cast<double>(w.c2);
        } else if (std::holds_alternative<JJ>(device)) { // the branch without its shunts
            const Merged s = static_cast<size_t>(w.branch) < merged.size() ? merged[w.branch] : Merged{};
            u.phase = t * static_cast<double>(b.Y - s.resistor - s.capacitor);
            u.past = t * static_cast<double>(s.resistor + s.capacitor);
            u.J = -t;
            u.rate1 = t * static_cast<double>(s.c1);
            u.rate2 = -t * static_cast<double>(s.c2);
        } else if (std::holds_alternative<TransmissionLine>(device)) {
            u.phase = t * static_cast<double>(b.lineY);
            u.past = u.wave = -u.phase;
        } else { throw NotCovered{"current of this device"}; }
        if (u.J != 0 && static_cast<size_t>(w.branch) < branchNoise.size()) { for (const auto& x : branchNoise[w.branch]) { add(o.noise, x.signal, -u.J * x.factor); } }
        o.inside.push_back({w.branch, u});
    }

    static bool ideal(const decltype(Components::devices)::value_type& device) { return std::holds_alternative<VoltageSource>(device) || std::holds_alternative<PhaseSource>(device); }

    std::vector<Observation> observe() {
        std::vector<Observation> observed;
        enum What { Current, FarCurrent, Voltage };
        std::vector<std::pair<int64_t, What>> column(matrix.branchIndex, {-1, Current});
        for (size_t k = 0; k < c.devices.size(); ++k) {
            std::visit([&](const auto& d) {
                using T = std::decay_t<decltype(d)>;
                if (d.indexInfo.currentIndex_) { column[*d.indexInfo.currentIndex_] = {k, Current}; }
                if constexpr (std::is_same_v<T, TransmissionLine>) { column[d.currentIndex2_] = {k, FarCurrent}; }
                if constexpr (std::is_same_v<T, JJ>) { column[d.variableIndex_] = {k, Voltage}; }
            }, c.devices[k]);
        }
        struct End { int64_t device; bool far, negative; }; // device -1 - k: current source k
        std::vector<std::vector<End>> ends;                 // everything attached to a node, collected when first needed
        const auto collect = [&] {
            ends.resize(nodes + 1);
            const auto attach = [&](int_o p, int_o n, int64_t device, bool far) {
                if (node(p) != node(n)) { ends[node(p)].push_back({device, far, false}); ends[node(n)].push_back({device, far, true}); } };
            for (size_t k = 0; k < c.devices.size(); ++k) {
                if (tied[k] || ideal(c.devices[k])) { continue; }
                std::visit([&](const auto& d) {
                    attach(d.indexInfo.posIndex_, d.indexInfo.negIndex_, k, false);
                    if constexpr (std::is_same_v<std::decay_t<decltype(d)>, TransmissionLine>) { attach(d.posIndex2_, d.negIndex2_, k, true); }
                }, c.devices[k]);
            }
            for (size_t k = 0; k < c.currentsources.size(); ++k) { attach(c.currentsources[k].indexInfo.posIndex_, c.currentsources[k].indexInfo.negIndex_, -1 - static_cast<int64_t>(k), false); }
        };
        for (const auto request : columns) {
            Observation o;
            if (request < nodes) {
                node_phase(o, root[request]);
                add(o.sources, asSignals(offset[request], SignalKind::Phase, 1), 1);
            } else {
                const auto [k, what] = column[request];
                if (k < 0) { throw NotCovered{"unknown column"}; }
                if (what == Voltage) {
                    BranchWeights w;
                    w.phase = 1 / static_cast<double>(phasePerVolt);
                    w.past = -w.phase;
                    o.inside.push_back({place[k].branch, w});
                } else if (tied[k] || ideal(c.devices[k])) {
                    // The current through a source or a short is what everything behind it draws.
                    if (behind[k] < 0) { throw NotCovered{"current around a loop of shorts"}; }
                    if (ends.empty()) { collect(); }
                    std::vector<int> inside{behind[k]};
                    for (size_t i = 0; i < inside.size(); ++i) { for (const auto& t : ties[inside[i]]) { if (above[t.other] == inside[i]) { inside.push_back(t.other); } } }
                    const int positive = std::visit([&](const auto& d) { return node(d.indexInfo.posIndex_); }, c.devices[k]);
                    const real sign = std::find(inside.begin(), inside.end(), positive) != inside.end() ? -1 : 1;
                    for (const int i : inside) {
                        for (const auto& e : ends[i]) {
                            const real s = e.negative ? -sign : sign;
                            if (e.device >= 0) { device_current(o, e.device, e.far, s, true); }
                            else { add(o.sources, signal(c.currentsources[-1 - e.device].sourceIndex_, SignalKind::Value), s); }
                        }
                    }
                } else { device_current(o, k, what == FarCurrent, 1, false); }
            }
            clean(o.sources);
            clean(o.noise);
            observed.push_back(std::move(o));
        }
        return observed;
    }

  public:
    Reduction(const Matrix& m, double step, bool rest, const std::vector<int64_t>& wanted)
        : matrix(m), c(m.components), h(step), fromRest(rest), columns(wanted), nodes(static_cast<int>(m.nm.size())), ground(nodes),
          phasePerVolt((1 / sigma) * (real(2) * step / 3)) {}

    Reduced run() {
        const size_t n = c.devices.size();
        net.sourceType.assign(matrix.sourcegen.size(), SourceType::Unused);
        tied.assign(n, 0);
        behind.assign(n, -1);
        place.resize(n);
        farIndex.assign(n, -1);
        noiseOf.assign(n, -1);
        coilOf.assign(n, -1);
        coilSign.assign(n, 1);
        attached.assign(nodes + 1, 0);
        injected.resize(nodes + 1);
        join_nodes();
        add_sources();
        add_junctions();
        add_lines();
        add_capacitors();
        add_resistors();
        collect_coils();
        reduce_coils();
        couple_coils();
        fold_coils();
        group_coils();
        number_vertices();
        stamp_pairs();
        stamp_coils();
        auto observed = observe(); // comes last, so that it cannot have an influence
        return {std::move(net), std::move(observed)};
    }
};

} // namespace

Reduced reduce(const Matrix& matrix, double h, bool fromRest, const std::vector<int64_t>& columns) { return Reduction(matrix, h, fromRest, columns).run(); }

} // namespace JoSIM::domains
