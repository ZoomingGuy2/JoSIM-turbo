// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

#include "DomainPlan.hpp"

#include "JoSIM/Constants.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <string>
#include <unordered_map>
#include <utility>

namespace JoSIM::domains {
namespace {

// ---- cutting: merge small parts greedily as long as that makes a step cheaper
// The vertex with the largest gain, the first one of equals. A tree of winners: a change only looks at the way up.
class Best {
    size_t base = 1;
    std::vector<double> gain;
    std::vector<int> winner;
    int better(int a, int b) const { return gain[b] > gain[a] ? b : a; }

  public:
    explicit Best(std::vector<double> gains) : gain(std::move(gains)) {
        while (base < gain.size()) { base *= 2; }
        gain.resize(base, 0.0);
        winner.resize(2 * base);
        for (size_t k = 0; k < base; ++k) { winner[base + k] = static_cast<int>(k); }
        for (size_t k = base; --k > 0;) { winner[k] = better(winner[2 * k], winner[2 * k + 1]); }
    }
    int top() const { return gain[winner[1]] > 0 ? winner[1] : -1; }
    void set(int v, double g) {
        if (gain[v] == g) { return; }
        gain[v] = g;
        for (size_t k = (base + v) / 2; k > 0; k /= 2) {
            const int w = better(winner[2 * k], winner[2 * k + 1]);
            if (w == winner[k] && w != v) { return; }
            winner[k] = w;
        }
    }
};

// A part of the circuit once it is cut.
struct Piece { bool pairs; std::vector<int> items, inner, boundary; };

class Cutter {
    struct Chain { int first = -1, last = -1, size = 0; };
    struct Part {
        std::array<int, 5> count{};           // junctions, capacitors, resistors, lines, pairs
        Chain items, inner;                   // linked through `after` and `next`
        int at = 0, size = 0;                 // its boundary: ends[at], ends[at + 1], ...
        double cost = 0;
        bool alive = true;
    };
    struct Span { const int *first, *last; const int* begin() const { return first; } const int* end() const { return last; } };
    const bool leaf;
    double weight = 0, reward = 0;
    std::vector<Part> parts;
    std::vector<int> ends, after, next;
    // The parts at a vertex: around[from[v]] and on. Merged parts stay in the list until it is needed, so that a vertex
    // with thousands of neighbours need not be searched on every merge; degree[v] is always exact.
    std::vector<int> around, from, listed, degree;
    std::vector<int> mark, times, home, touched, some;
    std::vector<char>* eliminated = nullptr;
    int stamp = 0, homeStamp = 0, lone = 0;

    // Rough cycles per step. Only the balance between the terms matters.
    double leaf_cost(const std::array<int, 5>& c, int s) const {
        const int n = c[4], rows = packets(n);
        if (!n) { return 5.0 * s; } // left over for the separator equations
        return 30 + 15.0 * packets(c[0]) + 5.0 * packets(c[1]) + 5.0 * packets(c[2]) + 5.0 * c[3] + weight * (n + 2 * s) * rows + 3.0 * s + 5.0 * packets(s);
    }
    static double upper_cost(int n, int s) { return n ? 25.0 * std::min(1.0, n / 8.0) + 0.6 * (n * (packets(n) + packets(s)) + s * packets(n)) + 3.0 * n + 3.0 * s : 0; }
    double cost(const std::array<int, 5>& count, int inner, int s) const { return leaf ? leaf_cost(count, s) : upper_cost(inner, s); }
    void settle(Part& p) { p.cost = cost(p.count, p.inner.size, p.size); }

    Span boundary(const Part& p) const { return {ends.data() + p.at, ends.data() + p.at + p.size}; }
    Span at(int v) {
        int* const list = around.data() + from[v];
        if (listed[v] != degree[v]) { listed[v] = static_cast<int>(std::remove_if(list, list + listed[v], [&](int p) { return !parts[p].alive; }) - list); }
        return {list, list + listed[v]};
    }
    // A part that takes the place of others at a vertex. They are gone already, so there is room.
    void list_at(int v, int p) {
        if (listed[v] == from[v + 1] - from[v]) { int* const list = around.data() + from[v]; listed[v] = static_cast<int>(std::remove_if(list, list + listed[v], [&](int q) { return !parts[q].alive; }) - list); }
        around[from[v] + listed[v]++] = p;
    }
    static void append(Chain& a, const Chain& b, std::vector<int>& link) {
        if (!b.size) { return; }
        if (a.size) { link[a.last] = b.first; } else { a.first = b.first; }
        a.last = b.last;
        a.size += b.size;
    }
    void absorb(Part& a, Part& b) {
        for (int k = 0; k < 5; ++k) { a.count[k] += b.count[k]; }
        append(a.inner, b.inner, next);
        append(a.items, b.items, after);
        b.alive = false;
    }
    void enclose(int v, Part& p) { degree[v] = listed[v] = 0; (*eliminated)[v] = 1; append(p.inner, {v, v, 1}, next); }

    // Remember the boundary of a part for the calls of gain() that follow.
    void stay_at(const Part& p) {
        ++homeStamp;
        lone = 0;
        for (const int w : boundary(p)) { home[w] = homeStamp; lone += degree[w] == 1; }
    }
    // What merging everything around a vertex would save. Each vertex that ends up inside earns a reward. Part `here` is
    // the one of stay_at(): around a large part, only its small neighbours have to be looked at.
    double gain(int v, int here) {
        if (degree[v] > 12) { return 0; }
        double before = 0;
        std::array<int, 5> count{};
        int inner = 0, s = parts[here].size, closed = lone;
        ++stamp;
        touched.clear();
        for (const int q : at(v)) {
            const Part& p = parts[q];
            before += p.cost;
            for (int k = 0; k < 5; ++k) { count[k] += p.count[k]; }
            inner += p.inner.size;
            if (q == here) { continue; }
            for (const int w : boundary(p)) {
                if (mark[w] != stamp) { mark[w] = stamp; const bool shared = home[w] == homeStamp; times[w] = shared; s += !shared; touched.push_back(w); }
                ++times[w];
            }
        }
        for (const int w : touched) { closed += times[w] == degree[w]; }
        return std::max(before - cost(count, inner + closed, s - closed) + reward * closed, 0.0);
    }
    void merge_around(int v, Best& best) {
        const auto parties = at(v);
        some.assign(parties.begin(), parties.end());
        const auto size = [&](int p) { return parts[p].items.size + parts[p].inner.size; };
        const int keep = *std::max_element(some.begin(), some.end(), [&](int a, int b) { return size(a) < size(b); });
        Part& p = parts[keep];
        ++stamp;
        touched.clear();
        for (const int q : some) { for (const int w : boundary(parts[q])) { if (mark[w] != stamp) { mark[w] = stamp; times[w] = 0; touched.push_back(w); } ++times[w]; } }
        for (const int w : boundary(p)) { times[w] = -times[w]; } // already knows the kept part
        for (const int q : some) { if (q != keep) { absorb(p, parts[q]); } }
        p.at = static_cast<int>(ends.size());
        for (const int w : touched) {
            degree[w] -= std::abs(times[w]) - 1;
            if (degree[w] == 1) { enclose(w, p); best.set(w, 0); continue; }
            if (times[w] > 0) { list_at(w, keep); }
            ends.push_back(w);
        }
        p.size = static_cast<int>(ends.size()) - p.at;
        settle(p);
        stay_at(p);
        for (int k = 0; k < p.size; ++k) { const int w = ends[p.at + k]; best.set(w, gain(w, keep)); }
    }
    void merge_around_vertices() {
        std::vector<double> gains(degree.size(), -1);
        for (size_t p = 0; p < parts.size(); ++p) {
            stay_at(parts[p]);
            for (const int v : boundary(parts[p])) { if (gains[v] < 0) { gains[v] = gain(v, static_cast<int>(p)); } }
        }
        Best best(std::move(gains));
        for (int v; (v = best.top()) >= 0;) { merge_around(v, best); }
    }
    // Also fold a small part into one neighbour when that alone pays off, typically a lone resistor to ground.
    void fold_small_parts() {
        std::vector<int> order, &tried = some;
        for (size_t p = 0; p < parts.size(); ++p) { if (parts[p].alive && parts[p].size) { order.push_back(static_cast<int>(p)); } }
        std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return parts[a].items.size < parts[b].items.size; });
        for (const int a : order) {
            Part& small = parts[a];
            if (!small.alive || !small.size) { continue; }
            double most = 0;
            int with = -1;
            tried.clear();
            stay_at(small);
            for (const int v : boundary(small)) {
                if (degree[v] > 64) { continue; }
                for (const int b : at(v)) {
                    if (b == a || std::find(tried.begin(), tried.end(), b) != tried.end()) { continue; }
                    tried.push_back(b);
                    const Part& other = parts[b];
                    std::array<int, 5> count;
                    for (int k = 0; k < 5; ++k) { count[k] = small.count[k] + other.count[k]; }
                    int n = small.size, closed = 0;
                    for (const int w : boundary(other)) { if (home[w] == homeStamp) { closed += degree[w] == 2; } else { ++n; } }
                    const double g = small.cost + other.cost - leaf_cost(count, n - closed) + reward * closed;
                    if (g > most) { most = g; with = b; }
                }
            }
            if (with < 0) { continue; }
            Part& p = parts[with];
            absorb(p, small);
            stay_at(p);
            const int old = p.at, had = p.size;
            p.at = static_cast<int>(ends.size());
            for (int k = 0; k < small.size; ++k) { if (const int w = ends[small.at + k]; home[w] == homeStamp && --degree[w] == 1) { enclose(w, p); } }
            for (int k = 0; k < had; ++k) { if (const int w = ends[old + k]; degree[w]) { ends.push_back(w); } }
            for (int k = 0; k < small.size; ++k) { if (const int w = ends[small.at + k]; home[w] != homeStamp) { list_at(w, with); ends.push_back(w); } }
            p.size = static_cast<int>(ends.size()) - p.at;
            settle(p);
        }
    }

  public:
    Cutter(int vertices, bool leaves) : leaf(leaves), from(vertices + 1, 0), listed(vertices, 0), degree(vertices, 0), mark(vertices, -1), times(vertices, 0), home(vertices, -1) {}
    // An item: something that belongs to the vertices it touches.
    void add(const std::vector<int>& vertices, const std::array<int, 5>& count) {
        const int k = static_cast<int>(parts.size());
        Part p;
        p.count = count;
        p.items = {k, k, 1};
        p.at = static_cast<int>(ends.size());
        p.size = static_cast<int>(vertices.size());
        ends.insert(ends.end(), vertices.begin(), vertices.end());
        for (const int v : vertices) { ++degree[v]; }
        parts.push_back(p);
    }
    // inside: marks the vertices that end up inside a part.
    std::vector<Piece> run(double operatorWeight, double insideReward, std::vector<char>& inside) {
        weight = operatorWeight;
        reward = insideReward;
        eliminated = &inside;
        after.assign(parts.size(), -1);
        next.assign(degree.size(), -1);
        for (size_t v = 0; v < degree.size(); ++v) { from[v + 1] = from[v] + degree[v]; }
        around.resize(from.back());
        for (size_t k = 0; k < parts.size(); ++k) {
            Part& p = parts[k];
            int left = 0;
            for (int j = 0; j < p.size; ++j) {
                const int v = ends[p.at + j];
                if (leaf && degree[v] == 1) { enclose(v, p); continue; }
                around[from[v] + listed[v]++] = static_cast<int>(k);
                ends[p.at + left++] = v;
            }
            p.size = left;
            settle(p);
        }
        merge_around_vertices();
        if (leaf) { fold_small_parts(); }
        std::vector<Piece> r;
        const auto chain = [](const Chain& c, const std::vector<int>& link) { std::vector<int> v; v.reserve(c.size); for (int k = c.first, n = c.size; n > 0; k = link[k], --n) { v.push_back(k); } return v; };
        for (const auto& p : parts) { if (p.alive) { const auto b = boundary(p); r.push_back({p.count[4] > 0, chain(p.items, after), chain(p.inner, next), {b.begin(), b.end()}}); } }
        return r;
    }
};

// ---- where things are stored
// Arrange the branches of a domain in rows.
Layout arrange(const Domain& d, bool stack, bool keep) {
    using Packet = std::array<int, 4>;
    Layout l;
    const int lanes = stack ? 1 : 4;
    l.R = stack ? d.n : packets(d.n);
    if (l.R > maxRows) { throw NotCovered{"domain too large"}; }
    l.place.resize(d.members.size());
    std::vector<std::array<std::vector<Packet>, memberKinds>> rows(l.R); // the n-th branch of each kind at the pairs of a row
    std::vector<std::array<int, memberKinds>> used(d.n);
    for (auto& u : used) { u.fill(0); }
    for (size_t j = 0; j < d.members.size(); ++j) {
        const Member& m = d.members[j];
        auto& v = rows[m.pair / lanes][m.kind];
        const size_t nth = used[m.pair][m.kind]++;
        if (v.size() <= nth) { v.push_back({-1, -1, -1, -1}); }
        if (stack) { v[nth].fill(static_cast<int>(j)); } else { v[nth][m.pair % lanes] = static_cast<int>(j); }
    }
    constexpr double never = std::numeric_limits<double>::infinity();
    double least = never;
    const auto place = [&](int r, const std::vector<int>& which, size_t nth, bool extra) {
        unsigned kind = extra ? Extra : 0u;
        bool folded = extra || keep, drive = false;
        for (const int k : which) { kind |= rowFlag[k]; for (const int j : rows[r][k][nth]) { if (j >= 0) { const Member& m = d.members[j]; folded = folded || m.a != 1 || m.b != 0; drive = drive || m.driven; } } }
        if (!which.empty() && folded) { kind |= Folded; }
        if (drive) { kind |= Driven; }
        const int index = row_kind_index(kind);
        if (index < 0) { throw NotCovered{"combination of branches"}; }
        if (!l.runs.empty() && l.runs.back().kind == index && l.runs.back().row + l.runs.back().rows == r && l.runs.back().rows < 250) { ++l.runs.back().rows; }
        else { l.runs.push_back({static_cast<uint8_t>(index), 1, static_cast<uint16_t>(r), static_cast<uint16_t>(l.coef.size() / 4), static_cast<uint16_t>(l.state)}); }
        for (const int k : which) {
            const Packet who = rows[r][k][nth];
            const auto put = [&](std::vector<double>& to, double none, auto value) { for (const int j : who) { to.push_back(j < 0 ? none : value(d.members[j])); } };
            const int coefAt = static_cast<int>(l.coef.size() / 4), stateAt = l.state;
            const bool ring = is_junction(k) || k == PlainCapacitor;
            if (folded) { put(l.coef, 0, [](const Member& m) { return m.a; }); put(l.coef, 0, [](const Member& m) { return m.b; }); }
            for (int w = 0; w < (ring ? 3 : k == PlainResistor ? 1 : 2); ++w) { put(l.coef, 0, [&](const Member& m) { return m.k[w]; }); }
            if (is_junction(k)) {
                put(l.coef, 0, [](const Member& m) { return m.critical; });
                if (k == OffsetJunction) { put(l.coef, 0, [](const Member& m) { return m.offset; }); }
                l.checks.push_back({static_cast<uint16_t>(stateAt), static_cast<uint16_t>(maxRows * (k == OffsetJunction ? 2 : extra ? 1 : 0) + r)});
                put(l.limits, never, [](const Member& m) { return m.advance; });
                put(l.limits, never, [](const Member& m) { return m.subgap; });
            }
            if (!ring) { l.past.push_back(l.state); if (is_line(k)) { l.past.push_back(l.state + 1); } }
            if (ring) { l.rings.push_back(l.state); l.state += folded ? 5 : 4; } else { l.state += k == PlainResistor ? (folded ? 2 : 1) : (folded ? 5 : 2); }
            const int driveAt = drive && k != PlainCapacitor ? l.state : -1;
            if (driveAt >= 0) { l.state += 2; }
            if (k == ShortLine) { l.near.push_back({static_cast<uint16_t>(r), static_cast<uint16_t>(stateAt), static_cast<uint16_t>(coefAt), static_cast<uint16_t>(l.ports), static_cast<uint16_t>(folded)}); }
            for (int lane = 0; lane < 4; ++lane) {
                if (who[lane] < 0) { continue; }
                const Member& m = d.members[who[lane]];
                l.place[who[lane]] = {r, stack ? -1 : lane, stateAt, driveAt, is_line(k) ? l.ports : -1, folded};
                // |predicted voltage| as a phase is at most sqrt(10/9) times the square root of the motion
                if (is_junction(k)) { least = std::min({least, m.advance, m.subgap / 1.0541}); }
            }
            l.ports += is_line(k);
        }
        if (l.state > 65000 || l.coef.size() / 4 > 65000) { throw NotCovered{"domain too large"}; }
    };
    std::vector<std::array<char, memberKinds>> begun(l.R);
    for (int r = 0; r < l.R; ++r) {
        begun[r].fill(0);
        std::vector<int> which;
        for (const int k : {PlainJunction, PlainCapacitor, PlainResistor}) { if (!rows[r][k].empty()) { which.push_back(k); } }
        if (which.empty()) { for (const int k : {FarLine, ShortLine}) { if (which.empty() && !rows[r][k].empty()) { which.push_back(k); } } }
        place(r, which, 0, false);
        for (const int k : which) { begun[r][k] = 1; }
    }
    for (int k = 0; k < memberKinds; ++k) {
        bool more = true;
        for (size_t nth = 0; more; ++nth) {
            more = false;
            for (int r = 0; r < l.R; ++r) { const size_t have = rows[r][k].size(); more = more || have > nth + 1; if (have > nth && nth >= static_cast<size_t>(begun[r][k])) { place(r, {k}, nth, true); } }
        }
    }
    l.runs.push_back({});
    l.alarm = least * least;
    return l;
}
double price(const Domain& d, const Layout& l) {
    static constexpr RowKinds kinds = row_kinds();
    double c = 40 + 0.6 * (d.n * l.R + 2 * d.s * l.R);
    for (const auto& r : l.runs) { const unsigned k = kinds.kind[r.kind]; c += r.rows * ((k & Junction ? 14 : 0) + (k & Capacitor ? 5 : 0) + (k & Resistor ? 5 : 0) + (k & (Line | NearLine) ? 8 : 0)); }
    return c;
}
const Layout& layout_of(Plan& plan, const std::array<int, 3>& key) {
    const auto [it, fresh] = plan.layouts.try_emplace(key);
    if (fresh) { it->second = arrange(*plan.domains[key[0]], key[1], key[2]); }
    return it->second;
}

// ---- building a plan
// What all candidate plans have in common.
struct Catalogue {
    using Mix = std::array<int, memberKinds + 1>;
    const Network& net;
    std::vector<Member> members;               // per branch, as if it were alone
    std::vector<std::vector<int>> branches;    // per pair, those of a kind together
    std::vector<Mix> mix;                      // per pair: how many branches of each kind and with a source, negative to have most first
    std::vector<int> type;                     // per stamp of a pair: a number for its content
    Cutter cutter;

    static bool driven(const Branch& b) { return b.noisy || !b.current.empty(); }
    int kind_of(const Branch& b) const {
        switch (b.kind) {
            case BranchKind::Junction: return b.offset != 0 ? OffsetJunction : PlainJunction;
            case BranchKind::Capacitor: return PlainCapacitor;
            case BranchKind::Resistor: return PlainResistor;
            default: return net.lineDelay[b.port / 2] == 1 ? ShortLine : FarLine;
        }
    }
    Member member(const Branch& b) const {
        Member m{};
        m.kind = kind_of(b);
        m.driven = driven(b);
        m.a = static_cast<double>(b.a);
        m.b = static_cast<double>(b.b / b.a);
        m.advance = m.subgap = std::numeric_limits<double>::infinity();
        if (is_line(m.kind)) { m.k[0] = static_cast<double>(b.a * b.Y); m.k[1] = static_cast<double>(b.a * b.lineY); return m; }
        m.k[0] = static_cast<double>(b.a * (4 * b.Y / 3 + b.c1));
        m.k[1] = static_cast<double>(b.a * (-b.Y / 3 - 4 * b.c1 / 3 - b.c2));
        m.k[2] = static_cast<double>(b.a * (b.c1 / 3 + 4 * b.c2 / 3));
        if (is_junction(m.kind)) {
            m.critical = static_cast<double>(b.a * b.critical);
            m.offset = b.offset;
            m.advance = 0.20 * Constants::TWO_PI;
            m.subgap = b.subgap;
        }
        return m;
    }

    explicit Catalogue(const Network& network) : net(network), branches(net.pairs.size()), mix(net.pairs.size()), cutter(net.vertices, true) {
        members.reserve(net.branches.size());
        for (const auto& b : net.branches) { members.push_back(member(b)); }
        for (size_t p = 0; p < net.pairs.size(); ++p) {
            branches[p] = net.pairs[p].branches;
            if (branches[p].size() > 1) { std::stable_sort(branches[p].begin(), branches[p].end(), [&](int a, int b) { return members[a].kind < members[b].kind; }); }
            mix[p].fill(0);
            for (const int b : branches[p]) { --mix[p][members[b].kind]; mix[p][memberKinds] -= members[b].driven; }
        }
        std::unordered_map<std::string, int> known;
        std::string content;
        const auto put = [&](const auto& x) { content.append(reinterpret_cast<const char*>(&x), sizeof x); };
        for (const auto& s : net.stamps) {
            std::array<int, 5> count{};
            type.push_back(-1);
            if (s.pair >= 0) {
                content.clear();
                count[4] = 1;
                for (const int b : branches[s.pair]) {
                    const Member& m = members[b];
                    ++count[static_cast<int>(net.branches[b].kind)];
                    put(m.kind); put(m.driven);
                    for (const double x : {m.k[0], m.k[1], m.k[2], m.critical, m.a, m.b, m.offset, m.subgap}) { put(x); }
                }
                type.back() = known.try_emplace(content, static_cast<int>(known.size())).first->second;
            }
            cutter.add(s.vertices, count);
        }
    }
};

class Planner {
    static constexpr double insideReward = 14; // for each vertex that need not become a separator
    static constexpr double stackGain = 0.8;   // a stack must be this much cheaper than four single domains
    const Catalogue& all;
    const Network& net;
    Plan plan;
    // Equations between separators: those of a stamp without a pair, or what is left of a domain or an upper block.
    struct Block { std::vector<int> vertices; int stamp = -1, domain = -1, upper = -1; };
    std::vector<Block> blocks;
    std::vector<std::vector<int>> made;        // per upper block: the blocks it is made of
    std::vector<int> example;                  // per domain: a leaf
    std::vector<Piece> loose;                  // stamps without any pair
    std::vector<int> local;                    // scratch: vertex -> index within a leaf or block
    std::vector<char> inside;

    void number(const std::vector<int>& inner, const std::vector<int>& boundary) {
        int k = 0;
        for (const int v : inner) { local[v] = k++; }
        for (const int v : boundary) { local[v] = k++; }
    }
    int end_of(int pair, bool negative) const { const int v = negative ? net.pairs[pair].negative : net.pairs[pair].positive; return v < 0 ? -1 : local[v]; }

    void cut() {
        inside.assign(net.vertices, 0);
        std::vector<Leaf> leaves;
        Leaf bare; // branches between ground and ground, a few at a time
        for (auto& p : Cutter(all.cutter).run(plan.weight, insideReward, inside)) {
            if (!p.pairs) { loose.push_back(std::move(p)); }
            else if (!p.inner.empty() || !p.boundary.empty()) { leaves.emplace_back(); leaves.back().stamps = std::move(p.items); leaves.back().inner = std::move(p.inner); leaves.back().boundary = std::move(p.boundary); }
            else {
                bare.stamps.insert(bare.stamps.end(), p.items.begin(), p.items.end());
                if (bare.stamps.size() >= 32) { leaves.push_back(std::move(bare)); bare = Leaf{}; }
            }
        }
        if (!bare.stamps.empty()) { leaves.push_back(std::move(bare)); }
        for (auto& l : leaves) { std::sort(l.stamps.begin(), l.stamps.end()); std::sort(l.inner.begin(), l.inner.end()); std::sort(l.boundary.begin(), l.boundary.end()); }
        std::sort(leaves.begin(), leaves.end(), [](const Leaf& a, const Leaf& b) { return a.stamps[0] < b.stamps[0]; });
        plan.innerOf.assign(net.vertices, -1);
        plan.seenBy.assign(net.vertices, -1);
        for (size_t i = 0; i < leaves.size(); ++i) { for (const int v : leaves[i].inner) { plan.innerOf[v] = plan.seenBy[v] = static_cast<int>(i); } }
        for (size_t i = 0; i < leaves.size(); ++i) { for (const int v : leaves[i].boundary) { if (plan.seenBy[v] < 0) { plan.seenBy[v] = static_cast<int>(i); } } }
        plan.leaves = std::move(leaves);
    }

    // Leaves with the same numbers share a domain.
    void build_domains() {
        std::unordered_map<std::string, int> known;
        std::vector<std::pair<Catalogue::Mix, int>> order;
        std::vector<std::pair<int, real>> entries;
        std::string key;
        const auto put = [&](int x) { key.append(reinterpret_cast<const char*>(&x), sizeof x); };
        plan.leafOfPair.assign(net.pairs.size(), -1);
        for (size_t i = 0; i < plan.leaves.size(); ++i) {
            Leaf& leaf = plan.leaves[i];
            const int inner = static_cast<int>(leaf.inner.size()), s = static_cast<int>(leaf.boundary.size());
            number(leaf.inner, leaf.boundary);
            // Pairs with the same mix of branches side by side, so that rows have few empty lanes.
            order.clear();
            for (const int k : leaf.stamps) { if (const int p = net.stamps[k].pair; p >= 0) { order.push_back({all.mix[p], k}); } }
            std::sort(order.begin(), order.end());
            const int n = static_cast<int>(order.size());
            if (n > 400 || s > maxRows) { throw NotCovered{"domain too large"}; }
            key.clear();
            put(n); put(s); put(inner);
            leaf.pairs.reserve(n);
            for (const auto& o : order) {
                const int p = net.stamps[o.second].pair;
                put(all.type[o.second]); put(end_of(p, false)); put(end_of(p, true));
                leaf.pairs.push_back(p);
                leaf.branches.insert(leaf.branches.end(), all.branches[p].begin(), all.branches[p].end());
                plan.leafOfPair[p] = static_cast<int>(i);
            }
            // The rest of the matrix, whatever the order and the direction of the inductors.
            entries.clear();
            for (const int k : leaf.stamps) {
                if (net.stamps[k].pair >= 0) { continue; }
                const auto& [vertices, matrix, none] = net.stamps[k];
                for (size_t r = 0; r < vertices.size(); ++r) { for (size_t c = 0; c < vertices.size(); ++c) { if (const int x = local[vertices[r]], y = local[vertices[c]]; x <= y) { entries.push_back({x * (inner + s) + y, matrix[r * vertices.size() + c]}); } } }
            }
            std::sort(entries.begin(), entries.end());
            for (size_t k = 0; k < entries.size();) {
                const int where = entries[k].first;
                real sum = 0;
                for (; k < entries.size() && entries[k].first == where; ++k) { sum += entries[k].second; }
                const double value = static_cast<double>(sum);
                put(where);
                key.append(reinterpret_cast<const char*>(&value), sizeof value);
            }
            const auto [it, fresh] = known.try_emplace(key, static_cast<int>(plan.domains.size()));
            leaf.domain = it->second;
            if (fresh) {
                auto domain = std::make_unique<Domain>();
                domain->n = n; domain->inner = inner; domain->s = s;
                for (int k = 0; k < n; ++k) { for (const int b : all.branches[leaf.pairs[k]]) { domain->members.push_back(all.members[b]); domain->members.back().pair = k; } }
                plan.domains.push_back(std::move(domain));
                example.push_back(static_cast<int>(i));
            }
            if (s) { blocks.push_back({leaf.boundary, -1, leaf.domain}); }
        }
        for (const auto& p : loose) { // these belong to the separator equations
            for (const int k : p.items) { blocks.push_back({net.stamps[k].vertices, k}); }
            for (const int v : p.inner) { inside[v] = 0; }
        }
    }

    // Eliminate the separators level by level, each level a set of dense blocks.
    void build_uppers() {
        int left = static_cast<int>(std::count(inside.begin(), inside.end(), 0));
        double reward = 1;
        plan.separators = left;
        plan.upperOf.assign(net.vertices, -1);
        std::vector<int> level(blocks.size());
        for (size_t k = 0; k < level.size(); ++k) { level[k] = static_cast<int>(k); }
        while (left > 0) {
            std::vector<Piece> pieces;
            if (left <= 32) { // the rest in one block
                Piece p{};
                for (size_t k = 0; k < level.size(); ++k) { p.items.push_back(static_cast<int>(k)); for (const int v : blocks[level[k]].vertices) { if (!inside[v]) { inside[v] = 1; p.inner.push_back(v); } } }
                pieces.push_back(std::move(p));
            } else {
                Cutter cutter(net.vertices, false);
                for (const int k : level) { cutter.add(blocks[k].vertices, {}); }
                pieces = cutter.run(plan.weight, reward * std::max(insideReward, 0.15 * left), inside);
            }
            std::vector<int> next;
            int gone = 0;
            for (auto& p : pieces) {
                for (int& k : p.items) { k = level[k]; }
                if (p.inner.empty()) { next.insert(next.end(), p.items.begin(), p.items.end()); continue; }
                if (p.inner.size() > maxSeparators || p.boundary.size() > maxSeparators) { throw NotCovered{"too many separators in one block"}; }
                gone += static_cast<int>(p.inner.size());
                std::sort(p.inner.begin(), p.inner.end());
                std::sort(p.boundary.begin(), p.boundary.end());
                const int number = static_cast<int>(plan.uppers.size());
                for (const int v : p.inner) { plan.upperOf[v] = number; }
                if (!p.boundary.empty()) { next.push_back(static_cast<int>(blocks.size())); blocks.push_back({p.boundary, -1, -1, number}); }
                made.push_back(std::move(p.items));
                plan.uppers.emplace_back();
                plan.uppers.back().unknowns = std::move(p.inner);
                plan.uppers.back().boundary = std::move(p.boundary);
            }
            level = std::move(next);
            if (!gone) { reward *= 1.6; if (reward > 1e6) { throw NotCovered{"separators cannot be divided"}; } continue; }
            reward = 1;
            left -= gone;
            ++plan.levels;
        }
    }

    // Eliminate the first `inner` unknowns of K: their inverse, their share of the others, and the equations left between the others.
    static bool eliminate(int inner, int s, const std::vector<real>& K, std::vector<real>& inverse, std::vector<real>& share, std::vector<real>& schur) {
        const int all = inner + s;
        inverse.resize(static_cast<size_t>(inner) * inner);
        for (int r = 0; r < inner; ++r) { std::copy_n(K.begin() + r * all, inner, inverse.begin() + r * inner); }
        if (!invert(inner, inverse)) { return false; }
        share.assign(static_cast<size_t>(inner) * s, 0);
        for (int r = 0; r < inner; ++r) { for (int c = 0; c < inner; ++c) { if (const real x = inverse[r * inner + c]; x != 0) { for (int k = 0; k < s; ++k) { share[r * s + k] -= x * K[c * all + inner + k]; } } } }
        schur.resize(static_cast<size_t>(s) * s);
        for (int a = 0; a < s; ++a) {
            for (int b = 0; b < s; ++b) {
                real x = K[(inner + a) * all + inner + b];
                for (int c = 0; c < inner; ++c) { x += K[(inner + a) * all + c] * share[c * s + b]; }
                schur[a * s + b] = x;
            }
        }
        return true;
    }
    // The equations of some vertices, numbered in `local`.
    void add(std::vector<real>& K, int size, const std::vector<int>& vertices, const std::vector<real>& matrix) const {
        const size_t m = vertices.size();
        for (size_t r = 0; r < m; ++r) { for (size_t c = 0; c < m; ++c) { K[static_cast<size_t>(local[vertices[r]]) * size + local[vertices[c]]] += matrix[r * m + c]; } }
    }
    void solve_domains() {
        std::vector<real> K;
        for (size_t k = 0; k < plan.domains.size(); ++k) {
            Domain& d = *plan.domains[k];
            const Leaf& leaf = plan.leaves[example[k]];
            const int size = d.inner + d.s;
            number(leaf.inner, leaf.boundary);
            K.assign(static_cast<size_t>(size) * size, 0);
            for (const int s : leaf.stamps) { add(K, size, net.stamps[s].vertices, net.stamps[s].matrix); }
            if (!eliminate(d.inner, d.s, K, d.inverse, d.share, d.schur)) { throw NotCovered{"singular domain"}; }
            d.F.resize(static_cast<size_t>(d.n) * d.n);
            d.N.resize(static_cast<size_t>(d.n) * d.s);
            for (int j = 0; j < d.n; ++j) {
                const int p = end_of(leaf.pairs[j], false), q = end_of(leaf.pairs[j], true);
                for (int r = 0; r < d.n; ++r) { d.F[j * d.n + r] = static_cast<double>(d.response(end_of(leaf.pairs[r], false), p, q) - d.response(end_of(leaf.pairs[r], true), p, q)); }
                for (int s = 0; s < d.s; ++s) { d.N[s * d.n + j] = static_cast<double>(d.follows(p, s) - d.follows(q, s)); }
            }
        }
    }
    void solve_uppers() {
        std::vector<std::vector<real>> rest(plan.uppers.size());
        std::vector<real> K, inverse, share;
        for (size_t k = 0; k < plan.uppers.size(); ++k) {
            UpperBlock& u = plan.uppers[k];
            const int n = static_cast<int>(u.unknowns.size()), s = static_cast<int>(u.boundary.size()), n4 = 4 * packets(n), s4 = 4 * packets(s);
            number(u.unknowns, u.boundary);
            K.assign(static_cast<size_t>(n + s) * (n + s), 0);
            for (const int part : made[k]) {
                const Block& b = blocks[part];
                add(K, n + s, b.vertices, b.stamp >= 0 ? net.stamps[b.stamp].matrix : b.domain >= 0 ? plan.domains[b.domain]->schur : rest[b.upper]);
                if (b.upper >= 0) { rest[b.upper] = {}; }
            }
            if (!eliminate(n, s, K, inverse, share, rest[k])) { throw NotCovered{"singular separator block"}; }
            u.F.assign(static_cast<size_t>(n4 + s4) * n, 0);
            u.N.assign(static_cast<size_t>(n4) * std::max(s, 1), 0);
            for (int c = 0; c < n; ++c) {
                for (int r = 0; r < n; ++r) { u.F[c * (n4 + s4) + r] = static_cast<double>(inverse[r * n + c]); }
                for (int j = 0; j < s; ++j) { u.F[c * (n4 + s4) + n4 + j] = static_cast<double>(share[c * s + j]); }
            }
            for (int j = 0; j < s; ++j) { for (int r = 0; r < n; ++r) { u.N[j * n4 + r] = static_cast<double>(share[r * s + j]); } }
        }
    }

    void build_groups() {
        std::vector<GroupPlan> groups;
        std::vector<std::vector<int>> alike(plan.domains.size());
        for (size_t i = 0; i < plan.leaves.size(); ++i) { alike[plan.leaves[i].domain].push_back(static_cast<int>(i)); }
        const auto cost = [&](int d, bool stack) { return price(*plan.domains[d], layout_of(plan, {d, stack, false})); };
        for (int d = 0; d < static_cast<int>(alike.size()); ++d) {
            const auto& v = alike[d];
            size_t k = 0;
            if (v.size() >= 4 && plan.domains[d]->n <= 60 && cost(d, true) / 4 < stackGain * cost(d, false)) {
                for (; k + 4 <= v.size(); k += 4) { groups.push_back({d, true, {v[k], v[k + 1], v[k + 2], v[k + 3]}}); }
            }
            for (; k < v.size(); ++k) { groups.push_back({d, false, {v[k]}}); }
        }
        // Equal shapes together, so that branch prediction can follow.
        std::vector<std::pair<std::array<int, 9>, size_t>> order;
        for (size_t k = 0; k < groups.size(); ++k) {
            auto& g = groups[k];
            g.layout = &layout_of(plan, g.key());
            g.cost = cost(g.domain, g.stack);
            const Domain& d = *plan.domains[g.domain];
            const Layout& l = *g.layout;
            const int rank = !l.near.empty() ? 0 : l.ports ? 1 : 2;
            plan.near += rank == 0;
            plan.withLines += rank < 2;
            plan.stacks += g.stack;
            order.push_back({{rank, !g.stack, l.R, l.runs[0].kind, static_cast<int>(l.runs.size()), d.s, d.n, g.domain, g.leaves[0]}, k});
        }
        std::sort(order.begin(), order.end());
        for (const auto& o : order) { plan.groups.push_back(std::move(groups[o.second])); }
    }

  public:
    // Everything but the numbers.
    Planner(const Catalogue& catalogue, double weight) : all(catalogue), net(catalogue.net), local(net.vertices, -1) {
        plan.weight = weight;
        cut();
        build_domains();
        build_uppers();
        build_groups();
    }
    double estimate() const { return plan.estimate(); }
    Plan run() {
        solve_domains();
        solve_uppers();
        return std::move(plan);
    }
};

} // namespace

// Fitted to measurements of nine circuits, each planned with seven different weights (9% rms).
double Plan::estimate() const {
    static constexpr RowKinds kinds = row_kinds();
    double junctions = 0, shunts = 0, lines = 0, solves = 0, feeds = 0, operators = 0, state = 0;
    std::map<std::array<int, 3>, bool> counted;
    for (const auto& g : groups) {
        const Domain& d = *domains[g.domain];
        const Layout& l = *g.layout;
        for (const auto& r : l.runs) {
            const unsigned k = kinds.kind[r.kind];
            junctions += k & Junction ? r.rows : 0;
            shunts += (k & Capacitor ? r.rows : 0) + (k & Resistor ? r.rows : 0);
            lines += k & (Line | NearLine) ? r.rows : 0;
        }
        solves += 0.64 * d.n * l.R + 0.5 * d.s * l.R;
        feeds += static_cast<double>(d.s * g.leaves.size());
        state += 32.0 * (l.R + l.state + (g.stack ? d.s : packets(d.s)));
        if (!std::exchange(counted[g.key()], true)) { operators += 32.0 * l.R * (d.n + d.s) + 8.0 * l.coef.size(); }
    }
    double upper = 0, gathered = feeds;
    for (const auto& u : uppers) {
        const int n = static_cast<int>(u.unknowns.size()), s = static_cast<int>(u.boundary.size()), work = n * (packets(n) + packets(s)) + s * packets(n);
        upper += 3.5 * n + work;
        gathered += s;
        operators += 32.0 * work;
        state += 32.0 * (packets(n) + packets(s));
    }
    // What does not fit into the second-level cache costs extra.
    const double spill = std::clamp((operators + state + 64 * lines - 0.9e6) / 0.4e6, 0.0, 1.0);
    return 40.0 * groups.size() + 16 * junctions + 2 * shunts + 31 * lines + solves + 0.25 * feeds + upper + 3.5 * gathered + 16 * operators / 1024 + 27 * spill * (operators + 2 * state) / 1024;
}

// How large the leaves should be depends on the circuit. The weight of the dense operators in the cost of a cut steers
// that, so try a few and take the cheapest plan.
Plan make_plan(const Network& net) {
    const Catalogue catalogue(net);
    std::map<std::pair<double, int>, Planner> candidates;
    std::optional<NotCovered> problem;
    int tried = 0;
    for (const double weight : {1.8, 0.8, 3.2, 4.5}) {
        try {
            Planner planner(catalogue, weight);
            const double cost = planner.estimate();
            candidates.emplace(std::make_pair(cost, tried++), std::move(planner));
        } catch (const NotCovered& reason) { if (!problem) { problem = reason; } }
    }
    for (auto& candidate : candidates) {
        try { return candidate.second.run(); } catch (const NotCovered& reason) { if (!problem) { problem = reason; } }
    }
    throw *problem;
}

void keep_currents(Plan& plan, int group) {
    auto& g = plan.groups[group];
    g.keep = true;
    g.layout = &layout_of(plan, g.key());
}

} // namespace JoSIM::domains
