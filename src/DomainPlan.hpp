// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSIM_DOMAIN_PLAN_HPP
#define JOSIM_DOMAIN_PLAN_HPP

// How the domain engine divides a circuit. A leaf is a set of pairs together with the vertices nobody else sees; its
// equations are solved in advance, so that a step only multiplies with two small dense matrices:
//     phases of the pairs = F * J + N * (phases of the boundary vertices) + sources.
// What remains are equations between boundary vertices ("separators"). They are eliminated the same way, block by
// block, in a few levels. Leaves with equal matrices share them, and four such leaves form a stack that is processed
// side by side in the four lanes of a packet.

#include "DomainKernels.hpp"
#include "DomainNetwork.hpp"

#include <array>
#include <map>
#include <memory>
#include <vector>

namespace JoSIM::domains {

enum MemberKind { PlainJunction, PlainCapacitor, PlainResistor, FarLine, ShortLine, OffsetJunction, memberKinds };
constexpr unsigned rowFlag[memberKinds] = {Junction, Capacitor, Resistor, Line, NearLine, Junction | Shifted};
constexpr bool is_junction(int kind) { return kind == PlainJunction || kind == OffsetJunction; }
constexpr bool is_line(int kind) { return kind == FarLine || kind == ShortLine; }

// A branch as part of a domain, with its coefficients ready for the time loop.
struct Member { int kind, pair; bool driven; double k[3], critical, a, b, offset, advance, subgap; };
struct Domain {
    int n = 0, inner = 0, s = 0;                  // pairs, inner vertices, boundary vertices
    std::vector<Member> members;
    std::vector<real> inverse, share, schur;      // inner vertices per injected current, and per boundary phase; what the boundary sees
    std::vector<double> F, N;                     // by column
    // Phase of a vertex (inner ones first, then the boundary; -1 is ground) per current through a pair, and per boundary phase.
    real response(int v, int positive, int negative) const {
        if (v < 0 || v >= inner) { return 0; }
        const auto at = [&](int c) { return c >= 0 && c < inner ? inverse[v * inner + c] : 0; };
        return at(positive) - at(negative);
    }
    real follows(int v, int boundary) const { return v < 0 ? 0 : v < inner ? share[v * s + boundary] : v - inner == boundary ? 1 : 0; }
};
struct Leaf { std::vector<int> stamps, inner, boundary, pairs, branches; int domain = -1; };

// Where the branches of a domain are in the streams of its group, in packets. lane -1: in every lane.
struct Place { int row = -1, lane = -1, state = -1, drive = -1, port = -1; bool folded = false; };
struct Layout {
    int R = 0, state = 0, ports = 0;
    double alarm = 0;                             // squared motion up to which no junction can have reached a limit
    std::vector<Run> runs;
    std::vector<double> coef, limits;
    std::vector<Check> checks;
    std::vector<NearRow> near;
    std::vector<int> rings;                       // states that hold four past phases
    std::vector<int> past;                        // other states that repeat when nothing moves: the past phase of a resistor or line, and what a line sends next
    std::vector<Place> place;                     // per member
};
struct GroupPlan {
    int domain; bool stack;
    std::vector<int> leaves;
    bool keep = false;                            // branches keep their J
    double cost = 0;                              // rough cycles per step
    const Layout* layout = nullptr;
    std::array<int, 3> key() const { return {domain, stack, keep}; }
};
struct UpperBlock { std::vector<int> unknowns, boundary; std::vector<double> F, N; };

struct Plan {
    double weight = 0;
    std::vector<Leaf> leaves;
    std::vector<std::unique_ptr<Domain>> domains; // not copied: groups point into `layouts`
    std::vector<UpperBlock> uppers;               // in the order of elimination
    std::vector<int> upperOf, innerOf, seenBy;    // per vertex: its upper block; the leaf it is inside of; a leaf that touches it
    std::vector<int> leafOfPair;
    std::map<std::array<int, 3>, Layout> layouts;
    std::vector<GroupPlan> groups;                // with one-step lines first, then with other lines, then the rest
    int near = 0, withLines = 0;                  // number of groups up to the end of the first and second kind
    int separators = 0, levels = 0, stacks = 0;
    double estimate() const;                      // rough cycles per step; only ranks plans of the same circuit
};
// The best of several plans. It depends on nothing but the circuit, because another plan rounds differently.
Plan make_plan(const Network& net);
// Let the branches of a group keep their J, for a recorded value. That changes where things are stored, but no result.
void keep_currents(Plan& plan, int group);

} // namespace JoSIM::domains
#endif // JOSIM_DOMAIN_PLAN_HPP
