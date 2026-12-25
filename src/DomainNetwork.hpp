// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSIM_DOMAIN_NETWORK_HPP
#define JOSIM_DOMAIN_NETWORK_HPP

// The circuit as the domain engine sees it. The unknowns are phases: one per vertex, where nodes joined by ideal
// sources or zero impedances share a vertex. Every device with a memory or a nonlinearity is a branch that carries
//     current = Y * phase - J,
// where Y belongs to the step size and J follows from the past and from the sources. Inductors have no memory in
// phase mode; they are part of the constant matrix between the vertices.

#include "DoubleDouble.hpp"
#include "JoSIM/Matrix.hpp"

#include <cstdint>
#include <limits>
#include <map>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace JoSIM::domains {

// Set-up arithmetic; what the time loop uses is rounded to double once, at the end. Double is not enough for it: a part
// of the circuit that only a large resistor connects to ground costs as many digits as the conductances differ by.
// Where long double has the digits of an x87 register it is the faster choice. Elsewhere it is no better than double,
// or emulated.
using real = std::conditional_t<std::numeric_limits<long double>::digits == 64, long double, DoubleDouble>;

// Thrown while setting up when a circuit needs one of the other solvers.
struct NotCovered { std::string reason; };

// What a source contributes to the equations: its value, the phase its voltage adds up to, or the rate of its voltage.
enum class SignalKind { Value, Phase, Rate };
struct Signal { int source; SignalKind kind; };
struct Term { int signal; real factor; };
using Terms = std::vector<Term>;

enum class SourceType : char { Unused, Current, Voltage, Phase };
enum class BranchKind { Junction, Capacitor, Resistor, Line };

struct Branch {
    BranchKind kind = BranchKind::Resistor;
    int positive = -1, negative = -1;            // vertices; -1 is ground
    real Y = 0;
    real c1 = 0, c2 = 0;                         // capacitance: weights of the last two voltages in J
    double critical = 0, offset = 0;             // junction: critical current and phase offset
    // Junction: voltages, times one BDF2 step, at which its conductance changes: where the gap transition begins, and
    // where the normal state does. In these two regions it passes extra * voltage + shift more than Y accounts for,
    // the shift in the direction of the voltage, and its thermal noise has another amplitude.
    double subgap = std::numeric_limits<double>::infinity(), normal = subgap;
    struct Region { double extra = 0, shift = 0, amplitude = 0; };
    Region beyond[2];
    int noise = -1;                              // junction: its entry in Network::noise
    int port = -1;                               // line: 2 * line + side
    real lineY = 0;                              // line: its own part of Y, without resistors merged into the branch
    Terms phaseOffset;                           // phase of the sources between the vertices and the device
    Terms current;                               // source current inside the branch: a resistor to a voltage source
    bool noisy = false;                          // carries thermal noise
    // An inductor in series that nobody else sees is folded in: device phase = a * pair phase + b * J, and the
    // branch then passes a * J to its pair.
    real a = 1, b = 0;
    int pair = -1;
};

// Branches with the same two terminals share one row of the equations.
struct Pair { int positive, negative; std::vector<int> branches; };

// A dense symmetric contribution to the constant matrix: a pair, or a group of coupled inductors.
struct Stamp { std::vector<int> vertices; std::vector<real> matrix; int pair = -1; };

// A recorded value is a sum of vertex phases, of quantities inside branches, and of sources. The network does not know
// what is recorded, so that recording more or less never changes the waveforms, not even in the last digit.
struct BranchWeights { double phase = 0, past = 0, J = 0, rate1 = 0, rate2 = 0, wave = 0; };
struct Observation {
    struct Inside { int branch; BranchWeights weights; };
    std::map<int, real> vertices;
    std::vector<Inside> inside;
    Terms sources, noise;                        // noise: terms refer to Network::noise
};

// Thermal noise is a straight line between normal numbers drawn at the ticks of a clock.
struct NoiseClock {
    double delay = 0, begin = 0, end = 0, interval = 0, scale = 1;
    bool operator==(const NoiseClock& o) const { return delay == o.delay && begin == o.begin && end == o.end && interval == o.interval && scale == o.scale; }
};
struct NoiseSource { double from, to, amplitude; int branch; double gain; }; // adds gain * amplitude * line to the J of a branch

struct Network {
    int vertices = 0;
    std::vector<Branch> branches;
    std::vector<Pair> pairs;
    std::vector<Stamp> stamps;
    std::vector<Terms> injected;                 // source current into each vertex
    std::vector<char> isCurrent;                 // vertex stands for the current of a strongly coupled inductor
    std::vector<Signal> signals;
    std::vector<SourceType> sourceType;
    std::vector<int64_t> lineDelay;              // in steps
    std::vector<NoiseSource> noise;              // in the order in which the devices draw their numbers
    NoiseClock clock;
};

struct Reduced { Network network; std::vector<Observation> observed; }; // observed: one per requested column
// Reduce a circuit in phase mode at step size h. fromRest: the run starts from zero without settling first.
Reduced reduce(const Matrix& matrix, double h, bool fromRest, const std::vector<int64_t>& columns);

// Inverse of a symmetric matrix in place, by rows; false if it is singular.
bool invert(int n, std::vector<real>& a);

} // namespace JoSIM::domains
#endif // JOSIM_DOMAIN_NETWORK_HPP
