// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

// The domain solver on random circuits, against the reference path. Not part of the default build or of ctest:
//
//   cmake --build build/dev --target josim-domain-fuzz
//   build/dev/test/josim-domain-fuzz --count 2000 --jobs 8
//
// --help lists the options. With the same C++ standard library, a seed always gives the same circuit. A circuit fails
// when some value is off by more than 1e-8 of its peak, and by much more than in any of 20 runs of the reference path
// with all element values changed by up to 1e-10 of themselves. For timesteps below 25 fs, which JoSIM chooses itself
// when a junction moves fast, the first limit is higher: voltages and capacitor currents follow from differences of
// phases, and the shorter the step, the more their rounding errors matter.
//
// A circuit that fails is written to a file. --shrink FILE leaves out of it whatever the failure does not need. About
// one circuit in 40,000 fails although nothing is wrong, by a small margin and with a timestep of a few femtoseconds.

#include <JoSIM/Input.hpp>
#include <JoSIM/Matrix.hpp>
#include <JoSIM/Simulation.hpp>
#include <JoSIM/Transient.hpp>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <csignal>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <optional>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <poll.h>
#include <sys/wait.h>
#include <unistd.h>

using namespace JoSIM;

namespace {

constexpr double tolerance = 1e-8;   // error, as a share of the peak, that always passes
constexpr double shortStep = 25e-15; // below this timestep it grows with the inverse square of the step
constexpr double change = 1e-10;     // of all values, which the reference path must be more robust against ...
constexpr double margin = 3;         // ... by this factor
constexpr int attempts = 20;         // Errors can jump when a junction reaches the edge of its gap a step earlier or later.

struct Settings {
    uint64_t first = 1, count = 1000;
    size_t jobs = 1;
    double limit = 5, rest = 1e-12;
    bool lowGaps = false, large = false, everything = false, recording = false, blocks = false, verbose = false;
    std::string keep = ".", shrink;
} settings;

void print_usage() {
    std::cout << "josim-domain-fuzz [options]: the domain solver on random circuits, against the reference path\n"
                 "  --first N        first seed (1)\n"
                 "  --count N        number of circuits (1000)\n"
                 "  --jobs N         circuits at a time (1)\n"
                 "  --limit SECONDS  leave out circuits that take longer (5)\n"
                 "  --low-gaps       junctions that cross their gap again and again\n"
                 "  --large          some hundred nodes instead of about ten\n"
                 "  --everything     compare every node and device instead of a few\n"
                 "  --rest X         restTolerance of the solver (1e-12); 0 keeps all domains awake\n"
                 "  --blocks         check the previous solver instead\n"
                 "  --recording      check instead that what is recorded, and for how long, changes no bit of the values\n"
                 "  --keep DIR       where to write failing circuits (.)\n"
                 "  --verbose        a line for every circuit\n"
                 "  --shrink FILE    simplify a failing circuit; the other options must be those of the run that found it\n";
}

// Files for JoSIM. It looks for custom waveforms next to the circuit.
const std::filesystem::path scratch = std::filesystem::temp_directory_path() / ("josim-domain-fuzz-" + std::to_string(getpid()));
constexpr const char* waveFile = "domain-fuzz-wave.txt";
void write_wave(const std::filesystem::path& directory) { std::ofstream(directory / waveFile) << "0 0.2 0.7 1.0 0.4 -0.3 -0.8 -0.2 0.1 0\n"; }

// ---------------------------------------------------------------------------------------------------- random circuits

// Differences between two runs of a circuit that must not matter to it.
struct Recording {
    bool everything = false; // every node and device instead of a few
    double length = 1;       // of the run, as a share of the usual one
    int from = 0, every = 1; // steps that are printed
    bool neededOnly = false; // keep only the steps that the output needs
};

class Generator {
    using Names = std::vector<std::string>;
    struct Cell { std::string name; int ports; Names devices, nodes; };
    using Instances = std::vector<std::pair<std::string, const Cell*>>;

    const uint64_t seed;
    std::mt19937_64 random;
    std::ostringstream out;
    double h = 0, stop = 0; // ps
    bool customWaves = false;
    int label = 0;
    Names models;

    double uniform(double a, double b) { return std::uniform_real_distribution<double>(a, b)(random); }
    double logarithmic(double a, double b) { return std::exp(uniform(std::log(a), std::log(b))); }
    int whole(int a, int b) { return std::uniform_int_distribution<int>(a, b)(random); }
    bool chance(double p) { return uniform(0, 1) < p; }
    template <class T> const T& pick(const std::vector<T>& v) { return v[static_cast<size_t>(whole(0, static_cast<int>(v.size()) - 1))]; }

    static std::string number(double x, const char* unit = "") {
        char text[64];
        std::snprintf(text, sizeof text, "%.6g%s", x, unit);
        return text;
    }
    std::string next(char kind) { return std::string(1, kind) + std::to_string(++label); } // name of a new device or node
    std::string temperature() {
        if (!chance(0.12)) { return ""; }
        return " TEMP=" + number(chance(0.3) ? 0 : uniform(1, 10));
    }

    // A waveform. The amplitude is in thousandths of the unit of the source.
    std::string function(double amplitude) {
        const double a = chance(0.15) ? 0 : amplitude * uniform(-1, 1), b = amplitude * uniform(-1, 1);
        const auto start = [&](double zero) { return number(chance(zero) ? 0 : a, "m"); };
        switch (whole(0, 9)) {
            case 0:
            case 1: return "DC " + number(a, "m");
            case 2:
            case 3: { // straight lines, some of them level
                std::string text = "PWL(0 " + start(0.7);
                double t = 0;
                for (int k = whole(1, 5); k--;) {
                    t += uniform(0.02, 0.4) * stop;
                    const auto value = number(amplitude * uniform(-1, 1), "m");
                    text += " " + number(t, "P") + " " + value;
                    if (chance(0.4)) {
                        t += uniform(0.05, 0.3) * stop;
                        text += " " + number(t, "P") + " " + value;
                    }
                }
                return text + ")";
            }
            case 4: { // steps
                std::string text = "PWS(0 " + start(0.7);
                double t = 0;
                for (int k = whole(1, 4); k--;) {
                    t += uniform(0.05, 0.4) * stop;
                    text += " " + number(t, "P") + " " + number(amplitude * uniform(-1, 1), "m");
                }
                return text + ")";
            }
            case 5:
            case 6: {
                const double rise = uniform(0.5, 8) * h, fall = uniform(0.5, 8) * h, width = uniform(1, 30) * h;
                const double period = (rise + fall + width) * uniform(1.1, 4), delay = uniform(0, 0.4) * stop;
                return "PULSE(" + start(0.6) + " " + number(b, "m") + " " + number(delay, "P") + " " + number(rise, "P") + " "
                       + number(fall, "P") + " " + number(width, "P") + " " + number(period, "P") + ")";
            }
            case 7: {
                const std::string cycles = chance(0.3) ? " " + std::to_string(whole(1, 4)) : "";
                const double delay = chance(0.5) ? 0 : uniform(0, 0.5) * stop, frequency = uniform(1, 12) / stop * 1000;
                return "SIN(" + start(0.6) + " " + number(b, "m") + " " + number(frequency, "G") + " " + number(delay, "P") + " 0 0" + cycles + ")";
            }
            case 8: {
                const double fall = uniform(0.02, 0.3) * stop, end = uniform(0.35, 0.8) * stop;
                const double rise = uniform(0.02, 0.3) * stop, begin = uniform(0, 0.3) * stop;
                return "EXP(" + start(0.6) + " " + number(b, "m") + " " + number(begin, "P") + " " + number(rise, "P") + " " + number(end, "P") + " "
                       + number(fall, "P") + ")";
            }
            default: {
                if (!customWaves) { return "DC " + number(a, "m"); }
                const int repeated = whole(0, 1);
                const double delay = chance(0.5) ? 0 : uniform(0, 0.3) * stop;
                const int interpolation = whole(0, 2);
                const double interval = uniform(2, 20) * h;
                return std::string("CUS(") + waveFile + " " + number(interval, "P") + " " + number(b * 1e-3) + " " + std::to_string(interpolation) + " "
                       + number(delay, "P") + " " + std::to_string(repeated) + ")";
            }
        }
    }

    void junction(const std::string& a, const std::string& b, Names& devices) {
        const auto name = next('B');
        out << name << " " << a << " " << b << " " << pick(models) << " AREA=" << number(uniform(0.5, 3)) << temperature() << "\n";
        devices.push_back(name);
    }
    void inductor(const std::string& a, const std::string& b, double least, double most, Names& devices) {
        const auto name = next('L');
        out << name << " " << a << " " << b << " " << number(logarithmic(least, most), "P") << "\n";
        devices.push_back(name);
    }
    void resistor(const std::string& a, const std::string& b, double least, double most, Names& devices) {
        const auto name = next('R');
        out << name << " " << a << " " << b << " " << number(logarithmic(least, most)) << temperature() << "\n";
        devices.push_back(name);
    }
    void capacitor(const std::string& a, const std::string& b, double least, double most, Names& devices) {
        const auto name = next('C');
        out << name << " " << a << " " << b << " " << number(logarithmic(least, most), "P") << "\n";
        devices.push_back(name);
    }
    void element(const std::string& a, const std::string& b, Names& devices, Names& coils) {
        switch (whole(0, 9)) {
            case 0:
            case 1:
            case 2: junction(a, b, devices); break;
            case 3:
            case 4:
            case 5: inductor(a, b, 0.3, 20, devices); coils.push_back(devices.back()); break;
            case 6:
            case 7: resistor(a, b, 0.3, 200, devices); break;
            case 8: capacitor(a, b, 0.005, 0.5, devices); break;
            default: { // something behind a small inductor
                const auto name = next('L'), middle = next('s');
                out << name << " " << a << " " << middle << " " << number(logarithmic(0.1, 5), "P") << "\n";
                devices.push_back(name);
                if (chance(0.2)) { junction(middle, b, devices); }
                else if (chance(0.7)) { resistor(middle, b, 1, 50, devices); }
                else { capacitor(middle, b, 0.01, 0.5, devices); }
            }
        }
    }

    // A network over some nodes. A tree connects all of them to ground; `extra` further elements per node close loops.
    void network(const Names& nodes, double extra, Names& devices, Names& coils) {
        const bool large = settings.large;
        Names done{"0"}, order = nodes;
        std::shuffle(order.begin(), order.end(), random);
        std::vector<std::pair<std::string, std::string>> pairs;
        const auto nearby = [&]() -> const std::string& {
            return large && done.size() > 12 && chance(0.95) ? done[done.size() - 1 - static_cast<size_t>(whole(0, 9))] : pick(done);
        };
        for (const auto& node : order) {
            const auto to = chance(large ? 0.15 : 0.35) ? done[0] : nearby();
            pairs.push_back({node, to});
            element(node, to, devices, coils);
            done.push_back(node);
            if (large && chance(0.7)) { element(node, "0", devices, coils); }
        }
        for (int k = static_cast<int>(extra * static_cast<double>(nodes.size()) + 0.5); k--;) {
            if (chance(0.35)) { // parallel to an element, either way round
                const auto [a, b] = pick(pairs);
                if (chance(0.5)) { element(a, b, devices, coils); } else { element(b, a, devices, coils); }
                continue;
            }
            const int at = whole(0, static_cast<int>(done.size()) - 1);
            const auto a = done[static_cast<size_t>(at)];
            const auto b = large && chance(0.95) ? done[static_cast<size_t>(std::max(0, at - whole(1, 12)))] : pick(done);
            if (a == b) { continue; }
            pairs.push_back({a, b});
            element(a, b, devices, coils);
        }
    }

    void couplings(const Names& coils, int count) {
        if (coils.size() < 2) { return; }
        std::map<std::string, int> used;
        std::map<std::pair<std::string, std::string>, bool> coupled;
        while (count--) {
            auto a = pick(coils), b = pick(coils);
            if (a == b) { continue; }
            if (a > b) { std::swap(a, b); }
            if (coupled[{a, b}] || used[a] > 2 || used[b] > 2) { continue; }
            coupled[{a, b}] = true;
            ++used[a];
            ++used[b];
            out << next('K') << " " << a << " " << b << " " << number(uniform(-0.3, 0.3)) << "\n";
        }
    }
    // One coil that is coupled to very many others.
    void crowded_coil(const Names& nodes, Names& devices) {
        const auto coil = next('L'), end = next('h');
        out << coil << " " << pick(nodes) << " " << end << " 40P\n" << next('R') << " " << end << " 0 20\n";
        for (int k = whole(8, 16); k--;) {
            const auto other = next('L'), its_end = next('h');
            out << other << " " << pick(nodes) << " " << its_end << " " << number(uniform(2, 6), "P") << "\n"
                << next('R') << " " << its_end << " 0 " << number(uniform(2, 40)) << "\n"
                << next('K') << " " << coil << " " << other << " " << number(uniform(-0.2, 0.2)) << "\n";
            devices.push_back(other);
        }
        devices.push_back(coil);
    }

    void choose_models() {
        struct Model { const char *name, *parameters; };
        const std::vector<Model> usual{
            {"ja", "rtype=1, vg=2.8m, delv=0.1m, icrit=0.1m, cap=0.07p, r0=160, rn=16"},
            {"jb", "rtype=1, vg=2.6m, delv=0.05m, icrit=0.05m, cap=0.04p, r0=300, rn=20"},
            {"jc", "rtype=0, icrit=0.1m, cap=0.05p, rn=8"},
            {"jd", "rtype=0, icrit=0.08m, cap=0, rn=6"},
            {"je", "rtype=1, vg=2.8m, delv=0.1m, icrit=0.1m, cap=0.07p, r0=160, rn=16, phi=3.14159265"},
            {"jf", "rtype=0, icrit=0.1m, cap=0.03p, rn=10, phi=0.7"},
            {"jg", "rtype=0, icrit=0.1m, cap=0.05p, rn=9, cpr={0.8}"},
            {"jh", "rtype=0, icrit=0.1m, cap=0.05p, rn=9, cpr={0.9, 0.1}"}}; // not covered by the domain solver
        const std::vector<Model> lowGaps{
            {"ga", "rtype=1, vg=0.35m, delv=0.1m, icrit=0.1m, cap=0.07p, r0=160, rn=16"},
            {"gb", "rtype=1, vg=0.8m, delv=0.05m, icrit=0.05m, cap=0.04p, r0=300, rn=20"},
            {"gc", "rtype=1, vg=0.2m, delv=0.3m, icrit=0.1m, cap=0.05p, r0=30, rn=8"},
            {"gd", "rtype=1, vg=0.5m, delv=0.02m, icrit=0.08m, cap=0.01p, r0=60, rn=6"},
            {"ge", "rtype=1, vg=0.4m, delv=0.1m, icrit=0.1m, cap=0.07p, r0=160, rn=16, phi=3.14159265"},
            {"jc", "rtype=0, icrit=0.1m, cap=0.05p, rn=8"},
            {"ja", "rtype=1, vg=2.8m, delv=0.1m, icrit=0.1m, cap=0.07p, r0=160, rn=16"},
            {"gf", "rtype=1, vg=0.3m, delv=0.1m, icrit=0.1m, cap=0.07p, r0=10, rn=16"}};
        const auto& all = settings.lowGaps ? lowGaps : usual;
        const bool simple = chance(0.6);
        for (int k = simple ? whole(1, 2) : whole(2, 5); k--;) {
            const auto& model = all[static_cast<size_t>(simple ? whole(0, 2) : chance(0.04) ? 7 : whole(0, 6))];
            if (std::find(models.begin(), models.end(), model.name) != models.end()) { continue; }
            models.push_back(model.name);
            out << ".model " << model.name << " jj(" << model.parameters << ")\n";
        }
    }

    std::vector<Cell> make_cells() {
        std::vector<Cell> cells;
        for (int k = whole(0, 2); k >= 0; --k) {
            Cell cell{"cell" + std::to_string(k), whole(1, 3), {}, {}};
            Names nodes, coils;
            for (int p = 0; p < cell.ports; ++p) { nodes.push_back("p" + std::to_string(p)); }
            for (int n = whole(0, 6); n > 0; --n) { cell.nodes.push_back("n" + std::to_string(n)); }
            out << ".subckt " << cell.name;
            for (const auto& port : nodes) { out << " " << port; }
            out << "\n";
            nodes.insert(nodes.end(), cell.nodes.begin(), cell.nodes.end());
            network(nodes, uniform(0.2, 1.2), cell.devices, coils);
            if (chance(0.3)) { couplings(coils, whole(1, 3)); }
            out << ".ends\n";
            cells.push_back(std::move(cell));
        }
        return cells;
    }
    // Copies of every cell, in a row or anywhere.
    Instances place(const std::vector<Cell>& cells, Names& nodes) {
        Instances instances;
        for (const auto& cell : cells) {
            const bool row = chance(0.5);
            std::string last = pick(nodes);
            for (int n = settings.large ? whole(4, 40) : chance(0.4) ? whole(4, 9) : whole(1, 3); n > 0; --n) {
                const auto name = next('X');
                out << name << " " << cell.name;
                for (int p = 0; p < cell.ports; ++p) {
                    std::string at;
                    if (row && p == 0) { at = last; }
                    else if (row && p == 1) { at = last = next('c'); }
                    else if (chance(0.5)) { at = next('c'); }
                    else { at = pick(nodes); }
                    if (at[0] == 'c') { nodes.push_back(at); }
                    out << " " << at;
                }
                out << "\n";
                instances.push_back({name, &cell});
            }
        }
        return instances;
    }

    void source(Names& nodes, Names& devices, Names& coils) {
        const std::string at = pick(nodes);
        // A source between a node of its own and `to`, and what connects it to the circuit.
        const auto behind = [&](char kind, double amplitude, char link) {
            const auto name = next(kind), inner = next('v'), other = next(link);
            out << name << " " << inner << " 0 " << function(amplitude) << "\n" << other << " " << inner << " " << at << " ";
            if (link == 'R') { out << number(logarithmic(3, 100)) << temperature() << "\n"; }
            else { out << number(logarithmic(2, 30), "P") << "\n"; }
            devices.insert(devices.end(), {name, other});
            nodes.push_back(inner);
        };
        switch (whole(0, 9)) {
            case 0:
            case 1:
            case 2: behind('V', 3, 'R'); break;
            case 3:
            case 4:
            case 5: {
                const auto name = next('I');
                const bool up = chance(0.7);
                const auto to = chance(0.8) ? std::string("0") : pick(nodes);
                out << name << " " << (up ? to : at) << " " << (up ? at : to) << " " << function(0.15) << "\n";
                devices.push_back(name);
                break;
            }
            case 6: behind('P', 4000, 'L'); break;
            case 7: { // in series with an element
                const auto name = next('V'), inner = next('v');
                out << name << " " << inner << " " << at << " " << (chance(0.5) ? "DC 0" : function(0.3)) << "\n";
                devices.push_back(name);
                element(inner, chance(0.5) ? std::string("0") : pick(nodes), devices, coils);
                nodes.push_back(inner);
                break;
            }
            case 8: behind('V', 0.4, 'L'); break;
            default: { // a short, of either kind
                const auto name = next(chance(0.5) ? 'R' : 'V'), inner = next('v');
                out << name << " " << inner << " " << at << (name[0] == 'R' ? " 0 TEMP=0" : " DC 0") << "\n";
                devices.push_back(name);
                element(inner, "0", devices, coils);
                nodes.push_back(inner);
            }
        }
    }

    // Transmission lines, many of them one step long.
    void lines(Names& nodes, Names& devices) {
        const bool same = chance(0.5);
        const double usual = chance(0.3) ? 1 : whole(2, 30);
        for (int k = whole(1, 5); k--;) {
            const auto name = next('T'), a = pick(nodes);
            auto b = pick(nodes);
            if (a == b) {
                b = next('t');
                nodes.push_back(b);
                Names coils;
                element(b, "0", devices, coils);
            }
            const auto ground = [&] { return chance(0.85) ? std::string("0") : pick(nodes); };
            const auto groundA = ground(), groundB = ground();
            const double impedance = logarithmic(1, 60), steps = same ? usual : chance(0.3) ? 1 : whole(2, 30);
            const double delay = steps * h * (chance(0.8) ? 1 : uniform(0.97, 1.03));
            out << name << " " << a << " " << groundA << " " << b << " " << groundB << " Z0=" << number(impedance) << " TD=" << number(delay, "P") << "\n";
            devices.push_back(name);
        }
    }

    void requests(const Names& nodes, const Names& devices, const Instances& instances, bool everything) {
        const bool large = settings.large;
        const auto request = [&](const char* kind, const std::string& of) { out << ".print " << kind << "(" << of << ")\n"; };
        const char *ofNode[] = {"V", "P"}, *ofDevice[] = {"V", "I", "P"};
        for (int k = whole(1, large ? 30 : 8); k--;) {
            const auto a = pick(nodes), b = pick(nodes);
            const bool between = chance(0.2) && a != b;
            request(ofNode[whole(0, 1)], between ? a + "," + b : a);
        }
        for (int k = whole(1, large ? 40 : 10); k--;) {
            const auto device = pick(devices);
            request(ofDevice[device[0] == 'I' ? 1 : whole(0, 2)], device);
        }
        for (int k = instances.empty() ? 0 : whole(0, 8); k--;) {
            const auto& [name, cell] = pick(instances);
            const bool node = !cell->nodes.empty() && chance(0.4);
            const auto inner = pick(node ? cell->nodes : cell->devices);
            request(node ? ofNode[whole(0, 1)] : ofDevice[whole(0, 2)], inner + "." + name);
        }
        if (!everything) { return; }
        for (const auto& node : nodes) { for (const auto* kind : ofNode) { request(kind, node); } }
        for (const auto& device : devices) { for (const auto* kind : ofDevice) { if (device[0] != 'I' || *kind == 'I') { request(kind, device); } } }
        for (const auto& [name, cell] : instances) {
            for (const auto& node : cell->nodes) { request("P", node + "." + name); }
            for (const auto& device : cell->devices) { for (const auto* kind : ofDevice) { request(kind, device + "." + name); } }
        }
    }

  public:
    explicit Generator(uint64_t number) : seed(number), random(number * 0x9e3779b97f4a7c15ULL + 12345) {}

    std::string circuit(const Recording& recording) {
        out << "* Random circuit " << seed << "\n";
        h = pick(std::vector<double>{0.025, 0.05, 0.1, 0.1, 0.2, 0.25});
        const int steps = whole(150, 900);
        stop = h * steps;
        customWaves = chance(0.2);
        const bool noisy = chance(0.3);
        choose_models();
        const auto cells = make_cells();
        Names nodes, devices, coils;
        for (int n = settings.large ? whole(60, 400) : whole(2, 12); n > 0; --n) { nodes.push_back("m" + std::to_string(n)); }
        network(nodes, uniform(0.1, 0.8), devices, coils);
        const auto instances = place(cells, nodes);
        for (int k = settings.large ? whole(3, 25) : whole(1, 5); k--;) { source(nodes, devices, coils); }
        if (chance(0.35)) { lines(nodes, devices); }
        if (chance(0.25)) { couplings(coils, whole(1, settings.large ? 40 : 4)); }
        if (chance(0.12)) { crowded_coil(nodes, devices); }
        if (noisy) {
            const double kelvin = uniform(0.5, 8), bandwidth = 1 / (3 * h * uniform(0.3, 12)) * 1000;
            out << ".temp " << number(kelvin) << "\n.neb " << number(bandwidth, "G") << "\n";
        }
        out << ".option seed=" << seed % 1000003 + 1 << "\n";
        const double end = recording.length == 1 ? stop : h * std::round(recording.length * steps);
        out << ".tran " << number(recording.every * h, "P") << " " << number(end, "P") << " " << number(recording.from * h, "P") << " " << number(h, "P")
            << (chance(0.7) ? " DST" : "") << "\n";
        requests(nodes, devices, instances, recording.everything);
        out << ".end\n";
        return out.str();
    }
};

// ----------------------------------------------------------------------------------------------------- running them

struct Column { std::vector<double> values; double floor; }; // floor: a peak below this is taken as this
struct Run {
    std::map<std::string, Column> columns; // by what was asked for
    std::vector<int64_t> steps;            // that the values belong to; empty: all from the first on
    double step = 0;
    SimulationStatistics statistics;
    std::string error;
};

Run run(const std::string& circuit, const std::function<void(SimulationOptions&)>& choose) {
    Run r;
    const auto file = (scratch / (std::to_string(getpid()) + ".cir")).string();
    std::ofstream(file) << circuit;
    try {
        Input input(AnalysisType::Phase, 0, true);
        input.parse_input(file);
        input.netlist.expand_maindesign(input.parameters);
        Transient::identify_simulation(input.controls, input.transSim, input.parameters);
        Matrix matrix;
        matrix.create_matrix(input);
        find_relevant_traces(input, matrix);
        SimulationOptions options;
        options.maxWorkers = 1;
        options.retainLineHistories = false;
        options.restTolerance = settings.rest;
        choose(options);
        std::vector<char> voltages(static_cast<size_t>(matrix.branchIndex), 0);
        for (const auto k : matrix.components.junctionIndices) { voltages[static_cast<size_t>(std::get<JJ>(matrix.components.devices[k]).variableIndex_)] = 1; }
        Simulation simulation(input, matrix, options);
        auto& results = simulation.results;
        r.step = input.transSim.tstep();
        r.steps = results.storedSteps;
        r.statistics = simulation.statistics();
        const auto keep = [&](const std::string& name, const std::optional<int64_t>& index) {
            if (!index) { return; }
            const double floor = *index < static_cast<int64_t>(matrix.nm.size()) ? 1e-2 : voltages[static_cast<size_t>(*index)] ? 1e-5 : 1e-6;
            r.columns[name] = {results.xVector[static_cast<size_t>(*index)].value(), floor};
            const auto before = results.phaseBefore.find(*index);
            if (before != results.phaseBefore.end()) { r.columns[name + " before the start"] = {{before->second[0], before->second[1]}, floor}; }
        };
        const auto keep_all = [&](const RelevantTrace& trace, const char* role) {
            auto name = trace.deviceLabel.value_or("?") + role;
            name.erase(std::remove(name.begin(), name.end(), '"'), name.end());
            keep(name + " 1", trace.index1);
            keep(name + " 2", trace.index2);
            keep(name, trace.variableIndex);
            if (trace.sourceIndex) { r.columns[name + " of the source"] = {results.sourceCurrents[static_cast<size_t>(*trace.sourceIndex)].value(), 1e-6}; }
        };
        for (const auto& trace : matrix.relevantTraces) {
            keep_all(trace, "");
            if (trace.subtract) { keep_all(*trace.subtract, " subtracted"); }
        }
    } catch (const std::exception& e) { r.error = *e.what() ? e.what() : "unknown"; }
    std::filesystem::remove(file);
    return r;
}
Run reference(const std::string& circuit) { return run(circuit, [](auto& o) { o.referenceMode = true; }); }
Run candidate(const std::string& circuit, bool neededOnly = false) {
    return run(circuit, [&](auto& o) { o.domains = !settings.blocks; o.outputSamplesOnly = neededOnly; });
}

struct Difference { double share = 0, error = 0, peak = 0; std::string at; }; // the largest error as a share of the peak
Difference compare(const Run& a, const Run& b) {
    constexpr double infinity = std::numeric_limits<double>::infinity();
    if (a.step != b.step) { return {infinity, 0, 0, "a timestep of " + std::to_string(b.step * 1e12) + " instead of " + std::to_string(a.step * 1e12) + " ps"}; }
    Difference worst;
    for (const auto& [name, x] : a.columns) {
        const auto found = b.columns.find(name);
        if (found == b.columns.end() || found->second.values.size() != x.values.size()) { return {infinity, 0, 0, name + " (missing, or of another length)"}; }
        const auto& y = found->second.values;
        double error = 0, peak = 0;
        for (size_t i = 0; i < y.size(); ++i) {
            peak = std::max(peak, std::abs(x.values[i]));
            error = std::max(error, std::isfinite(y[i]) ? std::abs(x.values[i] - y[i]) : infinity);
        }
        const double share = error / std::max(peak, x.floor);
        if (share > worst.share) { worst = {share, error, peak, name}; }
    }
    return worst;
}

// The same circuit with all element values changed by up to 1e-10 of themselves, and up to 1e-16 A into every node:
// where symmetry keeps a value at exactly zero, nothing else would show that it cannot stay there.
std::string perturbed(const std::string& circuit, uint64_t seed) {
    std::mt19937_64 random(seed);
    const auto up_to = [&](double size) { return size * std::uniform_real_distribution<double>(-1, 1)(random); };
    const auto nudge = [&](const std::string& value) {
        char *unit, text[64];
        const double x = std::strtod(value.c_str(), &unit);
        std::snprintf(text, sizeof text, "%.17g", x * (1 + up_to(change)));
        return std::string(text) + unit;
    };
    std::istringstream lines(circuit);
    std::ostringstream out;
    std::vector<std::string> nodes, outside; // of the subcircuit or of the main circuit
    int count = 0;
    const auto push = [&] {
        for (const auto& node : nodes) {
            char current[32];
            std::snprintf(current, sizeof current, "%.3g", up_to(1e-6 * change));
            out << "I" << 99000 + ++count << " 0 " << node << " DC " << current << "\n";
        }
        nodes.clear();
    };
    for (std::string line; std::getline(lines, line);) {
        const char kind = line.empty() ? '*' : line[0];
        if (line.rfind(".subckt", 0) == 0) { nodes.swap(outside); }
        if (line.rfind(".ends", 0) == 0) { push(); nodes.swap(outside); }
        if (line.rfind(".tran", 0) == 0) { push(); }
        std::istringstream text(line);
        std::vector<std::string> words;
        for (std::string word; text >> word;) { words.push_back(word); }
        if (std::strchr("RLCBTVIP", kind)) {
            for (size_t k = 1; k <= (kind == 'T' ? 4 : 2) && k < words.size(); ++k) {
                if (words[k] != "0" && std::find(nodes.begin(), nodes.end(), words[k]) == nodes.end()) { nodes.push_back(words[k]); }
            }
        }
        if (std::strchr("RLC", kind) && words.size() > 3) { words[3] = nudge(words[3]); }
        else if (kind == 'B' || kind == 'T') {
            const std::string key = kind == 'B' ? "AREA=" : "Z0=";
            const auto word = std::find_if(words.begin(), words.end(), [&](const std::string& w) { return w.rfind(key, 0) == 0; });
            if (word != words.end()) { *word = key + nudge(word->substr(key.size())); } else { words.push_back(key + nudge("1")); }
        } else { words = {line}; }
        for (size_t k = 0; k < words.size(); ++k) { out << (k ? " " : "") << words[k]; }
        out << "\n";
    }
    return out.str();
}
// How far such changes move the reference path, up to `enough`.
double sensitivity(const std::string& circuit, const Run& expected, double enough) {
    double most = 0;
    for (int seed = 1; seed <= attempts && most < enough; ++seed) {
        const auto moved = reference(perturbed(circuit, static_cast<uint64_t>(seed)));
        most = std::max(most, moved.error.empty() ? compare(expected, moved).share : std::numeric_limits<double>::infinity());
    }
    return most;
}

// -------------------------------------------------------------------------------------------------------- judging

enum class Verdict { Fine, Failed, Crashed, Late };
struct Report { // goes through a pipe
    Verdict verdict = Verdict::Fine;
    bool used = false, beyondGap = false;
    double error = 0, awake = 1;
    char outcome[160] = "", detail[600] = "";
};
template <size_t N> void note(char (&to)[N], const std::string& text) { std::snprintf(to, N, "%s", text.c_str()); }
std::string brief(double x) { char text[32]; std::snprintf(text, sizeof text, "%.2e", x); return text; }

void note_use(Report& report, const Run& r) {
    report.used = settings.blocks || r.statistics.domainsDeclined.empty();
    report.awake = r.statistics.awakeShare;
    report.beyondGap = r.statistics.gapSteps > 0;
    if (!report.used) { note(report.outcome, "not covered: " + r.statistics.domainsDeclined); }
}

Report check_accuracy(const std::string& circuit) {
    Report report;
    const auto expected = reference(circuit), actual = candidate(circuit);
    if (!expected.error.empty()) {
        note(report.outcome, actual.error.empty() ? "an error in the reference path only" : "an error with both solvers");
        note(report.detail, expected.error);
        return report;
    }
    if (!actual.error.empty()) {
        report.verdict = Verdict::Failed;
        note(report.detail, "an error, but not in the reference path: " + actual.error);
        return report;
    }
    note_use(report, actual);
    const auto difference = compare(expected, actual);
    report.error = difference.share;
    std::string detail = "error " + brief(difference.share) + " of the peak at " + difference.at + " (" + brief(difference.error) + " of " + brief(difference.peak) + "), step "
                         + brief(actual.step) + " s, " + std::to_string(actual.statistics.domainGroups) + " groups, " + std::to_string(static_cast<int>(100 * report.awake)) + " % awake";
    const double limit = tolerance * std::max(1.0, std::pow(shortStep / actual.step, 2));
    if (difference.share > limit) {
        const double needed = (difference.share - limit) / margin, own = sensitivity(circuit, expected, needed);
        detail += "; the reference path moves by " + brief(own) + (own < needed ? " at most" : "") + " when the values change by " + brief(change);
        if (own < needed) { report.verdict = Verdict::Failed; } else { note(report.outcome, "sensitive to tiny changes of the values, not judged"); }
    }
    note(report.detail, detail);
    return report;
}

// What is recorded, and for how long, must not change a bit of any value.
Report check_recording(uint64_t seed) {
    Report report;
    std::mt19937_64 random(seed);
    const double length = std::uniform_real_distribution<double>(0.3, 1.7)(random);
    const auto simulate = [&](const Recording& r) { return candidate(Generator(seed).circuit(r), r.neededOnly); };
    const auto usual = simulate({});
    if (!usual.error.empty()) { note(report.outcome, "an error"); note(report.detail, usual.error); return report; }
    note_use(report, usual);
    if (!report.used) { return report; }
    const std::pair<const char*, Recording> others[] = {
        {"with everything recorded", {true, 1, 0, 1, false}},
        {"with another length", {false, length, 0, 1, false}},
        {"with everything recorded, another length and only some steps kept", {true, 2 - length, 40, 7, true}}};
    for (const auto& [how, recording] : others) {
        const auto other = simulate(recording);
        const auto fail = [&](const std::string& what) { report.verdict = Verdict::Failed; note(report.detail, std::string(how) + ": " + what); return report; };
        if (!other.error.empty()) { return fail(other.error); }
        if (!settings.blocks && !other.statistics.domainsDeclined.empty()) { return fail("not covered: " + other.statistics.domainsDeclined); }
        if (other.step != usual.step) { // a longer run can meet a junction that moves too fast for the step
            if (recording.length == 1) { return fail("another timestep"); }
            note(report.outcome, "another length made JoSIM choose another timestep");
            continue;
        }
        for (const auto& [name, x] : usual.columns) {
            const auto found = other.columns.find(name);
            if (found == other.columns.end()) { return fail(name + " is missing"); }
            const auto& y = found->second.values;
            const bool all = other.steps.empty() || name.find(" before the start") != std::string::npos;
            for (size_t i = 0; i < y.size(); ++i) {
                const auto step = all ? i : static_cast<size_t>(other.steps[i]);
                if (step < x.values.size() && x.values[step] != y[i]) { return fail(name + " differs in step " + std::to_string(step) + " by " + brief(y[i] - x.values[step])); }
            }
        }
    }
    return report;
}

// Runs each circuit in a process of its own, because one may crash or never end.
class Pool {
    using Clock = std::chrono::steady_clock;
    struct Job { uint64_t seed; pid_t child; int pipe; Clock::time_point start; };
    std::vector<Job> jobs;

  public:
    size_t size() const { return jobs.size(); }
    void start(uint64_t seed, const std::function<Report()>& work) {
        int ends[2];
        if (pipe(ends) != 0) { throw std::runtime_error("No pipe"); }
        const pid_t child = fork();
        if (child < 0) { throw std::runtime_error("No process"); }
        if (child == 0) {
            std::ostringstream nowhere; // JoSIM's messages
            for (auto* stream : {&std::cout, &std::cerr, &std::clog}) { stream->rdbuf(nowhere.rdbuf()); }
            const Report report = work();
            _exit(write(ends[1], &report, sizeof report) == static_cast<ssize_t>(sizeof report) ? 0 : 1);
        }
        close(ends[1]);
        jobs.push_back({seed, child, ends[0], Clock::now()});
    }
    std::pair<uint64_t, Report> next() { // the next one that has finished, crashed or run out of time
        for (;;) {
            std::vector<pollfd> ends;
            for (const auto& job : jobs) { ends.push_back({job.pipe, POLLIN, 0}); }
            poll(ends.data(), ends.size(), 100);
            for (size_t k = 0; k < jobs.size(); ++k) {
                const bool late = !ends[k].revents && Clock::now() - jobs[k].start > std::chrono::duration<double>(settings.limit);
                if (!ends[k].revents && !late) { continue; }
                const Job job = jobs[k];
                jobs.erase(jobs.begin() + static_cast<std::ptrdiff_t>(k));
                Report report;
                if (late) {
                    kill(job.child, SIGKILL);
                    report.verdict = Verdict::Late;
                } else if (read(job.pipe, &report, sizeof report) != static_cast<ssize_t>(sizeof report)) {
                    report = Report{};
                    report.verdict = Verdict::Crashed;
                }
                close(job.pipe);
                waitpid(job.child, nullptr, 0);
                return {job.seed, report};
            }
        }
    }
};

// Leaves out lines and words as long as the same thing goes wrong.
int shrink(const std::string& file) {
    std::vector<std::string> lines;
    {
        std::ifstream f(file);
        for (std::string line; std::getline(f, line);) { lines.push_back(line); }
    }
    const auto text = [](const std::vector<std::string>& all) { std::string t; for (const auto& line : all) { t += line + "\n"; } return t; };
    const auto judge = [&](const std::vector<std::string>& all) {
        Pool pool;
        pool.start(0, [&] { return check_accuracy(text(all)); });
        return pool.next().second;
    };
    const auto verdict = judge(lines).verdict;
    if (verdict == Verdict::Fine) { std::cerr << file << " does not fail\n"; return 1; }
    const auto fails = [&](const std::vector<std::string>& all) {
        for (const auto& line : all) { // JoSIM crashes when a junction has no model
            std::istringstream words(line);
            std::string name, a, b, model;
            if (line[0] != 'B' || !(words >> name >> a >> b >> model)) { continue; }
            if (std::none_of(all.begin(), all.end(), [&](const std::string& l) { return l.rfind(".model " + model + " ", 0) == 0; })) { return false; }
        }
        return judge(all).verdict == verdict;
    };
    for (bool again = true; again;) {
        again = false;
        const auto attempt = [&](std::vector<std::string> fewer) { const bool same = fails(fewer); if (same) { lines = std::move(fewer); again = true; } return same; };
        for (size_t size = std::max<size_t>(1, lines.size() / 4); size > 0; size /= 2) {
            for (size_t k = 0; k < lines.size();) {
                auto fewer = lines;
                const auto from = fewer.begin() + static_cast<std::ptrdiff_t>(k);
                fewer.erase(from, from + static_cast<std::ptrdiff_t>(std::min(size, lines.size() - k)));
                if (!attempt(std::move(fewer))) { k += size; }
            }
        }
        for (size_t k = 0; k < lines.size(); ++k) {
            for (const char* word : {" TEMP=", " AREA=", " DST"}) {
                const auto at = lines[k].find(word);
                if (at == std::string::npos) { continue; }
                auto fewer = lines;
                fewer[k].erase(at, std::min(fewer[k].find(' ', at + 1), fewer[k].size()) - at);
                attempt(std::move(fewer));
            }
        }
    }
    const auto report = judge(lines);
    std::cout << text(lines) << "* " << (verdict == Verdict::Crashed ? "crashes" : verdict == Verdict::Late ? "does not end" : report.detail) << "\n";
    return 0;
}

int fuzz() {
    const auto last = settings.first + settings.count;
    std::map<std::string, size_t> outcomes;
    std::vector<double> errors;
    double asleep = 0;
    size_t used = 0, failed = 0;
    Pool pool;
    for (uint64_t seed = settings.first; seed < last || pool.size();) {
        if (seed < last && pool.size() < settings.jobs) {
            pool.start(seed, [&] { return settings.recording ? check_recording(seed) : check_accuracy(Generator(seed).circuit({settings.everything})); });
            ++seed;
            continue;
        }
        const auto [done, report] = pool.next();
        const char* const verdicts[] = {"fine", "FAILED", "CRASHED", "took too long"};
        const std::string verdict = verdicts[static_cast<int>(report.verdict)];
        const bool wrong = report.verdict == Verdict::Failed || report.verdict == Verdict::Crashed;
        if (wrong || settings.verbose) { std::cout << done << " " << verdict << (report.outcome[0] ? ", " : "") << report.outcome << (report.detail[0] ? ": " : "") << report.detail << std::endl; }
        if (wrong) {
            write_wave(settings.keep);
            std::ofstream(std::filesystem::path(settings.keep) / ("domain-fuzz-" + std::to_string(done) + ".cir")) << Generator(done).circuit({settings.everything});
            ++failed;
        }
        if (report.verdict != Verdict::Fine) { ++outcomes[verdict]; }
        if (report.outcome[0]) { ++outcomes[report.outcome]; }
        if (report.beyondGap) { ++outcomes["had a junction beyond its gap"]; }
        if (report.used) { ++used; asleep += 1 - report.awake; errors.push_back(report.error); }
    }
    std::cout << settings.count << " circuits, " << used << " of them with the " << (settings.blocks ? "previous" : "domain") << " solver";
    if (used) {
        std::sort(errors.begin(), errors.end());
        const auto quantile = [&](double share) { return brief(errors[std::min(errors.size() - 1, static_cast<size_t>(share * static_cast<double>(errors.size())))]); };
        std::cout << "; " << static_cast<int>(100 * asleep / static_cast<double>(used)) << " % of the groups at rest";
        if (!settings.recording) { std::cout << "\nerror: median " << quantile(0.5) << ", 90 % " << quantile(0.9) << ", 99 % " << quantile(0.99) << ", largest " << quantile(1); }
    }
    std::cout << "\n";
    for (const auto& [outcome, count] : outcomes) { std::cout << "  " << count << " " << outcome << "\n"; }
    return failed ? 1 : 0;
}

void parse(int argc, char** argv) {
    const std::map<std::string, bool*> switches{{"--low-gaps", &settings.lowGaps}, {"--large", &settings.large}, {"--everything", &settings.everything},
                                                {"--recording", &settings.recording}, {"--blocks", &settings.blocks}, {"--verbose", &settings.verbose}};
    for (int k = 1; k < argc; ++k) {
        const std::string option = argv[k];
        if (option == "--help") { print_usage(); std::exit(0); }
        if (const auto found = switches.find(option); found != switches.end()) { *found->second = true; continue; }
        if (k + 1 == argc) { throw std::invalid_argument("Unknown option or missing value: " + option); }
        const std::string value = argv[++k];
        if (option == "--first") { settings.first = std::stoull(value); }
        else if (option == "--count") { settings.count = std::stoull(value); }
        else if (option == "--jobs") { settings.jobs = std::max<size_t>(1, std::stoull(value)); }
        else if (option == "--limit") { settings.limit = std::stod(value); }
        else if (option == "--rest") { settings.rest = std::stod(value); }
        else if (option == "--keep") { settings.keep = value; }
        else if (option == "--shrink") { settings.shrink = value; }
        else { throw std::invalid_argument("Unknown option: " + option); }
    }
}

} // namespace

int main(int argc, char** argv) {
    int status = 2;
    try {
        parse(argc, argv);
        std::filesystem::create_directory(scratch);
        write_wave(scratch);
        status = settings.shrink.empty() ? fuzz() : shrink(settings.shrink);
    } catch (const std::exception& e) { std::cerr << "josim-domain-fuzz: " << e.what() << "\n"; }
    std::error_code ignored;
    std::filesystem::remove_all(scratch, ignored);
    return status;
}
