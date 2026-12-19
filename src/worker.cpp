// SPDX-License-Identifier: MIT
// Persistent single-trial JoSIM worker for the local qCS process pool.
// Only immutable parsed input / symbolic structure survive between requests.
#include "JoSIM/Input.hpp"
#include "JoSIM/Matrix.hpp"
#include "JoSIM/Output.hpp"
#include "JoSIM/PhaseEvents.hpp"
#include "JoSIM/Rng.hpp"
#include "JoSIM/Simulation.hpp"
#include "JoSIM/SymbolicCache.hpp"
#include "JoSIM/Transient.hpp"
#include "JemallocConf.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <deque>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <regex>
#include <stdexcept>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif
using namespace JoSIM;
namespace {
constexpr uint64_t limit=16*1024*1024;
struct ConfigurationError:std::runtime_error { using std::runtime_error::runtime_error; };
void read_bytes(void* data,size_t size) {
    if(std::fread(data,1,size,stdin)!=size) { throw std::runtime_error("Truncated worker request"); }
}
uint64_t read_u64() {
    unsigned char data[8];read_bytes(data,8);uint64_t value=0;
    for(size_t k=0;k<8;++k) { value|=uint64_t(data[k])<<(8*k); }return value;
}
std::string read_string() {
    const auto size=read_u64();if(size>limit) { throw std::runtime_error("Oversized worker string"); }
    std::string value(size,'\0');if(size) { read_bytes(value.data(),size); }return value;
}
double read_double() { const auto value=read_u64();double result;std::memcpy(&result,&value,8);return result; }
void write_u64(uint64_t value) {
    unsigned char data[8];for(size_t k=0;k<8;++k) { data[k]=static_cast<unsigned char>(value>>(8*k)); }
    std::fwrite(data,1,8,stdout);
}
void write_string(const std::string& value) { write_u64(value.size());std::fwrite(value.data(),1,value.size(),stdout); }
void write_double(double value) { uint64_t bits;std::memcpy(&bits,&value,8);write_u64(bits); }
void write_vector(const std::vector<double>& values) { write_u64(values.size());for(auto value:values) { write_double(value); } }
void ok() { std::fputc('O',stdout); }
bool numeric(const std::string& token) {
    static const std::regex literal(R"([+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:E[+-]?[0-9]+)?[A-Z]*)");
    return std::regex_match(token,literal);
}
bool editable(const tokens_t& tokens,size_t index) {
    if(tokens.empty() || index>=tokens.size()) { return false; }
    const char type=tokens.front().front();
    if(std::string("RLCK").find(type)!=std::string::npos && index==3) { return numeric(tokens[index]); }
    if(type=='B' && tokens[index].rfind("AREA=",0)==0) { return numeric(tokens[index].substr(5)); }
    if(type=='T' && (tokens[index].rfind("Z0=",0)==0 || tokens[index].rfind("TD=",0)==0)) {
        return numeric(tokens[index].substr(3));
    }
    return false;
}
struct Slot {
    std::string scope,name,original;
    size_t token;
    std::vector<size_t> lines;
};
struct Template {
    Input input{AnalysisType::Phase,0,true};
    std::vector<Slot> slots;
    std::optional<uint64_t> seed;
};
std::map<std::string,std::unique_ptr<Template>> templates;
std::deque<std::string> insertionOrder;

void load() {
    const auto key=read_string(),filename=read_string();
    const auto size=read_u64();if(size>100000) { throw std::runtime_error("Too many numeric slots"); }
    auto saved=std::make_unique<Template>();
    for(uint64_t k=0;k<size;++k) {
        Slot slot;slot.scope=read_string();slot.name=read_string();slot.token=read_u64();saved->slots.push_back(std::move(slot));
    }
    saved->input.parse_input(filename);
    bool supported=saved->input.parameters.empty() && saved->input.output_files.empty();
    const auto check_instances=[&](const tokens_t& line) {
        if(!line.empty() && line.front().front()=='X') {
            for(const auto& token:line) { if(token.find('=')!=std::string::npos || token=="PARAMS:") { supported=false; } }
        }
    };
    for(const auto& line:saved->input.netlist.maindesign) { check_instances(line); }
    for(const auto& definition:saved->input.netlist.subcircuits) {
        for(const auto& line:definition.second.lines) { check_instances(line.first); }
    }
    for(const auto& control:saved->input.controls) {
        if(!control.empty() && (control[0]=="IV" || control[0]=="FILE")) { supported=false; }
    }
    if(!supported) { std::fputc('U',stdout);write_string("Parameterized instances or file-producing controls require the CLI path");return; }
    for(auto& slot:saved->slots) {
        const tokens_t* source=nullptr;
        if(slot.scope.empty()) {
            for(const auto& line:saved->input.netlist.maindesign) { if(line.front()==slot.name) { source=&line;break; } }
        } else {
            const auto definition=saved->input.netlist.subcircuits.find(slot.scope);
            if(definition!=saved->input.netlist.subcircuits.end()) {
                for(const auto& line:definition->second.lines) { if(line.first.front()==slot.name) { source=&line.first;break; } }
            }
        }
        if(!source || !editable(*source,slot.token)) { throw std::runtime_error("Invalid numeric slot binding"); }
        slot.original=source->at(slot.token);
    }
    saved->seed=saved->input.run_seed();
    saved->input.netlist.expand_maindesign(saved->input.parameters);
    Transient::identify_simulation(saved->input.controls,saved->input.transSim,saved->input.parameters);
    for(auto& slot:saved->slots) {
        for(size_t line=0;line<saved->input.netlist.expandedOrigins.size();++line) {
            if(saved->input.netlist.expandedOrigins[line]==std::make_pair(slot.scope,slot.name)) {
                const auto& expanded=saved->input.netlist.expNetlist[line].first;
                if(expanded.at(slot.token)!=slot.original) { throw std::runtime_error("Numeric binding changed during expansion"); }
                slot.lines.push_back(line);
            }
        }
    }
    if(!templates.count(key)) {
        insertionOrder.push_back(key);
        if(insertionOrder.size()>4) { templates.erase(insertionOrder.front());insertionOrder.pop_front(); }
    }
    templates[key]=std::move(saved);ok();
}

struct Signal {
    std::string name;
    double window,momentum,speed,threshold;
    std::vector<double> snap;
};

void run() {
    const auto key=read_string();
    const auto changed=read_u64();if(changed>100000) { throw std::runtime_error("Too many numeric patches"); }
    std::vector<std::pair<size_t,std::string>> patches;
    for(uint64_t k=0;k<changed;++k) { const auto index=read_u64();patches.emplace_back(index,read_string()); }
    const auto count=read_u64();if(count>10000) { throw std::runtime_error("Too many judged signals"); }
    std::vector<Signal> signals;
    for(uint64_t k=0;k<count;++k) {
        Signal s;s.name=read_string();s.window=read_double();s.momentum=read_double();s.speed=read_double();s.threshold=read_double();
        const auto snaps=read_u64();if(snaps>100000) { throw std::runtime_error("Too many windows"); }
        for(uint64_t j=0;j<snaps;++j) { s.snap.push_back(read_double()); }signals.push_back(std::move(s));
    }
    const auto found=templates.find(key);
    if(found==templates.end()) { std::fputc('M',stdout);return; }
    auto& saved=*found->second;
    // Fresh mutable input, matrix, devices, histories, sources, and numerical
    // factors for every request. Cached templates are never simulated.
    Input input=saved.input;
    for(const auto& patch:patches) {
        const auto& slot=saved.slots.at(patch.first);
        auto declaration=tokens_t(slot.token+1);
        declaration[0]=slot.name;declaration[slot.token]=patch.second;
        if(!editable(declaration,slot.token)) { throw std::runtime_error("Non-numeric worker patch"); }
        // A patch may change the number, never the property name or units.
        const auto equals=slot.original.find('=');
        if(equals!=std::string::npos && patch.second.substr(0,equals+1)!=slot.original.substr(0,equals+1)) {
            throw std::runtime_error("Changed numeric property name");
        }
        for(auto line:slot.lines) { input.netlist.expNetlist[line].first[slot.token]=patch.second; }
    }
    if(saved.seed) { Rng::start_run(*saved.seed); }else { Rng::start_run_auto(); }
    Matrix matrix;matrix.create_matrix(input);find_relevant_traces(input,matrix);
    SimulationOptions options;options.maxWorkers=1;options.parallelBlocks=false;
    Simulation simulation(input,matrix,options);
    Output output;output.write_output(input,matrix,simulation);
    if(output.traces.empty() || output.traces[0].data_.size()<2) { throw std::runtime_error("Empty simulation output"); }
    std::vector<double> times;times.reserve(output.traces[0].data_.size());
    for(auto value:output.traces[0].data_) { times.push_back(detail::csv_round(value)*1e12); }
    for(size_t k=1;k<times.size();++k) { if(times[k]<=times[k-1]) { throw std::runtime_error("Invalid rounded time axis"); } }
    struct Measured { std::array<std::vector<double>,2> events;std::vector<double> snap; };
    std::vector<Measured> measured;
    for(const auto& signal:signals) {
        const auto trace=std::find_if(output.traces.begin(),output.traces.end(),[&](const Trace& t) {
            auto name=t.name_;
            if(name.size()>=2 && name.front()=='"' && name.back()=='"') {
                name=name.substr(1,name.size()-2);
                for(size_t p=0;(p=name.find("\"\"",p))!=std::string::npos;++p) { name.erase(p,1); }
            }
            std::transform(name.begin(),name.end(),name.begin(),[](unsigned char c){return std::toupper(c);});
            return name==signal.name;
        });
        if(trace==output.traces.end()) {
            std::string available;
            for(const auto& t:output.traces) { available+=" ["+t.name_+"]"; }
            throw ConfigurationError("Missing judged output "+signal.name+"; available:"+available);
        }
        std::vector<double> values;values.reserve(trace->data_.size());
        for(auto value:trace->data_) { values.push_back(detail::csv_round(value)); }
        Measured m;m.events=detail::phase_events(times,values,signal.window,signal.momentum,signal.speed,signal.threshold);
        for(auto value:signal.snap) {
            if(!std::isfinite(value)) { m.snap.push_back(value);continue; }
            const auto next=std::lower_bound(times.begin(),times.end(),value);
            if(next==times.begin()) { m.snap.push_back(times.front()); }
            else if(next==times.end()) { m.snap.push_back(times.back()); }
            else { m.snap.push_back(*next-value<=value-*(next-1)?*next:*(next-1)); }
        }
        measured.push_back(std::move(m));
    }
    ok();write_u64(times.size());write_double(times.front());write_double(times.back());write_u64(measured.size());
    for(const auto& m:measured) { write_vector(m.events[0]);write_vector(m.events[1]);write_vector(m.snap); }
    write_u64(detail::symbolicCacheHits);
}
}

int main() {
#if defined(JOSIM_HAS_JEMALLOC)
    tune_jemalloc_for_peak_rss();
#endif
#ifdef _WIN32
    // The protocol uses raw bytes, including newline and EOF values in payloads.
    if (_setmode(_fileno(stdin), _O_BINARY) == -1 ||
        _setmode(_fileno(stdout), _O_BINARY) == -1) {
        std::cerr << "Could not set binary mode for the JoSIM worker pipes.\n";
        return 1;
    }
#endif
    // Keep diagnostics out of the binary response stream.
    std::cout.rdbuf(std::cerr.rdbuf());
    constexpr char protocol[]="JOSIM-QCS/1\n";
    std::fwrite(protocol,1,sizeof(protocol)-1,stdout);std::fflush(stdout);
    while(true) {
        const int command=std::fgetc(stdin);if(command==EOF || command=='Q') { return 0; }
        try {
            if(command=='L') { load(); }else if(command=='R') { run(); }
            else { throw std::runtime_error("Unknown worker command"); }
        } catch(const ConfigurationError& error) { std::fputc('C',stdout);write_string(error.what()); }
        catch(const std::exception& error) { std::fputc('E',stdout);write_string(error.what()); }
        std::fflush(stdout);if(std::ferror(stdout) || std::feof(stdin)) { return 1; }
    }
}
