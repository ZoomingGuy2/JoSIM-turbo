// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

#include "JoSIM/Matrix.hpp"

#include "JoSIM/Constants.hpp"
#include "JoSIM/Errors.hpp"
#include "JoSIM/Function.hpp"
#include "JoSIM/Misc.hpp"
#include "JoSIM/Noise.hpp"
#include "JoSIM/ProgressBar.hpp"
#include "JoSIM/Rng.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <locale>
#include <map>
#include <sstream>
#include <string>
#include <string_view>
#include <unordered_map>

using namespace JoSIM;

void Matrix::create_matrix(Input& iObj) {
    while (needsTR_) {
        // Rewind RNG
        Rng::rewind();
        // Do matrix setup
        setup(iObj);
        // Create the components
        create_components(iObj);
        if (needsTR_) { reduce_step(iObj); }
    }
    warn_about_rounded_lines(iObj);
    // Handle mutual inductances
    handle_mutual_inductance(iObj);
    validate_inductor_coupling();
    // Create the compressed storage row format required for simulation
    create_csr();
    nodeConfig.clear();
    nodeConfig.shrink_to_fit();
    nodeConfig2.clear();
    nodeConfig2.shrink_to_fit();
}

// Every line must take at least one step. create_components() would find out as well, but only after creating what
// comes before the line, and once more after every halving of the step.
static void fit_step_to_lines(Input& iObj) {
    double step = iObj.transSim.tstep();
    for (const auto& [tokens, subcircuit] : iObj.netlist.expNetlist) {
        if (tokens.front().front() != 'T') { continue; }
        double delay = 0;
        for (size_t k = 5; k < tokens.size(); ++k) {
            if (tokens[k].size() < 4 || tokens[k].compare(0, 3, "TD=") != 0) { continue; }
            // Whatever is wrong with a line is reported when it is created.
            try { delay = parse_param(tokens[k].substr(3), iObj.parameters, subcircuit); } catch (const std::exception&) { delay = 0; }
        }
        while (std::isfinite(delay) && delay > 0 && std::round(delay / step) < 1) { step /= 2; }
    }
    if (step == iObj.transSim.tstep()) { return; }
    iObj.transSim.tstep(step);
    (void)iObj.transSim.simsize();
}

// Delays are rounded to whole steps. That is harmless for a line of many steps, but it can stretch a chain of short
// segments a lot. Says so when the lines that are more than 10% off add up to more than a step and more than 0.1 ps.
void Matrix::warn_about_rounded_lines(const Input& iObj) {
    if (warnedAboutLines_) { return; }
    const double step = iObj.transSim.tstep();
    const auto rounded = [](double delay, double h) { return std::max(1.0, std::round(delay / h)) * h; };
    const TransmissionLine* worst = nullptr;
    double worstError = 0, total = 0;
    size_t count = 0;
    std::vector<double> delays;
    for (const auto k : components.txIndices) {
        const auto& line = std::get<TransmissionLine>(components.devices[k]);
        if (line.fractionalDelay_ || !(line.timeDelay_ > 0)) { continue; }
        delays.push_back(line.timeDelay_);
        const double difference = std::fabs(static_cast<double>(line.timestepDelay_) * step - line.timeDelay_), error = difference / line.timeDelay_;
        if (error <= 0.1) { continue; }
        ++count;
        total += difference;
        if (error > worstError) { worstError = error; worst = &line; }
    }
    if (!worst || total <= std::max(step, 1e-13)) { return; }
    warnedAboutLines_ = true;
    // The largest round step that keeps every line within 1% of its delay, if there is one of at least 1 fs.
    double better = 0;
    for (int decade = 0; decade >= -15 && better == 0; --decade) {
        for (const double digit : {5.0, 2.0, 1.0}) {
            const double candidate = digit * std::pow(10.0, decade);
            if (candidate >= step || candidate < 0.999e-15) { continue; }
            if (std::all_of(delays.begin(), delays.end(), [&](double delay) { return std::fabs(rounded(delay, candidate) - delay) <= 0.01 * delay; })) { better = candidate; break; }
        }
    }
    const auto ps = [](double seconds) { std::ostringstream text; text.imbue(std::locale::classic()); text << std::setprecision(4) << seconds * 1e12 << " ps"; return text.str(); };
    const std::string exact = "the option -A, which uses the exact delays at any timestep";
    Errors::warning_message("Delays are rounded to whole timesteps of " + ps(step) + ". That makes " + std::to_string(count) + " of " + std::to_string(components.txIndices.size())
        + " transmission lines more than 10% too long or too short, by " + ps(total) + " in total.\nFor example, " + worst->netlistInfo.label_ + " takes "
        + ps(static_cast<double>(worst->timestepDelay_) * step) + " instead of " + ps(worst->timeDelay_) + ". Along lines in series such errors add up.\n"
        + (better > 0 ? "A timestep of " + ps(better) + " (first value of .tran) keeps every line within 1%. So does " + exact + "." : "This does not happen with " + exact + "."));
}

void Matrix::setup(Input& iObj) {
    // Direct embedding callers use the same checked time grid as CLI callers.
    (void)iObj.transSim.simsize();
    needsTR_ = false;
    spread.get_spreads(iObj);
    Noise::determine_global_temperature(iObj);
    Noise::determine_noise_effective_bandwidth(iObj);
    // Create a node counter variable
    int64_t nodeCounter = 0;
    // Reserve lookup containers for the expanded component set.
    nm.reserve(iObj.netlist.expNetlist.size()*2);
    lm.reserve(iObj.netlist.expNetlist.size());
    // Variables to store node configs since they are already identified here
    nodeConfig.resize(iObj.netlist.expNetlist.size(), NodeConfig::GND);
    // Only available when 4 node components are detected
    nodeConfig2.resize(iObj.netlist.expNetlist.size(), NodeConfig::GND);
    int64_t cc = 0;
    for (auto& i : iObj.netlist.expNetlist) {
        if (i.first.at(0).at(0) != 'K') {
            // Expand all inline parameters
            expand_inline_parameters(i, iObj.parameters);
            // All devices should atleast have 4 parts
            if (i.first.size() < 4) {
                // Complain if it doesnt
                Errors::invalid_component_errors(ComponentErrors::INVALID_COMPONENT_DECLARATION,
                                                 Misc::vector_to_string(i.first));
            }
            // Create a node map that maps the node names to numbers
            if (i.first.at(1) != "GND" && i.first.at(1) != "0") {
                // Add the first node to the map if not ground
                if (nm.count(i.first.at(1)) == 0) { nm[i.first.at(1)] = nodeCounter++; }
                nodeConfig.at(cc) = NodeConfig::POSGND;
            }
            if (i.first.at(2) != "GND" && i.first.at(2) != "0") {
                // Add the second node to the map if not ground
                if (nm.count(i.first.at(2)) == 0) { nm[i.first.at(2)] = nodeCounter++; }
                if (nodeConfig.at(cc) == NodeConfig::POSGND) {
                    nodeConfig.at(cc) = NodeConfig::POSNEG;
                } else {
                    nodeConfig.at(cc) = NodeConfig::GNDNEG;
                }
            }
            // If the device is as 4 node device
            if (std::string("EFGHT").find(i.first.front().at(0)) != std::string::npos) {
                // Ensure the device has at least 6 parts
                if (i.first.size() < 6) {
                    // Complain if it isnt
                    Errors::invalid_component_errors(ComponentErrors::INVALID_COMPONENT_DECLARATION,
                                                     Misc::vector_to_string(i.first));
                }
                if (i.first.at(3) != "GND" && i.first.at(3) != "0") {
                    // Add the third node to the map if not ground
                    if (nm.count(i.first.at(3)) == 0) { nm[i.first.at(3)] = nodeCounter++; }
                    nodeConfig2.at(cc) = NodeConfig::POSGND;
                }
                if (i.first.at(4) != "GND" && i.first.at(4) != "0") {
                    // Add the fourth node to the map if not ground
                    if (nm.count(i.first.at(4)) == 0) { nm[i.first.at(4)] = nodeCounter++; }
                    if (nodeConfig2.at(cc) == NodeConfig::POSGND) {
                        nodeConfig2.at(cc) = NodeConfig::POSNEG;
                    } else {
                        nodeConfig2.at(cc) = NodeConfig::GNDNEG;
                    }
                }
            }
        }
        ++cc;
    }
    // Resize the node connection vector to match the size of the node map
    nc.resize(nm.size());
    // Set the index to the first branch current to the size of the node map
    branchIndex = nm.size();
    fit_step_to_lines(iObj);
    merge_parallel_capacitors(iObj);
}

void Matrix::merge_parallel_capacitors(Input& iObj) {
    if (!spread.deterministic_capacitance()) { return; }
    // Expanded labels use '|', but requests may use '.' as the subcircuit
    // separator. Normalize them as find_relevant_traces does.
    std::vector<std::string> requests;
    for (const auto& line : iObj.controls) {
        for (auto token : line) {
            std::replace(token.begin(),token.end(),'.','|');
            requests.push_back(std::move(token));
        }
    }
    auto referenced=[&](const std::string& label) {
        return std::any_of(requests.begin(),requests.end(),
            [&](const std::string& request) { return request.find(label)!=std::string::npos; });
    };
    struct Group {
        size_t first;
        double sum;
        std::vector<size_t> indices;
        std::vector<std::string> labels;
    };
    std::map<std::pair<std::string,std::string>,Group> groups;
    auto& net=iObj.netlist.expNetlist;
    std::vector<bool> remove(net.size(),false);
    for (size_t index=0;index<net.size();++index) {
        auto& entry=net[index];
        const auto& tokens=entry.first;
        if (tokens.empty() || tokens.front().empty() || tokens.front().front()!='C' || tokens.size()!=4) { continue; }
        const double value=parse_param(tokens.at(3),iObj.parameters,entry.second);
        if (!std::isfinite(value) || value<=0.0) { continue; }
        auto first=tokens.at(1), second=tokens.at(2);
        if (first=="GND" || first=="0") { first="0"; }
        if (second=="GND" || second=="0") { second="0"; }
        const auto key=first<second?std::make_pair(first,second):std::make_pair(second,first);
        auto [it,inserted]=groups.try_emplace(key,Group{index,0.0,{}, {}});
        auto& group=it->second;
        group.indices.push_back(index);
        group.labels.push_back(tokens.at(0));
        group.sum+=value;
    }
    for (auto& [key,group] : groups) {
        if (group.indices.size()<2 || !std::isfinite(group.sum) || group.sum<=0.0) { continue; }
        bool allowed=true;
        for (const auto& label : group.labels) {
            if (referenced(label)) { allowed=false; break; }
        }
        if (!allowed) { continue; }
        net[group.first].first.at(3)=Misc::precise_to_string(group.sum);
        for (size_t k=1;k<group.indices.size();++k) { remove[group.indices[k]]=true; }
    }
    if (std::none_of(remove.begin(),remove.end(),[](bool value) { return value; })) { return; }
    std::vector<std::pair<tokens_t,string_o>> netlist;
    std::vector<NodeConfig> config, config2;
    netlist.reserve(net.size());
    config.reserve(net.size());
    config2.reserve(net.size());
    for (size_t index=0;index<net.size();++index) {
        if (remove[index]) { continue; }
        netlist.push_back(std::move(net[index]));
        config.push_back(nodeConfig[index]);
        config2.push_back(nodeConfig2[index]);
    }
    net=std::move(netlist);
    nodeConfig=std::move(config);
    nodeConfig2=std::move(config2);
}

void Matrix::create_components(Input& iObj) {
    components.devices.reserve(iObj.netlist.expNetlist.size());
    int64_t     cc = 0;
    ProgressBar bar;
    if (!iObj.argMin) {
        bar.set_bar_width(30);
        bar.fill_bar_progress_with("O");
        bar.fill_bar_remainder_with(" ");
        bar.set_status_text("Creating Matrix");
        bar.set_total((float) iObj.netlist.expNetlist.size());
        bar.create_thread();
    }
    const detail::ModelIndex modelIndex(iObj.netlist.models_new);
    size_t inductors=0,junctions=0,resistors=0,currentSources=0,capacitors=0;
    size_t phaseSources=0,voltageSources=0,mutual=0,lines=0,vccs=0,cccs=0,vcvs=0,ccvs=0;
    for(const auto& entry:iObj.netlist.expNetlist) {
        switch(entry.first.front().front()) {
            case 'L': ++inductors; break;
            case 'B': ++junctions; break;
            case 'R': ++resistors; break;
            case 'I': ++currentSources; break;
            case 'C': ++capacitors; break;
            case 'P': ++phaseSources; break;
            case 'V': ++voltageSources; break;
            case 'K': ++mutual; break;
            case 'T': ++lines; break;
            case 'G': ++vccs; break;
            case 'F': ++cccs; break;
            case 'E': ++vcvs; break;
            case 'H': ++ccvs; break;
            default: break;
        }
    }
    components.inductorIndices.reserve(inductors);
    components.junctionIndices.reserve(junctions);
    components.resistorIndices.reserve(resistors);
    components.currentsources.reserve(currentSources);
    components.capacitorIndices.reserve(capacitors);
    components.psIndices.reserve(phaseSources);
    components.vsIndices.reserve(voltageSources);
    components.mutualinductances.reserve(mutual);
    components.txIndices.reserve(lines);
    components.vccsIndices.reserve(vccs);
    components.cccsIndices.reserve(cccs);
    components.vcvsIndices.reserve(vcvs);
    components.ccvsIndices.reserve(ccvs);
    sourcegen.reserve(currentSources+phaseSources+voltageSources);
    // Loop through all the components in the netlist
    for (auto it = iObj.netlist.expNetlist.begin(); it != iObj.netlist.expNetlist.end(); it++) {
        const auto& i = *it;
        // If not minimal printing
        if (!iObj.argMin) {
            // Report progress
            bar.update((float) cc);
        }
        // First character of first token indicates device type
        switch (i.first.front().at(0)) {
                // Inductors (most common so do them first)
            case 'L':
                // Create an inductor and add it to the component list
                components.devices.emplace_back(std::in_place_type<Inductor>, i, nodeConfig.at(cc), nm, lm, nc, iObj, spread, branchIndex);
                // Store this inductor's component list index for reference
                components.inductorIndices.emplace_back(components.devices.size() - 1);
                break;
                // Josephson junction (JJ)
            case 'B':
                // Create a JJ and add it to the component list
                components.devices.emplace_back(std::in_place_type<JJ>, i, nodeConfig.at(cc), nm, lm, nc, iObj, spread, branchIndex, &modelIndex);
                // Store this JJ's component list index for reference
                components.junctionIndices.emplace_back(components.devices.size() - 1);
                break;
                // Resistors
            case 'R':
                // Create a resistor and add it to the component list
                components.devices.emplace_back(std::in_place_type<Resistor>, i, nodeConfig.at(cc), nm, lm, nc, iObj, spread, branchIndex);
                // Store this resistor's component list index for reference
                components.resistorIndices.emplace_back(components.devices.size() - 1);
                break;
                // Current Source
            case 'I':
                // Create a current source and add it to the current sources list
                components.currentsources.emplace_back(i, nodeConfig.at(cc), nm, lm, sourcegen.size());
                // Add it to the global sources list
                sourcegen.emplace_back();
                sourcegen.back().parse_function(Misc::vector_to_string(i.first), iObj, i.second);
                break;
                // Capacitors
            case 'C':
                // Create a capacitor and add it to the component list
                components.devices.emplace_back(std::in_place_type<Capacitor>, i, nodeConfig.at(cc), nm, lm, nc, iObj, spread, branchIndex);
                // Store this capacitor's component list index for reference
                components.capacitorIndices.emplace_back(components.devices.size() - 1);
                break;
                // Voltage/Phase Source
            case 'P':
                // if(iObj.argAnal == AnalysisType::Phase) {
                //  Create a phase source and add it to the component list
                components.devices.emplace_back(std::in_place_type<PhaseSource>, i, nodeConfig.at(cc), nm, lm, nc, branchIndex, sourcegen.size());
                // Add it to the global sources list
                sourcegen.emplace_back();
                sourcegen.back().parse_function(Misc::vector_to_string(i.first), iObj, i.second);
                // Store this phase source component list index for reference
                components.psIndices.emplace_back(components.devices.size() - 1);
                break;
                //} else if(iObj.argAnal == AnalysisType::Voltage) {
            case 'V':
                // Create a voltage source and add it to the component list
                components.devices.emplace_back(std::in_place_type<VoltageSource>, i, nodeConfig.at(cc), nm, lm, nc, branchIndex, sourcegen.size());
                // Add it to the global sources list
                sourcegen.emplace_back();
                sourcegen.back().parse_function(Misc::vector_to_string(i.first), iObj, i.second);
                // Store this voltage source component list index for reference
                components.vsIndices.emplace_back(components.devices.size() - 1);
                //}
                break;
                // Mutual inductance
            case 'K':
                // Add line to the mutual inductance list for later inspection
                components.mutualinductances.emplace_back(i);
                break;
                // Transmission lines (4 node device)
            case 'T':
                // Create a transmission line and add it to the component list
                components.devices.emplace_back(std::in_place_type<TransmissionLine>, i, nodeConfig.at(cc), nodeConfig2.at(cc), nm, lm, nc, iObj.parameters, iObj.argAnal, iObj.transSim.tstep(), branchIndex, iObj.accurateDelays);
                if (std::get<TransmissionLine>(components.devices.back()).timestepDelay_ < 1) {
                    needsTR_ = true;
                    return;
                }
                // Store the transmission line component list index for reference
                components.txIndices.emplace_back(components.devices.size() - 1);
                break;
                // Voltage controlled current source (4 node device)
            case 'G':
                // Create a vccs and add it to the component list
                components.devices.emplace_back(VCCS(i,
                                                     nodeConfig.at(cc),
                                                     nodeConfig2.at(cc),
                                                     nm,
                                                     lm,
                                                     nc,
                                                     iObj.parameters,
                                                     branchIndex,
                                                     iObj.argAnal,
                                                     iObj.transSim.tstep()));
                // Store the vccs component list index for reference
                components.vccsIndices.emplace_back(components.devices.size() - 1);
                break;
                // Current controlled current source (4 node device)
            case 'F':
                // Create a cccs and add it to the component list
                components.devices.emplace_back(
                        CCCS(i, nodeConfig.at(cc), nodeConfig2.at(cc), nm, lm, nc, iObj.parameters, branchIndex));
                // Store the cccs component list index for reference
                components.cccsIndices.emplace_back(components.devices.size() - 1);
                break;
                // Voltage controlled voltage source (4 node device)
            case 'E':
                // Create a vcvs and add it to the component list
                components.devices.emplace_back(
                        VCVS(i, nodeConfig.at(cc), nodeConfig2.at(cc), nm, lm, nc, iObj.parameters, branchIndex));
                // Store the vcvs component list index for reference
                components.vcvsIndices.emplace_back(components.devices.size() - 1);
                break;
                // Current controlled voltage source (4 node device)
            case 'H':
                // Create a ccvs and add it to the component list
                components.devices.emplace_back(CCVS(i,
                                                     nodeConfig.at(cc),
                                                     nodeConfig2.at(cc),
                                                     nm,
                                                     lm,
                                                     nc,
                                                     iObj.parameters,
                                                     branchIndex,
                                                     iObj.argAnal,
                                                     iObj.transSim.tstep()));
                // Store the ccvs component list index for reference
                components.ccvsIndices.emplace_back(components.devices.size() - 1);
                break;
                // This is an error. This means that the component was unidentified.
            default: Errors::invalid_component_errors(ComponentErrors::UNKNOWN_DEVICE_TYPE, i.first.front());
        }
        // Increment the component counter
        ++cc;
    }
    if (!iObj.argMin) {
        bar.complete();
        std::cout << "\n";
    }
}

void Matrix::handle_mutual_inductance(Input& iObj) {
    if (components.mutualinductances.empty()) { return; }
    std::unordered_map<std::string_view, int64_t> inductors;
    inductors.reserve(components.inductorIndices.size());
    for (auto index : components.inductorIndices) {
        const auto& inductor = std::get<Inductor>(components.devices.at(index));
        inductors.emplace(inductor.netlistInfo.label_, index);
    }
    const bool nonlinear = std::any_of(components.inductorIndices.begin(), components.inductorIndices.end(),
        [&](int64_t index) { return std::get<Inductor>(components.devices[index]).alpha_ > 0; });
    int64_t     cc = 0;
    ProgressBar bar2;
    if (!iObj.argMin && components.mutualinductances.size() != 0) {
        bar2.create_thread();
        bar2.set_bar_width(30);
        bar2.fill_bar_progress_with("O");
        bar2.fill_bar_remainder_with(" ");
        bar2.set_status_text("Adding Mutual Inductances");
        bar2.set_total((float) iObj.netlist.expNetlist.size());
    }
    // Loop through all identified mutual inductances
    for (const auto& s : components.mutualinductances) {
        // If not minimal printing
        if (!iObj.argMin && components.mutualinductances.size() != 0) {
            // Report progress
            bar2.update((float) cc);
        }
        // If the mutual inductance line has less than 4 tokens
        if (s.first.size() < 4) {
            // Complain
            Errors::invalid_component_errors(ComponentErrors::MUT_ERROR, Misc::vector_to_string(s.first));
        }
        const auto first = inductors.find(s.first[1]);
        const auto second = inductors.find(s.first[2]);
        if (first == inductors.end()) { Errors::invalid_component_errors(ComponentErrors::MISSING_INDUCTOR, s.first[1]); }
        if (second == inductors.end()) { Errors::invalid_component_errors(ComponentErrors::MISSING_INDUCTOR, s.first[2]); }
        const auto ind1Index = first->second;
        const auto ind2Index = second->second;
        // Fetch the relevant inductors in the component list given the indices
        auto&  ind1   = std::get<Inductor>(components.devices.at(ind1Index));
        auto&  ind2   = std::get<Inductor>(components.devices.at(ind2Index));
        // Calculate the coupling factor
        double cf     = parse_param(s.first.at(3), iObj.parameters, s.second);
        // Calculate the mutual inductance for this pair
        double mutual = cf * (nonlinear ? std::sqrt(ind1.netlistInfo.value_) * std::sqrt(ind2.netlistInfo.value_)
                                        : std::sqrt(ind1.netlistInfo.value_ * ind2.netlistInfo.value_));
        if (mutual != 0) {
            // Add the mutual inductance to each inductor respectively
            ind1.add_mutualInductance(
                    mutual, iObj.argAnal, iObj.transSim.tstep(), ind2.indexInfo.currentIndex_.value());
            ind2.add_mutualInductance(
                    mutual, iObj.argAnal, iObj.transSim.tstep(), ind1.indexInfo.currentIndex_.value());
            // Add this mutual inductance to each inductor's matrix stamp
            ind1.set_mutualInductance(std::make_pair(ind2Index, mutual));
            ind2.set_mutualInductance(std::make_pair(ind1Index, mutual));
        }
        ++cc;
    }
    // Led the user know the matrix creation is complete
    if (!iObj.argMin && components.mutualinductances.size() != 0) {
        bar2.complete();
        std::cout << "\n";
    }
}

void Matrix::reduce_step(Input& iObj) {
    iObj.transSim.tstep(iObj.transSim.tstep() / 2);
    nodeConfig.clear();
    nodeConfig2.clear();
    Components newComponents;
    components = newComponents;
    sourcegen.clear();
    sourcegen.shrink_to_fit();
    nm.clear();
    nodeconnections newNC;
    nc = newNC;
    lm.clear();
    branchIndex = 0;
    nz.clear();
    ci.clear();
    rp.clear();
    relevantIndices.clear();
    relevantTraces.clear();
}

void Matrix::create_csr() {
    size_t nzCount=0,ciCount=0,rpCount=1;
    for(const auto& connections:nc) {
        nzCount+=connections.size();ciCount+=connections.size();++rpCount;
    }
    for(auto& device:components.devices) {
        std::visit([&](const auto& entry) {
            nzCount+=entry.matrixInfo.nonZeros_.size();
            ciCount+=entry.matrixInfo.columnIndex_.size();
            rpCount+=entry.matrixInfo.rowPointer_.size();
        },device);
    }
    nz.reserve(nzCount);ci.reserve(ciCount);rp.reserve(rpCount);
    // Create the non zero vector
    create_nz();
    // Create the column index vector
    create_ci();
    // Create the row pointer vector
    create_rp();
}

void Matrix::create_nz() {
    // Non zero vector should be empty, but clear it to make sure
    nz.clear();
    // Loop through all the node connections
    for (const auto& it : nc) {
        // Loop through each connection
        for (const auto& ti : it) {
            // Store the non zero values of the connection
            nz.emplace_back(ti.first);
        }
    }
    // Offsets are rebuilt with the full numeric array, including after retries.
    deviceOffsets_.clear();
    deviceOffsets_.reserve(components.devices.size());
    // Loop through all the devices
    for (auto& i : components.devices) {
        deviceOffsets_.push_back(nz.size());
        // Get each device's non zero vector
        const auto& nonZeros = std::visit(
                [](const auto& device) noexcept -> const std::vector<double>& { return device.matrixInfo.nonZeros_; },
                i);
        // Insert the non zero vector of the device into the greater vector
        nz.insert(nz.end(), nonZeros.begin(), nonZeros.end());
    }
}

void Matrix::update_coefficient(size_t device, size_t localIndex, double value) {
    if (!std::isfinite(value)) {
        Errors::simulation_errors(SimulationErrors::INVALID_MATRIX, "Non-finite coefficient.");
    }
    const auto begin = deviceOffsets_.at(device);
    const auto end = device + 1 < deviceOffsets_.size() ? deviceOffsets_[device + 1] : nz.size();
    if (localIndex >= end - begin) { throw std::out_of_range("Invalid device coefficient index"); }
    nz.at(begin + localIndex) = value;
}

void Matrix::create_ci() {
    // Clear the column index vector as safety precaution
    ci.clear();
    // Loop through all the node connections
    for (const auto& it : nc) {
        // Loop through each connection
        for (const auto& ti : it) {
            // Add the column index for the connection to the column index vector
            ci.emplace_back(ti.second);
        }
    }
    // Loop through all the devices
    for (auto& i : components.devices) {
        // Get each device's column index vector
        const auto& columnIndices = std::visit(
                [](const auto& device) noexcept -> const std::vector<int64_t>& {
                    return device.matrixInfo.columnIndex_;
                },
                i);
        // Insert the column index vector of the device into the greater vector
        ci.insert(ci.end(), columnIndices.begin(), columnIndices.end());
    }
}

void Matrix::create_rp() {
    // Clear the row pointer vector
    rp.clear();
    // First entry should always be zero
    rp.emplace_back(0);
    // Add the number of node connections in each row to the row pointer vector
    for (const auto& it : nc) { rp.emplace_back(rp.back() + it.size()); }
    // Loop through all the devices
    for (auto& i : components.devices) {
        // Get the row pointer vector for each device
        const auto& rowPointer = std::visit(
                [](const auto& device) noexcept -> const std::vector<int64_t>& {
                    return device.matrixInfo.rowPointer_;
                },
                i);
        // For each entry in the row pointer vector of the device
        for (const auto& ti : rowPointer) {
            // Add it to the last entry of the greater row pointer vector
            rp.emplace_back(rp.back() + ti);
        }
    }
}

void Matrix::release_simulation_storage() {
    components = Components{};
    std::vector<Function>().swap(sourcegen);
    std::vector<double>().swap(nz);
    std::vector<int64_t>().swap(ci);
    std::vector<int64_t>().swap(rp);
    std::vector<std::vector<std::pair<double, int64_t>>>().swap(nc);
}
