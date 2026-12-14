// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

#include "JoSIM/AnalysisType.hpp"
#include "JoSIM/CliOptions.hpp"
#include "JoSIM/Errors.hpp"
#include "JoSIM/IV.hpp"
#include "JoSIM/Input.hpp"
#include "JoSIM/Matrix.hpp"
#include "JoSIM/Model.hpp"
#include "JoSIM/Misc.hpp"
#include "JoSIM/Noise.hpp"
#include "JoSIM/Output.hpp"
#include "JoSIM/Parameters.hpp"
#include "JoSIM/Simulation.hpp"
#include "JoSIM/Transient.hpp"
#include "JoSIM/Verbose.hpp"

#include <iostream>

using namespace JoSIM;

int main(int argc, const char** argv) {
    try {
        if (argc < 2) { throw std::runtime_error("Expected variant bitmask: reduction=1, compact=2, direct=4, parallel=8, tune=16, nodal=32, symmetric=64, vector=128"); }
        const int variant = std::stoi(argv[1]);
        --argc; ++argv;
        // Before anything. Display versioning info.
        CliOptions::version_info();
        // Parse input arguments for command line interface
        auto  cli_options = CliOptions::parse(argc, argv);
        // Generate input object based on cli arguements
        Input iObj(cli_options);
        // Parse input file as specified by the cli arguments
        iObj.parse_input(cli_options.cir_file_name);
        // Bind parameters and models separately for each subcircuit instance.
        iObj.netlist.expand_maindesign(iObj.parameters);
        // Simulate IV curves if need be
        IV ivObj(iObj);
        // Identify the simulation parameters
        Transient::identify_simulation(iObj.controls, iObj.transSim, iObj.parameters);
        // Create matrix object
        Matrix mObj;
        // Create the matrix in csr format
        mObj.create_matrix(iObj);
        // Do sanity check
        iObj.netlist.sanity_check(mObj.components);
        // Do verbosity
        Verbose::handle_verbosity(iObj.argVerb, iObj, mObj);
        //  Find the relevant traces to store
        find_relevant_traces(iObj, mObj);
        // Create a simulation object
        Simulation sObj(iObj, mObj, {bool(variant & 1), bool(variant & 2), bool(variant & 4), bool(variant & 8), 0, bool(variant & 16), bool(variant & 32), bool(variant & 64), bool(variant & 128)});
        if (iObj.argVerb) {
            const auto& stats = sObj.statistics();
            std::cout << "Solver unknowns: " << stats.solverUnknowns << " / " << stats.originalUnknowns
                      << "\nEliminated driven inductors: " << stats.eliminatedBranches
                      << "\nCompact junctions/resistors: " << stats.compactJunctions << " / " << stats.compactResistors << "\n";
            std::cout << "Direct reduced layout: " << (stats.directLayout ? "yes" : "no")
                      << "\nIndependent blocks/workers: " << stats.independentBlocks << " / " << stats.workers << "\n";
            std::cout << "Condensed / symmetric blocks: " << stats.condensedBlocks << " / " << stats.symmetricBlocks
                      << "\nNodal fallbacks: " << stats.nodalFallbacks
                      << "\nSymmetric fallbacks: " << stats.symmetricFallbacks
                      << "\nSIMD junctions: " << stats.vectorizedJunctions << "\n";
            std::cout << "Effective timestep (s): " << Misc::precise_to_string(iObj.transSim.tstep())
                      << "\nComputed samples: " << sObj.results.timeAxis.size() << "\n";
        }
        // Create an output object
        Output     oObj(iObj, mObj, sObj);
        // Finish
        return 0;
    } catch (std::runtime_error& formattedMessage) {
        // Catch any thrown error messages
        Errors::error_message(formattedMessage.what());
    } catch (std::out_of_range&) {
        // Catch any Out of Range exceptions and print something user readable
        Errors::oor();
    }
}
