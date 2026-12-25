// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

#include "JoSIM/Output.hpp"
#include "OutputSamples.hpp"

#include "JoSIM/AnalysisType.hpp"
#include "JoSIM/Constants.hpp"
#include "JoSIM/Errors.hpp"
#include "JoSIM/FileOutputType.hpp"
#include "JoSIM/Input.hpp"
#include "JoSIM/ProgressBar.hpp"
#include "JoSIM/Simulation.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#ifdef JOSIM_HAVE_FLOAT_TO_CHARS
#include <cfenv>
#include <charconv>
#include <locale>
#endif
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <limits>

using namespace JoSIM;

#ifdef JOSIM_HAVE_FLOAT_TO_CHARS
namespace {
// Writes numbers with the same characters as a stream in the classic locale, but does not consult the locale for each.
class FastText {
    static constexpr size_t chunk = 64 * 1024;
    std::ostream& out;
    std::string text;

  public:
    static bool suits(const std::ostream& stream) { return stream.getloc() == std::locale::classic() && std::fegetround() == FE_TONEAREST; }
    explicit FastText(std::ostream& stream) : out(stream) { text.reserve(chunk + 256); }
    // With six digits after the point, or else six significant ones. Padded on the left to a width.
    void number(double value, std::chars_format format, size_t width = 0) {
        char digits[32];
        const auto end = std::to_chars(digits, digits + sizeof(digits), value, format, 6).ptr;
        const auto length = static_cast<size_t>(end - digits);
        if (length < width) { text.append(width - length, ' '); }
        text.append(digits, end);
    }
    void add(const std::string& s) { text += s; }
    void spaces(size_t count) { text.append(count, ' '); }
    void end_field(char c) { text.push_back(c); if (text.size() >= chunk) { flush(); } }
    void flush() { out.write(text.data(), static_cast<std::streamsize>(text.size())); text.clear(); }
};
} // namespace
#endif

Output::Output(Input& iObj, Matrix& mObj, Simulation& sObj) : Output(iObj, mObj, sObj, false) {}

Output::Output(Input& iObj, Matrix& mObj, Simulation& sObj, bool releaseHistory) {
    if (iObj.cli_output_file) { iObj.ensure_safe_output(iObj.cli_output_file.value().name()); }
    for (auto& output : iObj.output_files) { iObj.ensure_safe_output(output.name()); }
    // Write the output in type agnostic format
    write_output(iObj, mObj, sObj, releaseHistory);
    // Format the output into the relevant type
    if (iObj.cli_output_file) {
        if (iObj.cli_output_file.value().type() == FileOutputType::Csv) {
            format_csv_or_dat(iObj.cli_output_file.value().name(), ',', iObj.argMin);
        } else if (iObj.cli_output_file.value().type() == FileOutputType::Dat) {
            format_csv_or_dat(iObj.cli_output_file.value().name(), ' ', iObj.argMin);
        } else if (iObj.cli_output_file.value().type() == FileOutputType::Raw) {
            format_raw(iObj.cli_output_file.value().name(), iObj.argMin);
        }
    }
    if (!iObj.output_files.empty()) {
        for (auto i = 0; i < iObj.output_files.size(); ++i) {
            if (iObj.output_files.at(i).type() == FileOutputType::Csv) {
                format_csv_or_dat(iObj.output_files.at(i).name(), ',', iObj.argMin, i);
            } else if (iObj.output_files.at(i).type() == FileOutputType::Dat) {
                format_csv_or_dat(iObj.output_files.at(i).name(), ' ', iObj.argMin, i);
            } else if (iObj.output_files.at(i).type() == FileOutputType::Raw) {
                format_raw(iObj.output_files.at(i).name(), iObj.argMin, i);
            }
        }
    }
    if (!iObj.cli_output_file && iObj.output_files.empty()) { format_cout(iObj.argMin); }
}

void Output::write_output(const Input& iObj, Matrix& mObj, Simulation& sObj) {
    write_output(iObj, mObj, sObj, false);
}

void Output::write_output(const Input& iObj, Matrix& mObj, Simulation& sObj, bool releaseHistory) {
    // Shorthand
    auto&   x           = sObj.results.xVector;
    auto&   t           = sObj.results.timeAxis;
    auto&   tran        = iObj.transSim;
    tran.validate_output();
    const auto visit_indices = [&](const RelevantTrace& trace, auto&& visit) {
        if (trace.index1 && *trace.index1 >= 0) { visit(*trace.index1); }
        if (trace.index2 && *trace.index2 >= 0) { visit(*trace.index2); }
        if (trace.variableIndex && *trace.variableIndex >= 0) { visit(*trace.variableIndex); }
    };
    if (t.empty()) { Errors::control_errors(ControlErrors::TRANS_ERROR, "Output contains no simulation samples"); }
    // The histories may hold only the steps that are needed here. In those of one row, step j is at j - shift.
    const auto& stored = sObj.results.storedSteps;
    const bool  reduced = !stored.empty();
    const int64_t steps = reduced ? sObj.results.simulatedSteps : static_cast<int64_t>(t.size());
    const auto phase_at = [&](int64_t index, int64_t sample, int64_t shift) {
        if (index < 0) { return 0.0; }
        if (sample >= 0) { return x.at(index).value().at(sample - shift); }
        return sObj.results.phaseBefore.at(index).at(static_cast<size_t>(-sample - 1));
    };
    // Create downsampling FIR window, use Hanning function with odd number of taps.
    // The FIR filter is centered around the requested point in time, i. e. looks into the past and future.
    int64_t halffirsize = detail::half_filter(tran);
    int64_t firsize     = halffirsize * 2 + 1; // Guarantees odd number of taps or 1 in case of disabled filter.
    std::vector<double> firwindow;
    firwindow.reserve(firsize);
    // Calculate Hanning function 1 - cos(x) with x in ]0; 2*pi[.
    // For firsize == 1 (filter disabled), this results in a firwindow = {1.0},
    //   i. e. a convolution with delta(x), which has no effect.
    double firsum = 0.0;
    for (int64_t k = 0; k < firsize; k++) {
        double hanning  = 1. - cos(((double) k + 0.5) * (2. * Constants::PI / (double) firsize));
        firsum         += hanning;
        firwindow.emplace_back(hanning);
    }
    double firscale = 1. / firsum; // Normalize Hanning function to sum(firwindow) = 1
    for (auto& hanning : firwindow) { hanning = firscale * hanning; }
    // Steps to print, and where their data is
    const auto time_of = [&](int64_t i) { return reduced ? static_cast<double>(i) * tran.tstep() : t[static_cast<size_t>(i)]; };
    struct Row { int64_t step, shift; };
    std::vector<Row> rows;
    for (const auto step : detail::output_rows(tran, steps, time_of)) { rows.push_back({step, 0}); }
    if (rows.empty()) {
        Errors::control_errors(ControlErrors::TRANS_ERROR, "Output window contains no simulation samples");
    }
    if (reduced) {
        size_t position = 0;
        for (auto& row : rows) {
            while (position < stored.size() && stored[position] < row.step) { ++position; }
            if (position == stored.size() || stored[position] != row.step) {
                Errors::control_errors(ControlErrors::TRANS_ERROR, "A step of the output was not stored");
            }
            row.shift = row.step - static_cast<int64_t>(position);
        }
    }
    // Create the time trace
    traces.emplace_back("time");
    traces.back().type_ = 'T';
    traces.back().data_.reserve(rows.size());
    for (const auto& row : rows) { traces.back().data_.emplace_back(time_of(row.step)); }
    // Print only the indices of the relevant traces
    int64_t cc = 0;
    if (mObj.relevantTraces.size() != 0) {
        std::vector<std::pair<RelevantTrace, bool>> requests;
        for (const auto& trace : mObj.relevantTraces) {
            requests.emplace_back(trace, false);
            if (trace.subtract) { requests.emplace_back(*trace.subtract, true); }
        }
        std::vector<size_t> usage, sourceUsage;
        const auto count_trace = [&](const RelevantTrace& trace) {
            visit_indices(trace, [&](int64_t index) { ++usage[static_cast<size_t>(index)]; });
            if (trace.sourceIndex) { ++sourceUsage[static_cast<size_t>(*trace.sourceIndex)]; }
        };
        if (releaseHistory) {
            usage.assign(x.size(), 0);
            sourceUsage.assign(sObj.results.sourceCurrents.size(), 0);
            for (const auto& trace : mObj.relevantTraces) {
                count_trace(trace);
                if (trace.subtract) { count_trace(*trace.subtract); }
            }
            for (size_t index = 0; index < x.size(); ++index) {
                if (x[index] && usage[index] == 0) { x[index].reset(); }
            }
            for (size_t index = 0; index < sObj.results.sourceCurrents.size(); ++index) {
                if (sObj.results.sourceCurrents[index] && sourceUsage[index] == 0) {
                    sObj.results.sourceCurrents[index].reset();
                }
            }
        }
        // Create progress bar
        ProgressBar bar;
        if (!iObj.argMin) {
            bar.set_bar_width(30);
            bar.fill_bar_progress_with("O");
            bar.fill_bar_remainder_with(" ");
            bar.set_status_text("Formatting Output");
            bar.set_total((float) requests.size());
            bar.create_thread();
        }
        // Reset progress counter
        cc = 0;
        for (const auto& request : requests) {
            const auto& i = request.first;
            auto& st = i.storageType;
            if (!iObj.argMin) { bar.update(static_cast<float>(cc)); }
            // Shorthand for the optional value
            auto i1    = i.index1.has_value() ? i.index1.value() : -1;
            auto i2    = i.index2.has_value() ? i.index2.value() : -1;
            auto vi    = i.variableIndex.has_value() ? i.variableIndex.value() : -1;
            // Size of original data vectors available to FIR filter
            auto xsize = static_cast<size_t>(steps);
            if (!reduced) {
                if (i1 != -1 && x.at(i1).value().size() < xsize) { xsize = x.at(i1).value().size(); }
                if (i2 != -1 && x.at(i2).value().size() < xsize) { xsize = x.at(i2).value().size(); }
                if (vi != -1 && x.at(vi).value().size() < xsize) { xsize = x.at(vi).value().size(); }
            }
            // If this is a voltage we are storing
            if (st == StorageType::Voltage) {
                // Set the label for the plot
                traces.emplace_back(i.deviceLabel.value());
                traces.back().fileIndex = i.fIndex;
                traces.back().type_     = 'V';
                traces.back().data_.reserve(rows.size());
                // Push the FIR filtered values for each value on the time axis
                for (const auto& [j, shift] : rows) { // j: Index of window center
                    // FIR filter voltage
                    double accumulator = 0.;
                    for (int64_t k = 0; k < firsize; k++) { // k: Index used for the window
                        int64_t jk = j + halffirsize - k;   // jk: Index used for the data
                        // Sample only valid indices
                        if (jk < 0) {
                            jk = 0;
                        } else if (static_cast<size_t>(jk) >= xsize) {
                            jk = xsize - 1;
                        }
                        // Calculate individual voltage sample
                        double value;
                        // Shorthand values
                        auto   valin1 = i1 != -1 ? x.at(i1).value().at(jk - shift) : 0;
                        auto   valin2 = i2 != -1 ? x.at(i2).value().at(jk - shift) : 0;
                        // If the analysis method was voltage
                        if (iObj.argAnal == AnalysisType::Voltage) {
                            value = valin1 - valin2;
                            // Else calculate the voltage from the phase value
                        } else {
                            if (detail::is_solved_voltage(i)) {
                                value = x.at(vi).value().at(jk - shift);
                            } else {
                                const double valin1n1 = phase_at(i1, jk - 1, shift), valin1n2 = phase_at(i1, jk - 2, shift);
                                const double valin2n1 = phase_at(i2, jk - 1, shift), valin2n2 = phase_at(i2, jk - 2, shift);
                                value = ((3.0 * Constants::SIGMA) / (2.0 * iObj.transSim.tstep()))
                                        * ((valin1 - valin2) - (4.0 / 3.0) * (valin1n1 - valin2n1)
                                           + (1.0 / 3.0) * (valin1n2 - valin2n2));
                            }
                        }
                        accumulator += firwindow.at(k) * value;
                    }
                    traces.back().data_.emplace_back(accumulator);
                }
            } else if (st == StorageType::Phase) {
                // Set the label for the plot
                traces.emplace_back(i.deviceLabel.value());
                traces.back().fileIndex = i.fIndex;
                traces.back().type_     = 'P';
                traces.back().data_.reserve(rows.size());
                // If the analysis type is phase
                if (iObj.argAnal == AnalysisType::Phase) {
                    // Push the FIR filtered values for each value on the time axis
                    for (const auto& [j, shift] : rows) { // j: Index of window center
                        // FIR filter phase
                        double accumulator = 0.;
                        for (int64_t k = 0; k < firsize; k++) { // k: Index used for the window
                            int64_t jk = j + halffirsize - k;   // jk: Index used for the data
                            // Sample only valid indices
                            if (jk < 0) {
                                jk = 0;
                            } else if (static_cast<size_t>(jk) >= xsize) {
                                jk = xsize - 1;
                            }
                            // Calculate individual phase sample
                            auto valin1  = i1 != -1 ? x.at(i1).value().at(jk - shift) : 0;
                            auto valin2  = i2 != -1 ? x.at(i2).value().at(jk - shift) : 0;
                            auto value   = valin1 - valin2;
                            accumulator += firwindow.at(k) * value;
                        }
                        traces.back().data_.emplace_back(accumulator);
                    }
                    // Else if the analysis type was voltage
                } else {
                    if (i.deviceLabel.value().at(3) == 'B' && vi != -1) {
                        // Push the FIR filtered values for each value on the time axis
                        for (const auto& [j, shift] : rows) { // j: Index of window center
                            // FIR filter phase
                            double accumulator = 0.;
                            for (int64_t k = 0; k < firsize; k++) { // k: Index used for the window
                                int64_t jk = j + halffirsize - k;   // jk: Index used for the data
                                // Sample only valid indices
                                if (jk < 0) {
                                    jk = 0;
                                } else if (static_cast<size_t>(jk) >= xsize) {
                                    jk = xsize - 1;
                                }
                                // Get individual phase sample
                                auto value   = x.at(vi).value().at(jk - shift);
                                accumulator += firwindow.at(k) * value;
                            }
                            traces.back().data_.emplace_back(accumulator);
                        }
                    } else {
                        // Calculate the phase for all points in time.
                        // This is required for proper integration in case of voltage analysis.
                        // It takes extra memory and time, so do it only if necessary.
                        std::vector<double> vectphase;
                        vectphase.reserve(xsize);
                        double phaseN1 = phase_at(i1, -1, 0) - phase_at(i2, -1, 0);
                        double phaseN2 = phase_at(i1, -2, 0) - phase_at(i2, -2, 0);
                        for (size_t j = 0; j < xsize; j++) {
                            auto valin1 = i1 != -1 ? x.at(i1).value().at(j) : 0;
                            auto valin2 = i2 != -1 ? x.at(i2).value().at(j) : 0;
                            auto value  = ((2.0 * iObj.transSim.tstep()) / (3.0 * Constants::SIGMA)) * (valin1 - valin2)
                                         + (4.0 / 3.0) * (phaseN1) - (1.0 / 3.0) * (phaseN2);
                            phaseN2 = phaseN1;
                            phaseN1 = value;
                            vectphase.emplace_back(value);
                        }
                        // Push the FIR filtered values for each value on the time axis
                        for (const auto& [j, shift] : rows) { // j: Index of window center
                            // FIR filter phase
                            double accumulator = 0.;
                            for (int64_t k = 0; k < firsize; k++) { // k: Index used for the window
                                int64_t jk = j + halffirsize - k;   // jk: Index used for the data
                                // Sample only valid indices
                                if (jk < 0) {
                                    jk = 0;
                                } else if (static_cast<size_t>(jk) >= xsize) {
                                    jk = xsize - 1;
                                }
                                // Get individual phase sample
                                auto value   = vectphase.at(jk);
                                accumulator += firwindow.at(k) * value;
                            }
                            traces.back().data_.emplace_back(accumulator);
                        }
                    }
                }
            } else if (st == StorageType::Current) {
                traces.emplace_back(i.deviceLabel.value());
                traces.back().fileIndex = i.fIndex;
                traces.back().type_     = 'I';
                traces.back().data_.reserve(rows.size());
                // Push the FIR filtered values for each value on the time axis
                for (const auto& [j, shift] : rows) { // j: Index of window center
                    // FIR filter current
                    double accumulator = 0.;
                    for (int64_t k = 0; k < firsize; k++) { // k: Index used for the window
                        int64_t jk = j + halffirsize - k;   // jk: Index used for the data
                        // Sample only valid indices
                        // Also apply index clipping to sourcegen in order to filter everything the same.
                        if (jk < 0) {
                            jk = 0;
                        } else if (static_cast<size_t>(jk) >= xsize) {
                            jk = xsize - 1;
                        }
                        // Get individual current sample
                        double value;
                        if (!i.sourceIndex) {
                            value = x.at(i1).value().at(jk - shift);
                        } else {
                            value = sObj.results.sourceCurrents.at(i.sourceIndex.value()).value().at(jk - shift);
                        }
                        accumulator += firwindow.at(k) * value;
                    }
                    traces.back().data_.emplace_back(accumulator);
                }
            }
            if (request.second) {
                auto& first = traces.at(traces.size() - 2).data_;
                const auto& second = traces.back().data_;
                for (size_t sample = 0; sample < first.size(); ++sample) { first.at(sample) -= second.at(sample); }
                traces.pop_back();
            }
            if (releaseHistory) {
                visit_indices(i, [&](int64_t index) {
                    auto& count = usage[static_cast<size_t>(index)];
                    if (count > 0 && --count == 0) { x[static_cast<size_t>(index)].reset(); }
                });
                if (i.sourceIndex) {
                    auto& count = sourceUsage[static_cast<size_t>(*i.sourceIndex)];
                    if (count > 0 && --count == 0) {
                        sObj.results.sourceCurrents[static_cast<size_t>(*i.sourceIndex)].reset();
                    }
                }
            }
            ++cc;
        }
        if (!iObj.argMin) {
            bar.complete();
            std::cout << "\n";
        }
    } else {
        std::vector<size_t> usage;
        if (releaseHistory) {
            usage.assign(x.size(), 0);
            for (const auto& node : mObj.nm) { ++usage[static_cast<size_t>(node.second)]; }
            for (size_t index = 0; index < x.size(); ++index) {
                if (x[index] && usage[index] == 0) { x[index].reset(); }
            }
        }
        ProgressBar bar;
        if (!iObj.argMin) {
            bar.set_bar_width(30);
            bar.fill_bar_progress_with("O");
            bar.fill_bar_remainder_with(" ");
            bar.set_status_text("Formatting Output");
            bar.set_total((float) mObj.nm.size());
            bar.create_thread();
        }
        int64_t cc = 0;
        for (const auto& i : mObj.nm) {
            if (!iObj.argMin) { bar.update(static_cast<float>(cc)); }
            if (iObj.argAnal == AnalysisType::Voltage) {
                traces.emplace_back("V(" + i.first + ")");
                traces.back().type_ = 'V';
            } else {
                traces.emplace_back("P(" + i.first + ")");
                traces.back().type_ = 'P';
            }
            // FIR filter, then push into trace
            auto xsize = x.at(i.second).value().size();
            for (const auto& [j, shift] : rows) {
                double accumulator = 0.;
                for (int64_t k = 0; k < firsize; k++) {
                    int64_t jk = j + halffirsize - k;
                    // Sample only valid indices
                    if (jk < 0) {
                        jk = 0;
                    } else if (static_cast<size_t>(jk) >= xsize) {
                        jk = xsize - 1;
                    }
                    accumulator += firwindow.at(k) * x.at(i.second).value().at(jk - shift);
                }
                traces.back().data_.emplace_back(accumulator);
            }
            if (releaseHistory) {
                auto& count = usage[static_cast<size_t>(i.second)];
                if (count > 0 && --count == 0) { x[static_cast<size_t>(i.second)].reset(); }
            }
            ++cc;
        }
        if (!iObj.argMin) {
            bar.update(100);
            bar.complete();
            std::cout << "\n";
        }
    }
    // Finite solved unknowns can overflow during conversion, filtering or subtraction.
    // Reject the complete result before any destination is opened or truncated.
    for (const auto& trace : traces) {
        for (size_t sample = 0; sample < trace.data_.size(); ++sample) {
            if (!std::isfinite(trace.data_.at(sample))) {
                Errors::output_errors(OutputErrors::NONFINITE_TRACE,
                    trace.name_ + " at output sample " + std::to_string(sample));
            }
        }
    }
}

void Output::format_csv_or_dat(const std::string& filename, const char& delimiter, bool argmin, int64_t fIndex) {
    std::vector<int64_t> tIndices = {0};
    for (auto i = 1; i < traces.size(); ++i) {
        if (traces.at(i).fileIndex == fIndex || fIndex == -1) { tIndices.emplace_back(i); }
    }
    std::ofstream outfile(filename);
    outfile << std::setprecision(15);
    if (outfile.is_open()) {
        for (auto i = 0; i < tIndices.size() - 1; ++i) { outfile << traces.at(tIndices.at(i)).name_ << delimiter; }
        outfile << traces.at(tIndices.at(tIndices.size() - 1)).name_ << "\n";
        ProgressBar bar;
        if (!argmin) {
            bar.set_bar_width(30);
            bar.fill_bar_progress_with("O");
            bar.fill_bar_remainder_with(" ");
            bar.set_status_text("Writing Output");
            bar.set_total((float) traces.at(0).data_.size());
            bar.create_thread();
        }
#ifdef JOSIM_HAVE_FLOAT_TO_CHARS
        if (FastText::suits(outfile)) {
            FastText text(outfile);
            for (size_t row = 0; row < traces.at(0).data_.size(); ++row) {
                if (!argmin) { bar.update(static_cast<float>(row)); }
                for (size_t col = 0; col < tIndices.size(); ++col) {
                    text.number(traces.at(tIndices[col]).data_.at(row), std::chars_format::scientific);
                    text.end_field(col + 1 == tIndices.size() ? '\n' : delimiter);
                }
            }
            text.flush();
        } else
#endif
        {
            for (auto j = 0; j < traces.at(0).data_.size(); ++j) {
                if (!argmin) { bar.update(static_cast<float>(j)); }
                for (auto i = 0; i < tIndices.size() - 1; ++i) {
                    outfile << std::scientific << std::setprecision(6) << traces.at(tIndices.at(i)).data_.at(j)
                            << delimiter;
                }
                outfile << std::scientific << std::setprecision(6)
                        << traces.at(tIndices.at(tIndices.size() - 1)).data_.at(j) << "\n";
            }
        }
        outfile.close();
        if (!outfile) { Errors::output_errors(OutputErrors::WRITE_FAILED, filename); }
        if (!argmin) {
            bar.complete();
            std::cout << "\n\n";
        }
    } else {
        Errors::output_errors(OutputErrors::CANNOT_OPEN_FILE, filename);
    }
}

// Writes the output to a standard spice raw file
void Output::format_raw(const std::string& filename, bool argmin, int64_t fIndex) {
    std::vector<int64_t> tIndices = {0};
    for (auto i = 1; i < traces.size(); ++i) {
        if (traces.at(i).fileIndex == fIndex || fIndex == -1) { tIndices.emplace_back(i); }
    }
    // Variable to store the total number of points to be saved
    int64_t       loopsize = 0;
    // Opens an output stream with provided file name
    std::ofstream outfile(filename);
    // Set the output presicion
    outfile << std::setprecision(6);
    // Ensure that the file could be opened
    if (outfile.is_open()) {
        // If the traces are not empty
        if (!traces.empty()) {
            // Write the rawfile preamble
            outfile << "Title: " << std::filesystem::path(filename).stem() << "\n";
            std::time_t result = std::time(nullptr);
            outfile << "Date: " << std::asctime(std::localtime(&result));
            outfile << "Plotname: Transient Analysis\n";
            outfile << "Flags: real\n";
            outfile << "No. Variables: " << tIndices.size() << "\n";
            loopsize = traces.at(0).data_.size();
            outfile << "No. Points: " << loopsize << "\n";
            outfile << "Command: JoSIM v" << VERSION << "\n";
            outfile << "Variables:\n";
            outfile << " 0 time Seconds\n";
            // Determine the variable name and type in a format acceptable for raw
            for (auto i = 1; i < tIndices.size(); ++i) {
                // Make a copy of the name so we can alter it
                std::string name = traces.at(tIndices.at(i)).name_;
                // Erase all the double quote characters
                name.erase(std::remove(name.begin(), name.end(), '\"'), name.end());
                // If this is a voltage variable
                if (traces.at(tIndices.at(i)).type_ == 'V') {
                    outfile << " " << i << " " << name << " Voltage\n";
                    // If this is a phase variable
                } else if (traces.at(tIndices.at(i)).type_ == 'P') {
                    outfile << " " << i << " " << name << " Phase\n";
                    // If this is a current variable
                } else if (traces.at(tIndices.at(i)).type_ == 'I') {
                    std::replace(name.begin(), name.end(), '|', '.');
                    name = name.substr(2);
                    name = name.substr(0, name.size() - 1);
                    // Append '#branch' since currents always flow in branches
                    outfile << " " << i << " " << name << "#branch Current\n";
                }
            }
            // Start filling the values
            outfile << "Values:\n";
            int64_t     pointSizeSpacing = std::to_string(loopsize).length() + 1;
            ProgressBar bar;
            if (!argmin) {
                bar.set_bar_width(30);
                bar.fill_bar_progress_with("O");
                bar.fill_bar_remainder_with(" ");
                bar.set_status_text("Writing Output");
                bar.set_total((float) loopsize);
                bar.create_thread();
            }
#ifdef JOSIM_HAVE_FLOAT_TO_CHARS
            if (FastText::suits(outfile)) {
                FastText text(outfile);
                for (int64_t i = 0; i < loopsize; ++i) {
                    if (!argmin) { bar.update(static_cast<float>(i)); }
                    const std::string point = std::to_string(i);
                    text.add(point);
                    for (size_t j = 0; j < tIndices.size(); ++j) {
                        text.spaces(static_cast<size_t>(pointSizeSpacing) - (j ? 0 : point.size()));
                        text.number(traces.at(tIndices[j]).data_.at(i), std::chars_format::general);
                        text.end_field('\n');
                    }
                }
                text.flush();
            } else
#endif
            for (int64_t i = 0; i < loopsize; ++i) {
                if (!argmin) { bar.update(static_cast<float>(i)); }
                // Point and time value
                outfile << std::left << std::setw(pointSizeSpacing) << i << traces.at(0).data_.at(i) << "\n";
                // Fill in rest of variable values
                for (auto j = 1; j < tIndices.size(); ++j) {
                    outfile << std::left << std::setw(pointSizeSpacing) << "" << traces.at(tIndices.at(j)).data_.at(i)
                            << "\n";
                }
            }
            if (!argmin) {
                bar.complete();
                std::cout << "\n\n";
            }
            // If the traces were empty (aka nothing to plot)
        } else if (traces.empty()) {
            // Complain about it
            Errors::output_errors(OutputErrors::NOTHING_SPECIFIED);
        }
        outfile.close();
        if (!outfile) { Errors::output_errors(OutputErrors::WRITE_FAILED, filename); }
        // If the file could not be opened for writing
    } else {
        // Complain about it
        Errors::output_errors(OutputErrors::CANNOT_OPEN_FILE, filename);
    }
}

void Output::format_cout(const bool& argMin) {
    if (!argMin) {
        for (auto i = 0; i < traces.size() - 1; ++i) { std::cout << traces.at(i).name_ << " "; }
        std::cout << traces.at(traces.size() - 1).name_ << "\n";
#ifdef JOSIM_HAVE_FLOAT_TO_CHARS
        const auto special = std::ios::left | std::ios::internal | std::ios::showpos | std::ios::uppercase;
        if (FastText::suits(std::cout) && !(std::cout.flags() & special) && std::cout.fill() == ' ') {
            FastText text(std::cout);
            for (size_t j = 0; j < traces.at(0).data_.size(); ++j) {
                for (size_t i = 0; i < traces.size(); ++i) {
                    text.number(traces[i].data_.at(j), std::chars_format::scientific, 15);
                    text.end_field(i + 1 == traces.size() ? '\n' : ' ');
                }
            }
            text.flush();
        } else
#endif
        for (auto j = 0; j < traces.at(0).data_.size(); ++j) {
            for (auto i = 0; i < traces.size() - 1; ++i) {
                std::cout << std::setw(15) << std::scientific << std::setprecision(6) << traces.at(i).data_.at(j)
                          << " ";
            }
            std::cout << std::setw(15) << std::scientific << std::setprecision(6)
                      << traces.at(traces.size() - 1).data_.at(j) << "\n";
        }
        std::cout.flush();
        if (!std::cout) { Errors::output_errors(OutputErrors::WRITE_FAILED, "standard output"); }
    }
}
