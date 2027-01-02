#pragma once

#include "io/output/EnergyBreakdown.hpp"
#include "io/parameters/ParamOptions.hpp"
#include "preprocessing/RNAProcessor.hpp"
#include "utils/common.hpp"

#include <string>
#include <vector>

namespace knotergy {

// What the caller should do once the command line has been read.
enum class ParseStatus {
    Ok,           // Carry on; the CLIArgs instance is populated.
    ExitSuccess,  // A terminal flag such as --help or --version was handled.
    ExitFailure,  // The command line was malformed; a message was already printed.
};

// Every setting Knotergy takes from the command line.
// Settings for the parameters are in ParamOptions.
struct CLIArgs : ParamOptions {
    // Input.
    std::string sequence;
    std::string structure;
    std::string input_file;

    // Behaviour.
    int jobs = 1;  // Number of parallel jobs to run. Default is 1
    VerbosityLevel verbosity = VerbosityLevel::Quiet;
    bool show_input = false;
    Convert convert = Convert::None;  // U to T or T to U

    // Reads argv into `out`. Problems are reported on stderr, so the caller
    // only has to act on the returned status.
    static ParseStatus parse(int argc, char** argv, CLIArgs& out);

    // Prompts on stdin for whichever of sequence/structure is still missing,
    // unless an input file was supplied.
    void prompt_for_missing_input();

    // Checks that referenced files exist and numeric options are in range.
    // Reports on stderr and returns false when something is wrong.
    bool validate() const;
};

// Prints the usage block to stdout.
void print_help();

// True when -v/--verbose appears anywhere in argv. Checked before parsing so
// that a failure during parsing can still honour the flag.
bool has_verbose_flag(int argc, char** argv);

}  // namespace knotergy
