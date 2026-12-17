#pragma once

#include "io/output/EnergyBreakdown.hpp"
#include "io/parameters/AllParams.hpp"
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
struct CLIArgs {
    // Input.
    std::string sequence;
    std::string structure;
    std::string input_file;

    // Parameter files.
    std::string pk_free_param_path;
    std::string pseudo_param_path = default_pk_param_path();
    std::vector<std::string> mod_param_paths;
    bool load_default_mod_params = false;  // True when -m is given with no path.

    // Energy model.
    double temperature = 37.0;  // Celsius.
    double salt = 1.021;        // M
    int dangle = 2;
    int round_value = 0;  // 0 means no rounding; see RoundMethod.
    int jobs = 1;         // Number of parallel jobs to run. Default is 1
    PKFreeEnergyModel pk_free_energy_model = PKFreeEnergyModel::ViennaRNA2;
    PKEnergyModel pk_energy_model = PKEnergyModel::DP09;
    bool pk_free_energy_model_explicitly_set = false;
    bool pk_energy_model_explicitly_set = false;

    // Behaviour.
    VerbosityLevel verbosity = VerbosityLevel::Quiet;
    bool efn2_correction = false;
    bool show_input = false;
    bool disable_cache = false;
    bool pk_dangles = false;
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

    RoundMethod round_method() const { return static_cast<RoundMethod>(round_value); }
};

// Prints the usage block to stdout.
void print_help();

// True when -v/--verbose appears anywhere in argv. Checked before parsing so
// that a failure during parsing can still honour the flag.
bool has_verbose_flag(int argc, char** argv);

}  // namespace knotergy
