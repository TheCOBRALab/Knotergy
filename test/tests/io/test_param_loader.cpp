// ParamLoader: -P and -m take paths to ViennaRNA's or RNAstructure's parameters, and -P decides
// which of the two they are.

#include "helpers/energy.hpp"

#include <energy/FoldingEnergy.hpp>
#include <io/input/CLIArgs.hpp>
#include <io/parameters/ParamLoader.hpp>

#include <filesystem>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace {

using knotergy::AllParams;
using knotergy::PKFreeEnergyModel;

const std::string sets = knotergy::default_rnastructure_param_path() + "/";
const std::string turner2004 = sets + "turner2004";
const std::string m6A_json = mod_folder + "/rna_mod_m6A_parameters.json";

AllParams load(std::vector<std::string> options) {
    options.insert(options.begin(), "Knotergy");
    std::vector<char*> argv;
    for (std::string& option : options) argv.push_back(option.data());

    knotergy::CLIArgs args;
    EXPECT_EQ(knotergy::CLIArgs::parse(static_cast<int>(argv.size()), argv.data(), args),
              knotergy::ParseStatus::Ok);
    return knotergy::ParamLoader::load_all_params(args);
}

void expect_error(const std::vector<std::string>& options, const std::string& part) {
    try {
        (void) load(options);
        ADD_FAILURE() << "no error, expected: " << part;
    } catch (const std::exception& error) {
        EXPECT_NE(std::string(error.what()).find(part), std::string::npos) << error.what();
    }
}

// What the preprocessing knows: modified symbol -> unmodified base.
using Symbols = std::map<std::string, std::string>;

Symbols symbols(const AllParams& params) {
    Symbols out;
    for (const knotergy::modified_base_param& base : params.mp_.get_all_params()) {
        out[base.modified_base()] = base.fallback_base();
    }
    return out;
}

// A program that uses Knotergy sets the options itself and has no command line to validate.
TEST(ParamLoader, OptionsWithoutACommandLine) {
    knotergy::ParamOptions options;
    EXPECT_EQ(knotergy::ParamLoader::load_all_params(options).pk_free_energy_model_,
              PKFreeEnergyModel::ViennaRNA2);
    options.set_energy_model("RS");
    options.temperature = 25;
    EXPECT_EQ(knotergy::ParamLoader::load_all_params(options).pk_free_energy_model_,
              PKFreeEnergyModel::efn2);
    EXPECT_THROW(options.set_energy_model("XX"), knotergy::DetailedException);

    const auto expect_error = [](const knotergy::ParamOptions& wrong) {
        EXPECT_THROW((void) knotergy::ParamLoader::load_all_params(wrong),
                     knotergy::DetailedException);
    };
    knotergy::ParamOptions no_file;  // was replaced by the default parameters without a word
    no_file.pk_free_param_path = "does_not_exist.par";
    expect_error(no_file);
    knotergy::ParamOptions no_mod_file;
    no_mod_file.mod_param_paths = {"does_not_exist.json"};
    expect_error(no_mod_file);
    knotergy::ParamOptions no_rounding_method;
    no_rounding_method.round_value = 9;
    expect_error(no_rounding_method);
}

TEST(ParamLoader, FileIsViennaRNA) {
    const AllParams params = load({"-P", turner_file, "-d", "1", "-T", "25"});
    EXPECT_EQ(params.pk_free_energy_model_, PKFreeEnergyModel::ViennaRNA2);
    EXPECT_EQ(params.vp_.get_source_info().resolved_name, "rna_turner2004");
    EXPECT_EQ(params.vp_.md.dangles, 1);
    EXPECT_DOUBLE_EQ(params.vp_.md.temperature, 25.0);
    EXPECT_EQ(load({"-P", turner_file}).vp_.p->MLclosing, 930);

    const AllParams defaults = load({});
    EXPECT_EQ(defaults.pk_free_energy_model_, PKFreeEnergyModel::ViennaRNA2);
    EXPECT_EQ(defaults.vp_.p->MLclosing, 339);  // Dirks & Pierce 2009
    EXPECT_TRUE(defaults.mp_.empty());
}

TEST(ParamLoader, FolderIsRNAstructure) {
    const std::vector<std::vector<std::string>> command_lines = {
        {"-P", turner2004}, {"-P", turner2004 + "/", "-EM", "RS"}, {"-EM", "RS"}};
    for (const std::vector<std::string>& options : command_lines) {
        const AllParams params = load(options);
        EXPECT_EQ(params.pk_free_energy_model_, PKFreeEnergyModel::efn2);
        EXPECT_EQ(params.rsp_.data.base().name(), "turner2004");
        EXPECT_TRUE(params.mp_.empty());
    }
    EXPECT_NEAR(load({"-P", turner2004, "-T", "25"}).rsp_.data.temperature(), 298.15, 1e-9);
}

TEST(ParamLoader, ModifiedBasesHaveTheTypeOfTheParameters) {
    EXPECT_EQ(symbols(load({"-m", m6A_json})), (Symbols{{"6", "A"}}));
    EXPECT_EQ(load({"-m"}).mp_.size(), 8U);

    EXPECT_EQ(symbols(load({"-P", turner2004, "-m", sets + "m6A"})),
              (Symbols{{"6", "A"}, {"M", "A"}}));
    const AllParams two = load({"-P", turner2004, "-m", sets + "m6A", "-m", sets + "Ψ"});
    EXPECT_EQ(two.rsp_.get_source_info().resolved_name, "turner2004 + m6A + Ψ");

    // Without a path: every set in params/RNAstructure with a modified base, wherever -P is.
    // M is m6A in one of them and m1Ψ in another, so it is neither.
    EXPECT_EQ(symbols(load({"-m", "-P", turner2004})),
              (Symbols{{"6", "A"}, {"P", "U"}, {"1", "U"}}));
}

// Two files for one base: -m uses the default one, and the other one when it is named.
TEST(ParamLoader, FilesThatAreNotTheDefaultHaveToBeNamed) {
    const std::string shabangu = mod_folder + "/rna_mod_pseudouridine_shabangu_parameters.json";
    const auto name_of_p = [](const AllParams& params) {
        return params.mp_.get_modified_base_param("P")->name();
    };
    EXPECT_EQ(name_of_p(load({"-m"})), "Pseudouridine (P)");
    EXPECT_EQ(name_of_p(load({"-m", mod_folder})), "Pseudouridine (P)");
    EXPECT_EQ(load({"-m", mod_folder}).mp_.size(), 8U);
    EXPECT_EQ(name_of_p(load({"-m", shabangu})), "Pseudouridine, Shabangu et al. 2025 (P)");

    // It replaces the default one
    const AllParams both = load({"-m", "-m", shabangu});
    EXPECT_EQ(name_of_p(both), "Pseudouridine, Shabangu et al. 2025 (P)");
    EXPECT_EQ(both.mp_.size(), 8U);
}

TEST(ParamLoader, FolderWithTwoFilesForOneBase) {
    const std::filesystem::path folder =
        std::filesystem::temp_directory_path() / "knotergy_two_files_for_one_base";
    std::filesystem::remove_all(folder);
    std::filesystem::create_directory(folder);
    std::filesystem::copy_file(m6A_json, folder / "a.json");
    std::filesystem::copy_file(m6A_json, folder / "b.json");
    expect_error({"-m", folder.string()}, "has two files for the modified base '6'");
    std::filesystem::remove_all(folder);
}

// A set can have its modified base built in, like efn2 --alphabet m6A.
TEST(ParamLoader, ModifiedBasesOfTheBaseSet) {
    EXPECT_EQ(symbols(load({"-P", sets + "m6A"})), (Symbols{{"6", "A"}, {"M", "A"}}));
    EXPECT_EQ(symbols(load({"-P", sets + "Ψ"})), (Symbols{{"P", "U"}}));
    EXPECT_EQ(symbols(load({"-P", sets + "m1Ψ_full"})), (Symbols{{"1", "U"}, {"M", "U"}}));
    EXPECT_EQ(symbols(load({"-P", sets + "m6A", "-m"})),
              (Symbols{{"6", "A"}, {"M", "A"}, {"P", "U"}, {"1", "U"}}));
}

// Energies of RNAstructure 6.6's efn2, as in test_folding_energy.cpp, without any JSON file.
TEST(ParamLoader, RNAstructureParametersAreReadyToUse) {
    const AllParams params = load({"-P", turner2004, "-m", sets + "m6A"});
    EXPECT_EQ(knotergy::FoldingEnergy("AGGAC6AAAGUCCU", params).hairpin(4, 9), 410);
    const knotergy::FoldingEnergy in_stem("GG6CAAAAGUCC", params);
    EXPECT_EQ(in_stem.internal(0, 11, 1, 10), -330);
    EXPECT_EQ(in_stem.internal(1, 10, 2, 9), -180);
    EXPECT_EQ(in_stem.rna().get_sequence(), "GGACAAAAGUCC");
}

TEST(ParamLoader, ParametersOfTheOtherType) {
    expect_error({"-EM", "VR", "-P", turner2004}, "-EM VR needs a ViennaRNA parameter file");
    expect_error({"-EM", "RS", "-P", turner_file},
                 "-EM RS needs the folder of an RNAstructure set");
    expect_error({"-P", turner2004, "-m", m6A_json},
                 "cannot be added to RNAstructure's parameters");
    expect_error({"-P", turner2004, "-m", mod_folder}, "No RNAstructure parameter set in");
    expect_error({"-P", turner_file, "-m", sets + "m6A"},
                 "can only be added to an RNAstructure set");
    // ViennaRNA would read this file and keep its built-in values.
    expect_error({"-P", turner2004 + "/rna.stack.dg"}, "is not a ViennaRNA parameter file");
}

TEST(ParamLoader, ParametersWithoutEffect) {
    // U is Ψ itself in this set, so there is no other base to add.
    expect_error({"-P", turner2004, "-m", sets + "Ψ_full"}, "has no modified base to add");
    // No enthalpies, so no other temperature than 37 degrees
    expect_error({"-P", turner2004, "-m", sets + "m6A", "-T", "25"}, "cannot be rescaled");
}

}  // namespace
