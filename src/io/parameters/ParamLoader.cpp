#include "io/parameters/ParamLoader.hpp"

#include "preprocessing/RNAProcessor.hpp"
#include "utils/FileUtils.hpp"
#include "utils/common.hpp"

#include <RNAstructure/constants.hpp>
#include <RNAstructure/params/parameter_set.hpp>

#include <cstddef>
#include <string>
#include <vector>

namespace knotergy {

namespace {

// RNAstructure's parameters are a folder and ViennaRNA's a file. Without -P, -EM decides.
PKFreeEnergyModel find_energy_model(const CLIArgs& args) {
    const PKFreeEnergyModel model = args.pk_free_energy_model;
    if (args.pk_free_param_path.empty()) return model;

    const bool is_folder = FileUtils::is_directory(args.pk_free_param_path);
    if (is_folder == (model != PKFreeEnergyModel::ViennaRNA2)) return model;
    if (args.pk_free_energy_model_explicitly_set) {
        THROW_ERROR(is_folder
                        ? "-EM VR needs a ViennaRNA parameter file, but -P is a folder."
                        : "-EM RS needs the folder of an RNAstructure set, but -P is a file.");
    }
    return is_folder ? PKFreeEnergyModel::efn2 : PKFreeEnergyModel::ViennaRNA2;
}

// Whether an RNAstructure set has a base besides A, C, G and U, so that -m has something to add.
bool has_modified_base(const rnastructure::Alphabet& alphabet) {
    for (std::size_t c = 0; c < alphabet.size(); ++c) {
        const auto code = static_cast<rnastructure::Code>(c);
        if (alphabet.can_interact(code) &&
            !RNAProcessor::has_unmodified_base(alphabet.symbols(code))) {
            return true;
        }
    }
    return false;
}

}  // namespace

vrna_md_param ParamLoader::load_vienna_params(const knotergy::CLIArgs& args) {
    const std::string& path = args.pk_free_param_path;
    if (FileUtils::is_file(path) && !FileUtils::has_vienna_header(path)) {
        THROW_ERROR("\"" + path +
                    "\" is not a ViennaRNA parameter file: it does not start with \"## RNAfold "
                    "parameter file v2.0\". For RNAstructure's parameters, -P takes the folder.");
    }
    return knotergy::ViennaParams::load_energy_parameters(
        args.pk_free_param_path, args.dangle, args.temperature, args.salt, args.disable_cache);
}

rnastructure_param ParamLoader::load_rnastructure_params(const knotergy::CLIArgs& args) {
    rnastructure::LoadOptions options;
    options.data_directory = args.pk_free_param_path;  // empty: turner2004
    options.temperature = args.temperature + rnastructure::kCelsiusToKelvin;

    if (args.load_default_mod_params) {
        // Every set in params/RNAstructure that has a modified base
        for (const auto& set : rnastructure::list_set_folders(default_rnastructure_param_path())) {
            if (has_modified_base(rnastructure::Alphabet::read(set.directory))) {
                options.modifications.emplace_back().directory = set.directory;
            }
        }
    }
    for (const std::string& path : args.mod_param_paths) {
        if (!FileUtils::is_directory(path)) {
            THROW_ERROR("\"" + path +
                        "\" cannot be added to RNAstructure's parameters (-P): -m has to be the "
                        "folder of an RNAstructure set too.");
        }
        if (!has_modified_base(rnastructure::Alphabet::read(path))) {
            THROW_ERROR("\"" + path + "\" has no modified base to add. Use it with -P instead.");
        }
        options.modifications.emplace_back().directory = path;
    }
    return knotergy::RNAstructureParams::load(options);
}

pk_param ParamLoader::load_pseudoknot_params(const knotergy::CLIArgs& args) {
    return knotergy::PseudoknotParams::load_pk_param(args.pseudo_param_path, args.round_method());
}

all_mod_params ParamLoader::load_modified_params(const knotergy::CLIArgs& args) {
    // Where two files have the same base the last one wins, so the default ones go first.
    std::vector<std::string> paths = args.mod_param_paths;
    if (args.load_default_mod_params) paths.insert(paths.begin(), default_mod_param_path());
    return knotergy::ModParams::load_modified_params(paths);
}

AllParams ParamLoader::load_all_params(const knotergy::CLIArgs& args) {
    const PKFreeEnergyModel model = find_energy_model(args);
    switch (model) {
        case PKFreeEnergyModel::ViennaRNA2:
            return AllParams(load_vienna_params(args), load_modified_params(args),
                             load_pseudoknot_params(args), model, args.pk_energy_model);
        case PKFreeEnergyModel::efn2:
        case PKFreeEnergyModel::enf2Simple: {
            const rnastructure_param rsp = load_rnastructure_params(args);
            return AllParams(rsp, RNAstructureParams::modified_bases(rsp),
                             load_pseudoknot_params(args), model, args.pk_energy_model);
        }
        default: THROW_ERROR("Unsupported pseudoknot free energy model.");
    }
}

}  // namespace knotergy
