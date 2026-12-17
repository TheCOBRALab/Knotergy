#include "io/parameters/ParamLoader.hpp"

namespace knotergy {

vrna_md_param ParamLoader::load_vienna_params(const knotergy::CLIArgs& args) {
    return knotergy::ViennaParams::load_energy_parameters(
        args.pk_free_param_path, args.dangle, args.temperature, args.salt, args.disable_cache);
}

rnastructure_param ParamLoader::load_rnastructure_params(const knotergy::CLIArgs& args) {
    return knotergy::RNAstructureParams::load(args.pk_free_param_path);
}

pk_param ParamLoader::load_pseudoknot_params(const knotergy::CLIArgs& args) {
    return knotergy::PseudoknotParams::load_pk_param(args.pseudo_param_path, args.round_method());
}

all_mod_params ParamLoader::load_modified_params(const knotergy::CLIArgs& args) {
    return knotergy::ModParams::load_modified_params(args.mod_param_paths);
}

AllParams ParamLoader::load_all_params(const knotergy::CLIArgs& args) {
    switch (args.pk_free_energy_model) {
        case PKFreeEnergyModel::ViennaRNA2:
            return AllParams(load_vienna_params(args), load_modified_params(args),
                             load_pseudoknot_params(args), args.pk_free_energy_model,
                             args.pk_energy_model);
        case PKFreeEnergyModel::efn2:
        case PKFreeEnergyModel::enf2Simple:
            return AllParams(load_rnastructure_params(args), load_modified_params(args),
                             load_pseudoknot_params(args), args.pk_free_energy_model,
                             args.pk_energy_model);
        default: THROW_ERROR("Unsupported pseudoknot free energy model.");
    }
}

}  // namespace knotergy
