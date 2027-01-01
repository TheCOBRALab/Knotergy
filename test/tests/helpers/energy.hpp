#pragma once

#include <energy/ComputeEnergy.hpp>
#include <gtest/gtest.h>
#include <io/input/RNAInputManager.hpp>
#include <io/parameters/ModParams.hpp>
#include <loop_tree/LoopFactory.hpp>
#include <preprocessing/ProcessedRNAEntry.hpp>
#include <preprocessing/RNAEntry.hpp>
#include <preprocessing/RNAProcessor.hpp>
#include <utils/common.hpp>

#include <string>
#include <vector>

const std::string DP_file =
    knotergy::FileUtils::resolve_data_path("params/ViennaRNA/rna_DirksPierce09.par");
const std::string turner_file =
    knotergy::FileUtils::resolve_data_path("params/ViennaRNA/rna_turner2004.par");
const std::string pkp_file =
    knotergy::FileUtils::resolve_data_path("params/pseudo/rna_pk_DirksPierce09.json");
const std::string mod_folder = knotergy::FileUtils::resolve_data_path("params/modified_bases");

inline static double get_energy(std::string sequence, std::string structure, int dangle = 2,
                                int round = 0, std::string param_file = turner_file,
                                std::string pseudoknot_param_file = pkp_file,
                                std::string mod_param_file = mod_folder) {
    knotergy::RoundMethod round_method =
        static_cast<knotergy::RoundMethod>(round);  // Load parameters
    knotergy::vrna_md_param vp = knotergy::ViennaParams::load_energy_parameters(param_file, dangle);
    knotergy::pk_param pkp =
        knotergy::PseudoknotParams::load_pk_param(pseudoknot_param_file, round_method);
    std::vector<knotergy::modified_base_param> mod_params =
        knotergy::ModParams::load_modified_energy_parameters(mod_param_file);

    knotergy::all_mod_params mp{mod_params};

    // pre-process RNA entry
    knotergy::RNAEntry rna("test", sequence, structure);
    knotergy::ProcessedRNAEntry processed_rna(
        knotergy::RNAProcessor::process_rna(std::move(rna), mp));

    // build loop tree
    knotergy::LoopFactory factory(processed_rna);

    // compute energy
    const knotergy::AllParams params(vp, mp, pkp);
    knotergy::ComputeEnergy energy(factory.get_root_node(), processed_rna, params);

    return energy.getEnergy();
}

inline static double get_energy(knotergy::RNAEntry rna, int dangle = 2, int round = 0,
                                std::string param_file = turner_file,
                                std::string pseudoknot_param_file = pkp_file,
                                std::string mod_param_file = mod_folder) {
    return get_energy(rna.sequence, rna.structure, dangle, round, param_file, pseudoknot_param_file,
                      mod_param_file);
}

inline static double get_energy(std::string sequence, std::string structure,
                                std::string param_file = turner_file) {
    const int dangle = 2;
    const int round = 0;
    return get_energy(sequence, structure, dangle, round, param_file);
}

// Knotergy's view of a sequence: the unmodified sequence plus the modified symbols.
inline knotergy::ProcessedRNAEntry process(const std::string& sequence,
                                           const std::string& structure) {
    std::vector<knotergy::modified_base_param> json_params =
        knotergy::ModParams::load_modified_energy_parameters(mod_folder);
    const knotergy::all_mod_params mp{json_params};
    return knotergy::RNAProcessor::process_rna(knotergy::RNAEntry("test", sequence, structure), mp);
}
