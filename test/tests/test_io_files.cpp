#include "test_utils.hpp"

namespace {

double pipeline(std::string input_file, std::string param_file,
                std::string pseudoknot_param_file = pkp_file) {
    knotergy::vrna_md_param vp = knotergy::ViennaParams::load_energy_parameters(param_file);
    knotergy::pk_param pkp = knotergy::PseudoknotParams::load_pk_param(pseudoknot_param_file);
    knotergy::RNAEntry rna = knotergy::RNAInputManager::get_all_inputs(input_file, "", "").front();
    knotergy::ProcessedRNAEntry processed_rna(knotergy::RNAProcessor::process_rna(std::move(rna)));
    knotergy::LoopFactory factory(processed_rna);
    knotergy::all_mod_params mp;  // empty for no modified bases
    const knotergy::AllParams params(vp, mp, pkp);
    knotergy::ComputeEnergy energy(factory.get_root_node(), processed_rna, params);

    return energy.getEnergy();
}

TEST(IO_InputFile, tree_construction_overflow) {
    const std::string input_file =
        "../../test/tests/input_files/loop_tree_destructor_overflow_test.txt";

    double turner_energy = pipeline(input_file, turner_file);

    EXPECT_NEAR(turner_energy, -22492.70, 0.0005);  // Turner 2004
}

// Two parameter files that are loaded in one run with the same dangle model, temperature and
// salt. ThermoRNA 0.2.2 and older returned the first one's values for the second.
TEST(IO_ParamFile, each_file_gets_its_own_values) {
    const bool disable_cache = true;  // the files are read and scaled, not taken from the cache
    const knotergy::vrna_md_param dp =
        knotergy::ViennaParams::load_energy_parameters(DP_file, 2, 37.0, 1.021, disable_cache);
    const knotergy::vrna_md_param turner =
        knotergy::ViennaParams::load_energy_parameters(turner_file, 2, 37.0, 1.021, disable_cache);

    EXPECT_EQ(dp.p->MLclosing, 339);
    EXPECT_EQ(dp.p->MLintern[1], 3);
    EXPECT_EQ(turner.p->MLclosing, 930);
    EXPECT_EQ(turner.p->MLintern[1], -90);
}

}  // namespace