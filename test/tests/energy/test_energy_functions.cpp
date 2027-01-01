// EnergyFunctions, which asks ViennaRNA or RNAstructure for the energy of a loop, and DangleEnergy,
// which decides what stacks on the helices of an external or multibranch loop.

#include "helpers/energy.hpp"

#include <energy/EnergyFunctions.hpp>
#include <energy/vienna/ViennaFunctions.hpp>
#include <energy/vienna/modified_bases/ModBaseUtils.hpp>
#include <energy/vienna/modified_bases/ModHairpin.hpp>
#include <energy/vienna/modified_bases/ModInternal.hpp>
#include <io/parameters/AllParams.hpp>

#include <cstddef>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

using knotergy::DangleModel;

TEST(EnergyFunctions, HairpinFollowsTheSelectedModel) {
    knotergy::vrna_md_param vp = knotergy::ViennaParams::load_energy_parameters(turner_file, 2);
    const knotergy::pk_param pkp =
        knotergy::PseudoknotParams::load_pk_param(pkp_file, knotergy::RoundMethod::None);
    std::vector<knotergy::modified_base_param> json_params =
        knotergy::ModParams::load_modified_energy_parameters(mod_folder);
    const knotergy::all_mod_params mp{json_params};
    const knotergy::rnastructure_param rsp =
        knotergy::RNAstructureParams::load("turner2004", {"m6A"});

    const knotergy::ProcessedRNAEntry rna = process("GG6CAAAAGUCC", "((((....))))");
    const std::string& sequence = rna.get_sequence();
    const std::vector<std::string_view>& mod_sequence = rna.get_modified_sequence();
    bool is_inf = false;

    knotergy::AllParams vienna_params(vp, rsp, mp, pkp, knotergy::PKFreeEnergyModel::ViennaRNA2);
    knotergy::AllParams rs_params(vp, rsp, mp, pkp, knotergy::PKFreeEnergyModel::efn2);
    knotergy::EnergyFunctions vienna_energy(vienna_params);
    knotergy::EnergyFunctions rs_energy(rs_params);

    // ViennaRNA with unmodified input
    EXPECT_EQ(vienna_energy.hairpin(3, 8, sequence, {}, is_inf),
              knotergy::ViennaFunctions::hairpin_energy(3, 8, sequence, is_inf, vp));

    // ViennaRNA with the JSON modified-base corrections
    EXPECT_EQ(vienna_energy.hairpin(3, 8, sequence, mod_sequence, is_inf),
              knotergy::ModHairpin::find_mod_hairpin_energy(3, 8, sequence, mod_sequence, vp, mp,
                                                            is_inf));

    // RNAstructure selected explicitly
    EXPECT_EQ(rs_energy.hairpin(3, 8, sequence, mod_sequence, is_inf), 410);
    EXPECT_FALSE(is_inf);
}

TEST(EnergyFunctions, InternalFollowsTheSelectedModel) {
    knotergy::vrna_md_param vp = knotergy::ViennaParams::load_energy_parameters(turner_file, 2);
    const knotergy::pk_param pkp =
        knotergy::PseudoknotParams::load_pk_param(pkp_file, knotergy::RoundMethod::None);
    std::vector<knotergy::modified_base_param> json_params =
        knotergy::ModParams::load_modified_energy_parameters(mod_folder);
    const knotergy::all_mod_params mp{json_params};
    const knotergy::rnastructure_param rsp =
        knotergy::RNAstructureParams::load("turner2004", {"m6A"});

    // 1x1 loop closed by pair 4-17, with an m6A-U pair before it (efn2 -a m6A -w: 0.9)
    const knotergy::ProcessedRNAEntry rna = process("GG6CAGCCAAAAGGCAGUCC", "((((.(((....))).))))");
    const std::string& sequence = rna.get_sequence();
    const std::vector<std::string_view>& mod_sequence = rna.get_modified_sequence();

    knotergy::AllParams vienna_params(vp, rsp, mp, pkp, knotergy::PKFreeEnergyModel::ViennaRNA2);
    knotergy::AllParams rs_params(vp, rsp, mp, pkp, knotergy::PKFreeEnergyModel::efn2);
    knotergy::EnergyFunctions vienna_energy(vienna_params);
    knotergy::EnergyFunctions rs_energy(rs_params);

    // ViennaRNA with unmodified input
    EXPECT_EQ(vienna_energy.internal(3, 16, 5, 14, sequence, {}),
              knotergy::ViennaFunctions::internal_loop_energy(3, 16, 5, 14, sequence, vp));

    // ViennaRNA with the JSON modified-base corrections
    EXPECT_EQ(vienna_energy.internal(3, 16, 5, 14, sequence, mod_sequence),
              knotergy::ModInternal::find_mod_internal_energy(3, 16, 5, 14, mod_sequence, sequence,
                                                              vp, mp));

    // RNAstructure selected explicitly
    EXPECT_EQ(rs_energy.internal(3, 16, 5, 14, sequence, mod_sequence), 90);
}

TEST(EnergyFunctions, DanglesFollowTheSelectedModel) {
    knotergy::vrna_md_param vp = knotergy::ViennaParams::load_energy_parameters(turner_file, 2);
    const knotergy::pk_param pkp =
        knotergy::PseudoknotParams::load_pk_param(pkp_file, knotergy::RoundMethod::None);
    std::vector<knotergy::modified_base_param> json_params =
        knotergy::ModParams::load_modified_energy_parameters(mod_folder);
    const knotergy::all_mod_params mp{json_params};
    const knotergy::rnastructure_param rsp =
        knotergy::RNAstructureParams::load("turner2004", {"m6A"});

    // m6A on both sides of an A-U pair: outside it, at the end of a helix (pair 1-12), and
    // inside it, where it closes a multibranch loop (pair 1-32). The JSON file has both dangles.
    const std::string helix = ".((((....)))).";
    const std::string multiloop = "((..((((....))))..((((....))))..))";
    const knotergy::ProcessedRNAEntry rna = process("6AGACAAAAGUCU6", helix);
    const knotergy::ProcessedRNAEntry closed =
        process("GU6NGGACAAAAGUCCNNGGACAAAAGUCCN6AC", multiloop);
    // The same sequences without modified bases, as ViennaRNA alone sees them
    const knotergy::ProcessedRNAEntry plain_rna =
        knotergy::RNAProcessor::process_rna(knotergy::RNAEntry("test", rna.get_sequence(), helix));
    const knotergy::ProcessedRNAEntry plain_closed = knotergy::RNAProcessor::process_rna(
        knotergy::RNAEntry("test", closed.get_sequence(), multiloop));
    const knotergy::all_mod_params no_mods;

    knotergy::AllParams vienna_params(vp, rsp, mp, pkp, knotergy::PKFreeEnergyModel::ViennaRNA2);
    knotergy::AllParams rs_params(vp, rsp, mp, pkp, knotergy::PKFreeEnergyModel::efn2);
    knotergy::EnergyFunctions vienna_energy(vienna_params);
    knotergy::EnergyFunctions rs_energy(rs_params);
    const auto d5 = [&](knotergy::EnergyFunctions& energy, const knotergy::ProcessedRNAEntry& entry,
                        std::size_t i, std::size_t j, bool is_closing) {
        return energy.d5(i, j, entry.get_sequence(), entry.get_modified_sequence(), is_closing);
    };
    const auto d3 = [&](knotergy::EnergyFunctions& energy, const knotergy::ProcessedRNAEntry& entry,
                        std::size_t i, std::size_t j, bool is_closing) {
        return energy.d3(i, j, entry.get_sequence(), entry.get_modified_sequence(), is_closing);
    };

    // ViennaRNA with unmodified input: its tables, as the modified-base code reads them when
    // nothing is modified
    const int vienna_d5 = d5(vienna_energy, plain_rna, 1, 12, false);
    const int vienna_d3 = d3(vienna_energy, plain_rna, 1, 12, false);
    EXPECT_EQ(vienna_d5, knotergy::ModBaseUtils::get_dangle5_energy(1, 12, plain_rna, vp, no_mods));
    EXPECT_EQ(vienna_d3, knotergy::ModBaseUtils::get_dangle3_energy(1, 12, plain_rna, vp, no_mods));
    EXPECT_EQ(d5(vienna_energy, plain_closed, 1, 32, true),
              knotergy::ModBaseUtils::get_dangle5_energy(1, 32, plain_closed, vp, no_mods, true));
    EXPECT_EQ(d3(vienna_energy, plain_closed, 1, 32, true),
              knotergy::ModBaseUtils::get_dangle3_energy(1, 32, plain_closed, vp, no_mods, true));

    // ViennaRNA with the JSON modified-base parameters
    EXPECT_EQ(d5(vienna_energy, rna, 1, 12, false),
              knotergy::ModBaseUtils::get_dangle5_energy(1, 12, rna, vp, mp));
    EXPECT_EQ(d3(vienna_energy, rna, 1, 12, false),
              knotergy::ModBaseUtils::get_dangle3_energy(1, 12, rna, vp, mp));
    EXPECT_EQ(d5(vienna_energy, closed, 1, 32, true),
              knotergy::ModBaseUtils::get_dangle5_energy(1, 32, closed, vp, mp, true));
    EXPECT_EQ(d3(vienna_energy, closed, 1, 32, true),
              knotergy::ModBaseUtils::get_dangle3_energy(1, 32, closed, vp, mp, true));
    EXPECT_NE(d5(vienna_energy, rna, 1, 12, false), vienna_d5);
    EXPECT_NE(d3(vienna_energy, rna, 1, 12, false), vienna_d3);

    // RNAstructure selected explicitly (efn2 -a m6A -w, see
    // RNAstructureEnergies.DanglesWithModifiedBases)
    EXPECT_EQ(d5(rs_energy, rna, 1, 12, false), -90);
    EXPECT_EQ(d3(rs_energy, rna, 1, 12, false), -100);
    EXPECT_EQ(d5(rs_energy, closed, 1, 32, true), -90);
    EXPECT_EQ(d3(rs_energy, closed, 1, 32, true), -100);
}

TEST(EnergyFunctions, MismatchAndTerminalFollowTheSelectedModel) {
    knotergy::vrna_md_param vp = knotergy::ViennaParams::load_energy_parameters(turner_file, 2);
    const knotergy::pk_param pkp =
        knotergy::PseudoknotParams::load_pk_param(pkp_file, knotergy::RoundMethod::None);
    std::vector<knotergy::modified_base_param> json_params =
        knotergy::ModParams::load_modified_energy_parameters(mod_folder);
    const knotergy::all_mod_params mp{json_params};
    const knotergy::rnastructure_param rsp =
        knotergy::RNAstructureParams::load("turner2004", {"m6A"});

    // m6A on both sides of a G-C pair: at the end of a helix (pair 1-12) and where it closes a
    // multibranch loop (pair 1-32). And a helix that ends in an m6A-U pair (1-12).
    const std::string helix = ".((((....)))).";
    const std::string multiloop = "((..((((....))))..((((....))))..))";
    const knotergy::ProcessedRNAEntry rna = process("6GGACAAAAGUCC6", helix);
    const knotergy::ProcessedRNAEntry closed =
        process("GC6NGGACAAAAGUCCNNGGACAAAAGUCCN6GC", multiloop);
    const knotergy::ProcessedRNAEntry end = process("A6GACAAAAGUCUA", helix);
    // The same sequences without modified bases, as ViennaRNA alone sees them
    const knotergy::ProcessedRNAEntry plain_rna =
        knotergy::RNAProcessor::process_rna(knotergy::RNAEntry("test", rna.get_sequence(), helix));
    const knotergy::ProcessedRNAEntry plain_closed = knotergy::RNAProcessor::process_rna(
        knotergy::RNAEntry("test", closed.get_sequence(), multiloop));
    const knotergy::all_mod_params no_mods;

    knotergy::AllParams vienna_params(vp, rsp, mp, pkp, knotergy::PKFreeEnergyModel::ViennaRNA2);
    knotergy::AllParams rs_params(vp, rsp, mp, pkp, knotergy::PKFreeEnergyModel::efn2);
    knotergy::EnergyFunctions vienna_energy(vienna_params);
    knotergy::EnergyFunctions rs_energy(rs_params);
    const auto mismatch = [&](knotergy::EnergyFunctions& energy,
                              const knotergy::ProcessedRNAEntry& entry, std::size_t i,
                              std::size_t j, bool is_external, bool is_closing) {
        return energy.mismatch(i, j, entry.get_sequence(), entry.get_modified_sequence(),
                               is_external, is_closing);
    };
    const auto terminal = [&](knotergy::EnergyFunctions& energy, bool is_closing,
                              bool modified = true) {
        return energy.terminal(
            1, 12, end.get_sequence(),
            modified ? end.get_modified_sequence() : std::vector<std::string_view>{}, is_closing);
    };

    // ViennaRNA with unmodified input: its tables, as the modified-base code reads them when
    // nothing is modified
    const int vienna_mismatch = mismatch(vienna_energy, plain_rna, 1, 12, true, false);
    EXPECT_EQ(vienna_mismatch,
              knotergy::ModBaseUtils::get_mismatch_energy(1, 12, plain_rna, vp, no_mods, true));
    EXPECT_EQ(mismatch(vienna_energy, plain_rna, 1, 12, false, false),
              knotergy::ModBaseUtils::get_mismatch_energy(1, 12, plain_rna, vp, no_mods, false));
    EXPECT_EQ(
        mismatch(vienna_energy, plain_closed, 1, 32, false, true),
        knotergy::ModBaseUtils::get_mismatch_energy(1, 32, plain_closed, vp, no_mods, false, true));
    EXPECT_EQ(terminal(vienna_energy, false, false),
              vp.p->TerminalAU);  // the unmodified pair is A-U
    EXPECT_EQ(terminal(vienna_energy, true, false), vp.p->TerminalAU);

    // ViennaRNA with the JSON modified-base parameters
    EXPECT_EQ(mismatch(vienna_energy, rna, 1, 12, true, false),
              knotergy::ModBaseUtils::get_mismatch_energy(1, 12, rna, vp, mp, true));
    EXPECT_EQ(mismatch(vienna_energy, rna, 1, 12, false, false),
              knotergy::ModBaseUtils::get_mismatch_energy(1, 12, rna, vp, mp, false));
    EXPECT_EQ(mismatch(vienna_energy, closed, 1, 32, false, true),
              knotergy::ModBaseUtils::get_mismatch_energy(1, 32, closed, vp, mp, false, true));
    EXPECT_NE(mismatch(vienna_energy, rna, 1, 12, true, false), vienna_mismatch);
    EXPECT_EQ(terminal(vienna_energy, false),
              0);  // the JSON file has no penalty for the end of an m6A-U pair
    EXPECT_EQ(terminal(vienna_energy, true), 0);

    // RNAstructure selected explicitly. efn2 -a m6A -w: Exterior loop = -1.8 with
    // the m6As and 0.0 with N; Multiloop = 5.7 and 7.5; Exterior loop = 0.0 for N6GACAAAAGUCUN.
    EXPECT_EQ(mismatch(rs_energy, rna, 1, 12, true, false), -180);
    EXPECT_EQ(mismatch(rs_energy, closed, 1, 32, false, true), -180);
    EXPECT_EQ(terminal(rs_energy, false), 0);
    // Without m6A, the end of an A-U helix costs 0.5 (Exterior loop = 0.5 for AGACAAAAGUCU).
    const knotergy::ProcessedRNAEntry au = process("AGACAAAAGUCU", "((((....))))");
    EXPECT_EQ(rs_energy.terminal(0, 11, au.get_sequence(), au.get_modified_sequence()), 50);
}

TEST(EnergyFunctions, MultibranchFollowsTheSelectedModel) {
    knotergy::vrna_md_param vp = knotergy::ViennaParams::load_energy_parameters(turner_file, 2);
    const knotergy::pk_param pkp =
        knotergy::PseudoknotParams::load_pk_param(pkp_file, knotergy::RoundMethod::None);
    std::vector<knotergy::modified_base_param> json_params =
        knotergy::ModParams::load_modified_energy_parameters(mod_folder);
    const knotergy::all_mod_params mp{json_params};
    const knotergy::rnastructure_param rsp =
        knotergy::RNAstructureParams::load("turner2004", {"m6A"});

    // m6A in every gap of a loop of three helices (efn2 -a m6A -w: Multiloop = 2.2)
    const std::string structure = "((.((((....)))).((((....)))).))";
    const knotergy::ProcessedRNAEntry rna = process("GC6GGACAAAAGUCC6GGACAAAAGUCC6GC", structure);
    knotergy::LoopFactory factory(rna);
    const knotergy::LoopNode& loop = *factory.get_node_table()[1];
    // The same sequence without modified bases, as ViennaRNA alone sees it
    const knotergy::ProcessedRNAEntry plain_rna = knotergy::RNAProcessor::process_rna(
        knotergy::RNAEntry("test", rna.get_sequence(), structure));
    knotergy::LoopFactory plain_factory(plain_rna);
    const knotergy::LoopNode& plain_loop = *plain_factory.get_node_table()[1];

    knotergy::AllParams vienna_params(vp, rsp, mp, pkp, knotergy::PKFreeEnergyModel::ViennaRNA2);
    knotergy::AllParams rs_params(vp, rsp, mp, pkp, knotergy::PKFreeEnergyModel::efn2);
    knotergy::EnergyFunctions vienna_energy(vienna_params);
    knotergy::EnergyFunctions rs_energy(rs_params);

    // ViennaRNA with unmodified input
    EXPECT_EQ(vienna_energy.multibranch(plain_loop, plain_rna), 210);

    // ViennaRNA with the JSON modified-base corrections
    EXPECT_EQ(vienna_energy.multibranch(loop, rna), 120);

    // RNAstructure selected explicitly
    EXPECT_EQ(rs_energy.multibranch(loop, rna), 220);
}

TEST(EnergyFunctions, ExternalFollowsTheSelectedModel) {
    knotergy::vrna_md_param vp = knotergy::ViennaParams::load_energy_parameters(turner_file, 2);
    const knotergy::pk_param pkp =
        knotergy::PseudoknotParams::load_pk_param(pkp_file, knotergy::RoundMethod::None);
    std::vector<knotergy::modified_base_param> json_params =
        knotergy::ModParams::load_modified_energy_parameters(mod_folder);
    const knotergy::all_mod_params mp{json_params};
    const knotergy::rnastructure_param rsp =
        knotergy::RNAstructureParams::load("turner2004", {"m6A"});

    // m6A on both sides of a G-C helix (efn2 -a m6A -w: Exterior loop = -1.8)
    const std::string structure = ".((((....)))).";
    const knotergy::ProcessedRNAEntry rna = process("6GGACAAAAGUCC6", structure);
    knotergy::LoopFactory factory(rna);
    const std::vector<knotergy::LoopNode*>& children = factory.get_root_node().children;
    // The same sequence without modified bases, as ViennaRNA alone sees it
    const knotergy::ProcessedRNAEntry plain_rna = knotergy::RNAProcessor::process_rna(
        knotergy::RNAEntry("test", rna.get_sequence(), structure));
    knotergy::LoopFactory plain_factory(plain_rna);

    knotergy::AllParams vienna_params(vp, rsp, mp, pkp, knotergy::PKFreeEnergyModel::ViennaRNA2);
    knotergy::AllParams rs_params(vp, rsp, mp, pkp, knotergy::PKFreeEnergyModel::efn2);
    knotergy::EnergyFunctions vienna_energy(vienna_params);
    knotergy::EnergyFunctions rs_energy(rs_params);

    // ViennaRNA with unmodified input
    EXPECT_EQ(vienna_energy.external(plain_factory.get_root_node().children, plain_rna), -150);

    // ViennaRNA with the JSON modified-base corrections
    EXPECT_EQ(vienna_energy.external(children, rna), -180);

    // RNAstructure selected explicitly
    EXPECT_EQ(rs_energy.external(children, rna), -180);
}

// The five dangle models with ViennaRNA's parameters. The loops have only G-C pairs, so no
// terminal penalties.
TEST(DangleEnergy, DangleModels) {
    const knotergy::pk_param pkp =
        knotergy::PseudoknotParams::load_pk_param(pkp_file, knotergy::RoundMethod::None);
    const knotergy::vrna_md_param vp =
        knotergy::ViennaParams::load_energy_parameters(turner_file, 2);
    const knotergy::AllParams params(vp, knotergy::all_mod_params{}, pkp);
    const knotergy::EnergyFunctions functions(params);

    struct Case {
        const char* what;
        std::string sequence;
        std::string structure;
        std::vector<int> expected;  // -d 0, 1, 2, 3, 4
    };

    // -d 4: a flush stack is -2.4 (CG on GC). Across an A, the mismatch is -1.5 and the rest -2.2.
    const std::vector<Case> external = {
        {"flush", "GGACAAAAGUCCGGACAAAAGUCC", "((((....))))((((....))))", {0, 0, -200, 0, -240}},
        {"one nucleotide between",
         "GGACAAAAGUCCAGGACAAAAGUCCA",
         "((((....)))).((((....)))).",
         {0, -340, -320, -340, -370}},
    };
    // Penalties: 9.3 for the loop and -0.9 for each of the 3 helices
    const std::vector<Case> multibranch = {
        {"flush",
         "GCGGACAAAAGUCCGGACAAAAGUCCGC",
         "((((((....))))((((....))))))",
         {660, 660, 210, 420, 420}},
        {"one nucleotide between",
         "GCAGGACAAAAGUCCAGGACAAAAGUCCAGC",
         "((.((((....)))).((((....)))).))",
         {660, 150, 210, 150, 120}},
    };

    for (std::size_t d = 0; d < 5; ++d) {
        const DangleModel dangles = static_cast<DangleModel>(d);
        for (const Case& c : external) {
            const knotergy::ProcessedRNAEntry rna = process(c.sequence, c.structure);
            knotergy::LoopFactory factory(rna);
            EXPECT_EQ(functions.external(factory.get_root_node().children, rna, dangles),
                      c.expected[d])
                << c.what << ", -d " << d;
        }
        for (const Case& c : multibranch) {
            const knotergy::ProcessedRNAEntry rna = process(c.sequence, c.structure);
            knotergy::LoopFactory factory(rna);
            EXPECT_EQ(functions.multibranch(*factory.get_node_table()[1], rna, dangles),
                      c.expected[d])
                << c.what << ", -d " << d;
        }
    }
}

// The coaxial stack across a nucleotide changes with the temperature like every other energy. The
// same loop with RNAstructure's parameters is -4.2 at 25 C and -2.6 at 60 C.
TEST(DangleEnergy, CoaxialMismatchDependsOnTheTemperature) {
    const knotergy::pk_param pkp =
        knotergy::PseudoknotParams::load_pk_param(pkp_file, knotergy::RoundMethod::None);
    const knotergy::ProcessedRNAEntry rna =
        process("GGACAAAAGUCCAGGACAAAAGUCCA", "((((....)))).((((....)))).");
    knotergy::LoopFactory factory(rna);

    const std::vector<std::pair<double, int>> cases = {{25.0, -423}, {37.0, -370}, {60.0, -266}};
    for (const auto& [temperature, expected] : cases) {
        const knotergy::vrna_md_param vp =
            knotergy::ViennaParams::load_energy_parameters(turner_file, 4, temperature);
        const knotergy::AllParams params(vp, knotergy::all_mod_params{}, pkp);
        const knotergy::EnergyFunctions functions(params);
        EXPECT_EQ(functions.external(factory.get_root_node().children, rna), expected)
            << temperature;
    }
}

// efn2 --simple: select the simple multibranch rule via the model enum.
// ViennaRNA dangle settings do not change RNAstructure energies.
TEST(EnergyFunctions, SimpleMultibranchRuleWithRNAstructureParameters) {
    const knotergy::pk_param pkp =
        knotergy::PseudoknotParams::load_pk_param(pkp_file, knotergy::RoundMethod::None);
    const knotergy::all_mod_params mp{};
    const knotergy::rnastructure_param rsp = knotergy::RNAstructureParams::load();

    // efn2 -w has Multiloop = 8.2 for this loop and efn2 -w -s 5.1; Exterior loop = -3.7 for
    // the two helices below with either.
    const knotergy::ProcessedRNAEntry junction =
        process("GCGGACAAAAGUCCGGACAAAAGUCCGC", "((((((....))))((((....))))))");
    knotergy::LoopFactory junction_factory(junction);
    const knotergy::LoopNode& loop = *junction_factory.get_node_table()[1];
    const knotergy::ProcessedRNAEntry helices =
        process("GGACAAAAGUCCAGGACAAAAGUCCA", "((((....)))).((((....)))).");
    knotergy::LoopFactory helices_factory(helices);
    const std::vector<knotergy::LoopNode*>& children = helices_factory.get_root_node().children;

    for (const int dangles : {0, 1, 2, 3}) {
        knotergy::vrna_md_param vp =
            knotergy::ViennaParams::load_energy_parameters(turner_file, dangles);
        knotergy::AllParams normal_params(vp, rsp, mp, pkp, knotergy::PKFreeEnergyModel::efn2);
        knotergy::AllParams simple_params(vp, rsp, mp, pkp,
                                          knotergy::PKFreeEnergyModel::enf2Simple);
        knotergy::EnergyFunctions normal(normal_params);
        knotergy::EnergyFunctions simple(simple_params);
        EXPECT_EQ(normal.multibranch(loop, junction), 820) << dangles;
        EXPECT_EQ(normal.external(children, helices), -370) << dangles;
        EXPECT_EQ(simple.multibranch(loop, junction), 510) << dangles;
        EXPECT_EQ(simple.external(children, helices), -370) << dangles;
    }
}
