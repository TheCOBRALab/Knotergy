#include "helpers/energy.hpp"

#include <gtest/gtest.h>

TEST(RNAEntry, ConstructsWithNameSequenceStructure) {
    std::string name = "Test Input";
    std::string sequence = "GGGGGAAAAAAAGGGGGGGGGGAAAAAAAACCCCCAAAAAACCCCCCCCCC";
    std::string structure = "(((((.........................)))))................";
    knotergy::RNAEntry rna(name, sequence, structure);

    EXPECT_EQ(rna.name, "Test Input");
    EXPECT_EQ(rna.sequence, "GGGGGAAAAAAAGGGGGGGGGGAAAAAAAACCCCCAAAAAACCCCCCCCCC");
    EXPECT_EQ(rna.structure, "(((((.........................)))))................");
}

// -------------- Getpair_table tests --------------

TEST(ProcessedRNAEntry, Getpair_table_ReturnsEmptyForUnpaired) {
    std::string sequence = "AAAAA";
    std::string structure = ".....";
    knotergy::RNAEntry rna("test", sequence, structure);
    knotergy::ProcessedRNAEntry processed_rna(knotergy::RNAProcessor::process_rna(std::move(rna)));
    std::vector<std::size_t> expected_pair_table = {SIZE_MAX, SIZE_MAX, SIZE_MAX, SIZE_MAX,
                                                    SIZE_MAX};
    EXPECT_EQ(processed_rna.get_pair_table(), expected_pair_table);
}

TEST(ProcessedRNAEntry, Getpair_table_ReturnsExpectedForSimpleHairpin) {
    std::string sequence = "AAUU";
    std::string structure = "(..)";
    knotergy::RNAEntry rna("test", sequence, structure);
    knotergy::ProcessedRNAEntry processed_rna(knotergy::RNAProcessor::process_rna(std::move(rna)));
    std::vector<std::size_t> expected_pair_table = {3, SIZE_MAX, SIZE_MAX, 0};

    EXPECT_EQ(processed_rna.get_pair_table(), expected_pair_table);
}

TEST(ProcessedRNAEntry, Getpair_table_HandlesMultiplePairingNotations) {
    std::string sequence = "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAUUUUUUUUUUUUUUUUUUUUUUUUUUUUUU";
    std::string structure = "([{<ABCDEFGHIJKLMNOPQRSTUVWXYZ)]}>abcdefghijklmnopqrstuvwxyz";
    knotergy::RNAEntry rna("test", sequence, structure);
    knotergy::ProcessedRNAEntry processed_rna(knotergy::RNAProcessor::process_rna(std::move(rna)));
    std::vector<std::size_t> expected_pair_table = {
        30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48, 49,
        50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 0,  1,  2,  3,  4,  5,  6,  7,  8,  9,
        10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29};
    EXPECT_EQ(processed_rna.get_pair_table(), expected_pair_table);
}

// ------------ ClosedRegion tests ------------
TEST(ProcessedRNAEntry, GetClosedRegions_ReturnsEmptyForUnpaired) {
    std::string sequence = "AAAAA";
    std::string structure = ".....";
    knotergy::RNAEntry rna("test", sequence, structure);
    knotergy::ProcessedRNAEntry processed_rna(knotergy::RNAProcessor::process_rna(std::move(rna)));
    std::vector<knotergy::ClosedRegion> expected_closed_regions = {};
    EXPECT_EQ(processed_rna.get_closed_regions(), expected_closed_regions);
}

TEST(ProcessedRNAEntry, GetClosedRegions_ReturnsExpectedForSimpleHairpin) {
    std::string sequence = "AAUU";
    std::string structure = "(..)";
    knotergy::RNAEntry rna("test", sequence, structure);
    knotergy::ProcessedRNAEntry processed_rna(knotergy::RNAProcessor::process_rna(std::move(rna)));
    std::vector<knotergy::ClosedRegion> expected_closed_regions = {{0, 3}};
    EXPECT_EQ(processed_rna.get_closed_regions(), expected_closed_regions);
}

TEST(ProcessedRNAEntry, GetClosedRegions_IsDeterministicForPseudoknotNotation) {
    std::string sequence = "AAUU";
    std::string structure = "[(])";
    std::string structure2 = "([)]";
    knotergy::RNAEntry rna("test", sequence, structure);
    knotergy::RNAEntry rna2("test", sequence, structure2);
    knotergy::ProcessedRNAEntry processed_rna1(knotergy::RNAProcessor::process_rna(rna));
    knotergy::ProcessedRNAEntry processed_rna2(knotergy::RNAProcessor::process_rna(rna2));
    std::vector<knotergy::ClosedRegion> expected_closed_regions = {{0, 3}};
    EXPECT_EQ(processed_rna1.get_closed_regions(), processed_rna2.get_closed_regions());
    EXPECT_EQ(processed_rna1.get_closed_regions(), expected_closed_regions);
}

TEST(ProcessedRNAEntry, GetClosedRegions_HandlesPseudoknotWithNestedPKBasePair) {
    std::string sequence = "AAGGUAGUU";
    std::string structure = "[(..().])";
    knotergy::RNAEntry rna("test", sequence, structure);
    knotergy::ProcessedRNAEntry processed_rna(knotergy::RNAProcessor::process_rna(std::move(rna)));
    std::vector<knotergy::ClosedRegion> expected_pair_table = {{0, 8}, {4, 5}};
    EXPECT_EQ(processed_rna.get_closed_regions(), expected_pair_table);
}

TEST(ProcessedRNAEntry, GetClosedRegions_HandlesPseudoknotWithNestedPseudoknot) {
    std::string sequence = "AAGGTTGGUUU";
    std::string structure = "[(..([)].])";
    knotergy::RNAEntry rna("test", sequence, structure);
    knotergy::ProcessedRNAEntry processed_rna(knotergy::RNAProcessor::process_rna(std::move(rna)));
    std::vector<knotergy::ClosedRegion> expected_closed_regions = {{0, 10}, {4, 7}};
    EXPECT_EQ(processed_rna.get_closed_regions(), expected_closed_regions);
}

TEST(ProcessedRNAEntry, GetClosedRegions_HandlesFauxPseudoknots) {
    std::string sequence = "AAAUAUUAAUUU";
    std::string structure = "(([][])[()])";
    knotergy::RNAEntry rna("test", sequence, structure);
    knotergy::ProcessedRNAEntry processed_rna(knotergy::RNAProcessor::process_rna(std::move(rna)));
    std::vector<knotergy::ClosedRegion> expected_closed_regions = {{0, 11}, {1, 6},  {2, 3},
                                                                   {4, 5},  {7, 10}, {8, 9}};
    EXPECT_EQ(processed_rna.get_closed_regions(), expected_closed_regions);
}

TEST(ProcessedRNAEntry, GetClosedRegions_HandlesMultiplePairingNotations) {
    std::string sequence = "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAUUUUUUUUUUUUUUUUUUUUUUUUUUUUUU";
    std::string structure = "([{<ABCDEFGHIJKLMNOPQRSTUVWXYZ)]}>abcdefghijklmnopqrstuvwxyz";
    knotergy::RNAEntry rna("test", sequence, structure);
    knotergy::ProcessedRNAEntry processed_rna(knotergy::RNAProcessor::process_rna(std::move(rna)));
    std::vector<knotergy::ClosedRegion> expected_closed_regions = {{0, 59}};
    EXPECT_EQ(processed_rna.get_closed_regions(), expected_closed_regions);
}

TEST(ProcessedRNAEntry, GetClosedRegions_HandlesComplexPseudoknot) {
    std::string sequence = "AGUAGUAUTTAAAAGGGGUUUUATTTTUGAUAATU";
    std::string structure = "([)([)()].(((([[[[))))(]]]]).().(])";
    knotergy::RNAEntry rna("test", sequence, structure);
    knotergy::ProcessedRNAEntry processed_rna(knotergy::RNAProcessor::process_rna(std::move(rna)));
    std::vector<knotergy::ClosedRegion> expected_closed_regions = {
        {0, 34}, {3, 8}, {6, 7}, {10, 27}, {29, 30}};
    EXPECT_EQ(processed_rna.get_closed_regions(), expected_closed_regions);
}

// Positions count from 1 for the user, as in the energy breakdown.
TEST(RNAProcessor, MessagesCountFromOne) {
    const knotergy::all_mod_params mp{
        knotergy::ModParams::load_modified_energy_parameters(mod_folder)};
    const auto message = [&](const std::string& sequence, const std::string& structure) {
        testing::internal::CaptureStderr();
        std::string error;
        try {
            (void) knotergy::RNAProcessor::process_rna(
                knotergy::RNAEntry("test", sequence, structure), mp);
        } catch (const knotergy::DetailedException& e) {
            error = e.what();
        }
        return testing::internal::GetCapturedStderr() + error;
    };
    const auto expect = [&](const std::string& sequence, const std::string& structure,
                            const std::string& part) {
        const std::string text = message(sequence, structure);
        EXPECT_NE(text.find(part), std::string::npos) << text;
    };
    expect("AAAAC", "(...)", "'A' can't pair with 'C' at indices 1, 5");
    expect("GAAAC", "(..))", "bracket ')' at index 5 was never opened");
    expect("GAAAC", "((..)", "opening bracket '(' at index 1 was not closed");
    expect("GAAAC", "(.*.)", "invalid character '*' at index 3");
    expect("XAAAC", "(...)", "Base 'X' at index 1 is not a valid base");
    EXPECT_EQ(message("GAAAC", "(...)"), "");
}
