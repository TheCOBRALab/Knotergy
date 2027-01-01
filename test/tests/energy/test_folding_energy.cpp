// FoldingEnergy answers a folding algorithm by position. Each of its functions has to give what
// Knotergy's evaluator gives for the same loop (EnergyFunctions), whichever functions were
// selected and whether or not the sequence has modified bases.

#include "helpers/energy.hpp"

#include <energy/EnergyFunctions.hpp>
#include <energy/FoldingEnergy.hpp>
#include <energy/rnastructure/RNAstructureUtils.hpp>
#include <energy/vienna/ViennaUtils.hpp>
#include <io/parameters/AllParams.hpp>

#include <algorithm>
#include <cstddef>
#include <random>
#include <string>
#include <string_view>
#include <vector>

namespace {

using knotergy::FoldingEnergy;
using knotergy::PKFreeEnergyModel;
using Stacking = knotergy::FoldingEnergy::Stacking;

const knotergy::all_mod_params& modified_bases() {
    static const knotergy::all_mod_params mp{
        knotergy::ModParams::load_modified_energy_parameters(mod_folder)};
    return mp;
}

const knotergy::pk_param& pseudoknot_params() {
    static const knotergy::pk_param pkp =
        knotergy::PseudoknotParams::load_pk_param(pkp_file, knotergy::RoundMethod::Bankers);
    return pkp;
}

// Sequences of the four bases, with some N and, if asked for, modified bases that both the
// JSON files and the RNAstructure sets have: 6 (m6A), P (pseudouridine), 1 (m1-pseudouridine).
std::vector<std::string> sequences(bool modified) {
    std::mt19937 generator(modified ? 7 : 5);
    const std::string bases = modified ? "ACGUACGUACGUN6P1" : "ACGUACGUACGUACGUN";
    std::vector<std::string> out;
    for (const std::size_t length : {9U, 16U, 30U, 44U}) {
        std::string sequence;
        for (std::size_t k = 0; k < length; ++k) {
            sequence += bases[generator() % bases.size()];
        }
        out.push_back(sequence);
    }
    return out;
}

// INF if a term is, as a loop with a forbidden part is forbidden.
int sum(std::initializer_list<int> terms) {
    int total = 0;
    for (const int term : terms) {
        if (term >= INF) return INF;
        total += term;
    }
    return total;
}

// Every function of FoldingEnergy against the evaluator, for all positions of a sequence.
void expect_same_as_evaluator(const std::string& sequence, knotergy::AllParams& params) {
    SCOPED_TRACE(sequence);
    knotergy::EnergyFunctions evaluator(params);
    const FoldingEnergy energy(sequence, params);
    const knotergy::ProcessedRNAEntry rna = knotergy::RNAProcessor::process_rna_sequence_only(
        knotergy::RNAEntry("test", sequence, ""), params.mp_);
    const std::string& seq = rna.get_sequence();
    const std::vector<std::string_view>& mods = rna.get_modified_sequence();
    const std::size_t n = seq.size();
    const bool vienna = params.pk_free_energy_model_ == PKFreeEnergyModel::ViennaRNA2;
    ASSERT_EQ(energy.size(), n);

    const auto can_pair = [&](std::size_t i, std::size_t j) {
        if (vienna) {
            const auto [a, b] = knotergy::ViennaUtils::encode_nucleotides(seq[i], seq[j]);
            return params.vp_.md.pair[a][b] != 0;
        }
        const auto code = [&](std::size_t k) {
            return knotergy::RNAstructureUtils::rnastructure_code(k, seq, mods, params.rsp_);
        };
        return params.rsp_.data.can_pair(code(i), code(j));
    };
    const int branch = energy.multibranch_branch_penalty();
    std::size_t pairs = 0;

    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {
            SCOPED_TRACE("pair " + std::to_string(i) + "-" + std::to_string(j));
            ASSERT_EQ(energy.can_pair(i, j), can_pair(i, j));
            if (!can_pair(i, j)) {
                EXPECT_EQ(energy.hairpin(i, j), INF);
                continue;
            }
            ++pairs;

            if (j - i - 1 < 3) {
                EXPECT_GE(energy.hairpin(i, j), INF);
            } else {
                bool is_inf = false;
                EXPECT_EQ(energy.hairpin(i, j), evaluator.hairpin(i, j, seq, mods, is_inf));
            }

            // Stacks, bulges and small internal loops with every pair inside
            for (std::size_t k = i + 1; k <= i + 4 && k < j; ++k) {
                for (std::size_t l = j - 1; l + 4 >= j && l > k + 3; --l) {
                    if (!can_pair(k, l)) continue;
                    EXPECT_EQ(energy.internal(i, j, k, l),
                              evaluator.internal(i, j, k, l, seq, mods))
                        << "inner pair " << k << "-" << l;
                }
            }

            // A branch of the external loop or of a multibranch loop
            const bool has5 = i > 0;
            const bool has3 = j + 1 < n;
            const int end = evaluator.terminal(i, j, seq, mods);
            EXPECT_EQ(energy.external_stem(i, j, Stacking::None), end);
            EXPECT_EQ(energy.multibranch_stem(i, j, Stacking::None), sum({branch, end}));
            if (has5) {
                const int d5 = evaluator.d5(i, j, seq, mods);
                EXPECT_EQ(energy.external_stem(i, j, Stacking::Dangle5), sum({end, d5}));
                EXPECT_EQ(energy.multibranch_stem(i, j, Stacking::Dangle5), sum({branch, end, d5}));
            }
            if (has3) {
                const int d3 = evaluator.d3(i, j, seq, mods);
                EXPECT_EQ(energy.external_stem(i, j, Stacking::Dangle3), sum({end, d3}));
                EXPECT_EQ(energy.multibranch_stem(i, j, Stacking::Dangle3), sum({branch, end, d3}));
            }
            if (has5 && has3) {
                EXPECT_EQ(energy.external_stem(i, j, Stacking::Mismatch),
                          sum({end, evaluator.mismatch(i, j, seq, mods, true)}));
                EXPECT_EQ(energy.multibranch_stem(i, j, Stacking::Mismatch),
                          sum({branch, end, evaluator.mismatch(i, j, seq, mods, false)}));
            } else {
                // A nucleotide that is not there does not stack.
                const Stacking existing = has5   ? Stacking::Dangle5
                                          : has3 ? Stacking::Dangle3
                                                 : Stacking::None;
                EXPECT_EQ(energy.external_stem(i, j, Stacking::Mismatch),
                          energy.external_stem(i, j, existing));
            }

            // The pair as the one that closes a multibranch loop
            if (j - i < 3) continue;
            const int inner_end = evaluator.terminal(i, j, seq, mods, true);
            EXPECT_EQ(energy.multibranch_closing_stem(i, j, Stacking::None),
                      sum({branch, inner_end}));
            EXPECT_EQ(energy.multibranch_closing_stem(i, j, Stacking::Dangle5),
                      sum({branch, inner_end, evaluator.d5(i, j, seq, mods, true)}));
            EXPECT_EQ(energy.multibranch_closing_stem(i, j, Stacking::Dangle3),
                      sum({branch, inner_end, evaluator.d3(i, j, seq, mods, true)}));
            EXPECT_EQ(energy.multibranch_closing_stem(i, j, Stacking::Mismatch),
                      sum({branch, inner_end, evaluator.mismatch(i, j, seq, mods, false, true)}));
        }
    }
    EXPECT_GT(pairs, 0U);
}

}  // namespace

TEST(FoldingEnergy, ViennaFunctions) {
    for (const std::string& file : {DP_file, turner_file}) {
        const knotergy::vrna_md_param vp = knotergy::ViennaParams::load_energy_parameters(file, 2);
        knotergy::AllParams params(vp, {}, modified_bases(), pseudoknot_params());
        for (const std::string& sequence : sequences(false)) {
            expect_same_as_evaluator(sequence, params);
        }

        const FoldingEnergy energy("GGGAAACCC", params);
        EXPECT_EQ(energy.multibranch_closing_penalty(), vp.p->MLclosing);
        EXPECT_EQ(energy.multibranch_unpaired_penalty(), vp.p->MLbase);
        EXPECT_EQ(energy.multibranch_branch_penalty(), vp.p->MLintern[1]);
    }
}

TEST(FoldingEnergy, ViennaFunctionsWithModifiedBases) {
    const knotergy::vrna_md_param vp = knotergy::ViennaParams::load_energy_parameters(DP_file, 2);
    knotergy::AllParams params(vp, {}, modified_bases(), pseudoknot_params());
    for (const std::string& sequence : sequences(true)) {
        expect_same_as_evaluator(sequence, params);
    }

    // A modified base changes the energy of the loops it is in, and only of those.
    const FoldingEnergy plain("GGACAAAAGUCC", params);
    const FoldingEnergy modified("GG6CAAAAGUCC", params);
    EXPECT_NE(modified.internal(1, 10, 2, 9), plain.internal(1, 10, 2, 9));
    EXPECT_EQ(modified.hairpin(3, 8), plain.hairpin(3, 8));
    EXPECT_TRUE(modified.rna().has_modified_bases());
    EXPECT_EQ(modified.size(), 12U);
}

TEST(FoldingEnergy, RNAstructureFunctions) {
    const knotergy::vrna_md_param vp = knotergy::ViennaParams::load_energy_parameters(DP_file, 2);
    const knotergy::rnastructure_param rsp = knotergy::RNAstructureParams::load();
    for (const PKFreeEnergyModel model : {PKFreeEnergyModel::efn2, PKFreeEnergyModel::enf2Simple}) {
        knotergy::AllParams params(vp, rsp, modified_bases(), pseudoknot_params(), model);
        for (const std::string& sequence : sequences(false)) {
            expect_same_as_evaluator(sequence, params);
        }

        // The simple multibranch rule, in centicalories
        const FoldingEnergy energy("GGGAAACCC", params);
        EXPECT_EQ(energy.multibranch_closing_penalty(), 10 * rsp.data.misc().efn2a);
        EXPECT_EQ(energy.multibranch_unpaired_penalty(), 10 * rsp.data.misc().efn2b);
        EXPECT_EQ(energy.multibranch_branch_penalty(), 10 * rsp.data.misc().efn2c);
    }
}

TEST(FoldingEnergy, RNAstructureFunctionsWithModifiedBases) {
    const knotergy::rnastructure_param rsp =
        knotergy::RNAstructureParams::load("turner2004", {"m6A", "Ψ", "m1Ψ"});
    knotergy::AllParams params({}, rsp, modified_bases(), pseudoknot_params(),
                               PKFreeEnergyModel::efn2);
    for (const std::string& sequence : sequences(true)) {
        expect_same_as_evaluator(sequence, params);
    }

    // The same loops as in test_rnastructure_energies.cpp (RNAstructure 6.6's efn2)
    const FoldingEnergy in_loop("AGGAC6AAAGUCCU", params);
    EXPECT_EQ(in_loop.hairpin(4, 9), 410);
    const FoldingEnergy in_stem("GG6CAAAAGUCC", params);
    EXPECT_EQ(in_stem.internal(0, 11, 1, 10), -330);
    EXPECT_EQ(in_stem.internal(1, 10, 2, 9), -180);
    const FoldingEnergy bulge("GG66GCCAAAAGGCUCC", params);
    EXPECT_EQ(bulge.internal(2, 14, 4, 13), 180);
}

// With dangle models 0 and 2 nothing is chosen, so a structure's energy is the plain sum of what
// FoldingEnergy returns for its loops. It has to be what ComputeEnergy gives.
TEST(FoldingEnergy, SumOverTheLoopsOfAStructure) {
    const std::string sequence = "GCAUAUGGGCUUCCUAUACAUGAGUUUCAUGAAUGCGUGUGCGCGAUGCACAGGUUUAGGUCUG";
    const std::string structure =
        "(((..((((...))))..((((.....))))..(((....)))...)))..((((....)))).";
    const std::vector<std::size_t> pair = knotergy::RNAProcessor::compute_pair_table(structure);

    for (const int dangles : {0, 2}) {
        const knotergy::vrna_md_param vp =
            knotergy::ViennaParams::load_energy_parameters(DP_file, dangles);
        knotergy::AllParams params(vp, {}, modified_bases(), pseudoknot_params());
        const FoldingEnergy energy(sequence, params);
        const Stacking stacking = dangles == 2 ? Stacking::Mismatch : Stacking::None;

        int total = 0;
        for (std::size_t i = 0; i < pair.size(); ++i) {
            if (pair[i] == knotergy::NULL_INDEX || pair[i] < i) continue;
            const std::size_t j = pair[i];
            // The pairs directly inside i-j
            std::vector<std::size_t> branches;
            for (std::size_t k = i + 1; k < j; ++k) {
                if (pair[k] == knotergy::NULL_INDEX) continue;
                branches.push_back(k);
                k = pair[k];
            }
            if (branches.empty()) {
                total += energy.hairpin(i, j);
            } else if (branches.size() == 1) {
                total += energy.internal(i, j, branches[0], pair[branches[0]]);
            } else {
                int unpaired = static_cast<int>(j - i - 1);
                total += energy.multibranch_closing_penalty() +
                         energy.multibranch_closing_stem(i, j, stacking);
                for (const std::size_t k : branches) {
                    total += energy.multibranch_stem(k, pair[k], stacking);
                    unpaired -= static_cast<int>(pair[k] - k + 1);
                }
                total += unpaired * energy.multibranch_unpaired_penalty();
            }
        }
        for (std::size_t k = 0; k < pair.size(); ++k) {
            if (pair[k] == knotergy::NULL_INDEX) continue;
            total += energy.external_stem(k, pair[k], stacking);
            k = pair[k];
        }

        EXPECT_NEAR(total / 100.0, get_energy(sequence, structure, dangles, 0, DP_file), 1e-9)
            << "dangle model " << dangles;
    }
}

TEST(FoldingEnergy, PseudoknotMultipliersAreRounded) {
    const knotergy::vrna_md_param vp = knotergy::ViennaParams::load_energy_parameters(DP_file, 2);
    knotergy::AllParams params(vp, {}, modified_bases(), pseudoknot_params());
    const FoldingEnergy energy("GGGAAACCC", params);
    EXPECT_EQ(energy.pk().pk_in_ext, -138);

    // 0.89 and 0.74 of the energy, halves to the even number (Bankers)
    EXPECT_EQ(energy.pk_stack(-330), -294);   // -293.7
    EXPECT_EQ(energy.pk_stack(-250), -222);   // -222.5
    EXPECT_EQ(energy.pk_stack(-150), -134);   // -133.5
    EXPECT_EQ(energy.pk_internal(170), 126);  // 125.8
    EXPECT_EQ(energy.pk_internal(-50), -37);
    EXPECT_EQ(energy.pk_stack(INF), INF);
    EXPECT_EQ(energy.pk_internal(INF), INF);

    const knotergy::pk_param down =
        knotergy::PseudoknotParams::load_pk_param(pkp_file, knotergy::RoundMethod::RoundDown);
    knotergy::AllParams down_params(vp, {}, modified_bases(), down);
    EXPECT_EQ(FoldingEnergy("GGGAAACCC", down_params).pk_stack(-250), -223);
}

TEST(FoldingEnergy, RefusesWhatItCannotAnswer) {
    const knotergy::vrna_md_param vp = knotergy::ViennaParams::load_energy_parameters(DP_file, 2);

    // A base without parameters
    knotergy::AllParams params(vp, {}, modified_bases(), pseudoknot_params());
    EXPECT_THROW(FoldingEnergy("GGGAXACCC", params), knotergy::DetailedException);

    // Hajdin's pseudoknot model is not a sum over loops
    knotergy::AllParams hajdin(vp, {}, modified_bases(), pseudoknot_params(),
                               PKFreeEnergyModel::ViennaRNA2, knotergy::PKEnergyModel::Hajdin);
    EXPECT_THROW(FoldingEnergy("GGGAAACCC", hajdin), knotergy::DetailedException);

    // The functions that were selected need their parameters
    knotergy::AllParams no_vienna({}, {}, modified_bases(), pseudoknot_params());
    EXPECT_THROW(FoldingEnergy("GGGAAACCC", no_vienna), knotergy::DetailedException);
    knotergy::AllParams no_rnastructure(vp, {}, modified_bases(), pseudoknot_params(),
                                        PKFreeEnergyModel::efn2);
    EXPECT_THROW(FoldingEnergy("GGGAAACCC", no_rnastructure), knotergy::DetailedException);
}

// AllParams keeps a copy of the modified-base parameters. The copy has to work when the object
// it was made from is gone.
TEST(FoldingEnergy, ParametersCanBeBuiltFromTemporaries) {
    const knotergy::vrna_md_param vp = knotergy::ViennaParams::load_energy_parameters(DP_file, 2);
    const knotergy::AllParams params(
        vp, {},
        knotergy::all_mod_params(knotergy::ModParams::load_modified_energy_parameters(mod_folder)),
        pseudoknot_params());
    knotergy::AllParams reference(vp, {}, modified_bases(), pseudoknot_params());

    const FoldingEnergy energy("GG6CAAAAGUCC", params);
    const FoldingEnergy expected("GG6CAAAAGUCC", reference);
    EXPECT_EQ(energy.internal(1, 10, 2, 9), expected.internal(1, 10, 2, 9));
}
