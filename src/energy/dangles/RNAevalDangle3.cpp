#include "energy/dangles/RNAevalDangle3.hpp"

#include "utils/common.hpp"

#include <algorithm>
#include <string>
#include <string_view>
#include <vector>

namespace knotergy {

namespace {

struct MultiloopStem {
    std::size_t begin = NULL_INDEX;  // Pairing base encountered while walking the multiloop
    std::size_t end = NULL_INDEX;    // Its pairing partner
    std::size_t prev_end =
        NULL_INDEX;  // The end of the previous stem in the walk, used for checking contiguity
    bool is_pseudoknot = false;

    // Actual dangles
    int dangle5 = 0;  // Energy of 5' dangle for this stem
    int dangle3 = 0;  // Energy of 3' dangle for this stem

    // The initial 5' dangle energy (only first child and closing pair)
    int initial_ld5 = NULL_ENERGY;
};

// applies to closing pair and first child
int compute_initial_ld5_for_d3(const MultiloopStem& stem, const ProcessedRNAEntry& pRNA,
                               const EnergyFunctions& functions) {
    const std::vector<std::size_t>& pair_table = pRNA.get_pair_table();
    const std::string& sequence = pRNA.get_sequence();
    const std::vector<std::string_view>& mod_sequence = pRNA.get_modified_sequence();

    if (stem.begin == 0) {
        THROW_ERROR(
            "Unexpected multiloop stem at position 0."
            "ML with no closing pair does not make sense.");
    }

    int ld5 = stem.dangle5;

    // begin is end for closing pair
    if (stem.begin < 2) {
        return ld5;
    }

    // begin is end for closing pair
    if (pair_table[stem.begin - 2] == NULL_INDEX) {
        return ld5;
    }

    const std::size_t closing_5 = stem.begin - 2;
    const std::size_t closing_3 = pair_table[closing_5];

    if (closing_3 != NULL_INDEX) {
        const int competing_dangle3 =
            closing_3 < closing_5
                ? functions.d3(closing_3, closing_5, sequence, mod_sequence)
                : functions.d3(closing_5, closing_3, sequence, mod_sequence, true);

        if (competing_dangle3 < ld5) {
            ld5 = 0;
        }
    }

    return ld5;
}

std::vector<MultiloopStem> populate_multiloop_stems(const LoopNode& node,
                                                    const ProcessedRNAEntry& pRNA,
                                                    const EnergyFunctions& functions) {
    std::vector<MultiloopStem> stems;
    stems.reserve(node.children.size() + 1);

    const std::string& sequence = pRNA.get_sequence();
    const std::vector<std::string_view>& mod_sequence = pRNA.get_modified_sequence();

    for (const auto& child : node.children) {
        MultiloopStem stem{child->begin, child->end, child->end};
        stem.is_pseudoknot = child->loop_type == LoopType::Pseudoknot;
        if (!stem.is_pseudoknot) {
            stem.dangle5 = functions.d5(child->begin, child->end, sequence, mod_sequence);
            stem.dangle3 = functions.d3(child->begin, child->end, sequence, mod_sequence);
        }
        stems.push_back(stem);
    }

    // The multiloop closing pair is encountered in reverse orientation.
    const bool is_closing = true;
    MultiloopStem closing{node.end, node.begin, node.begin};
    closing.dangle5 = functions.d5(node.begin, node.end, sequence, mod_sequence, is_closing);
    closing.dangle3 = functions.d3(node.begin, node.end, sequence, mod_sequence, is_closing);
    stems.push_back(closing);

    MultiloopStem& closing_stem = stems.back();
    closing_stem.initial_ld5 = compute_initial_ld5_for_d3(closing_stem, pRNA, functions);

    MultiloopStem& start_stem = stems.front();
    start_stem.initial_ld5 = compute_initial_ld5_for_d3(start_stem, pRNA, functions);

    return stems;
}

int walk_multiloop_d3_from_start(const ProcessedRNAEntry& pRNA, std::size_t start_prev,
                                 const std::vector<MultiloopStem>& stems,
                                 const EnergyFunctions& functions) {
    const std::string& sequence = pRNA.get_sequence();
    const std::vector<std::string_view>& mod_sequence = pRNA.get_modified_sequence();
    const std::size_t stem_count = stems.size();

    const MultiloopStem& start_stem = stems[start_prev];

    // This is the index of the last base of the previous stem
    std::size_t prev_end_idx = start_stem.prev_end;
    std::size_t current = (start_prev + 1) % stem_count;

    // ld5 is the 5' dangle of the previous stem. (left dangle 5)
    int ld5 = start_stem.initial_ld5;
    int energy = 0;       // True energy of the current walk (including coaxial)
    int cx_energy = INF;  // Energy for coaxial

    for (std::size_t step = 0; step < stem_count; ++step) {
        const MultiloopStem& stem = stems[current];
        const MultiloopStem& prev_stem = stems[(current + stem_count - 1) % stem_count];

        const std::size_t begin = stem.begin;
        const std::size_t end = stem.end;

        int new_cx = INF;  // potential new coaxial energy

        // Unpaired bases between the previous stem and the current stem.
        // This determines the dangle case
        const int unpaired_between =
            (begin > prev_end_idx) ? static_cast<int>(begin - prev_end_idx - 1) : 0;

        int curr_dang5 = 0;  // 5` dangle of the current child
        int prev_dang3 = 0;  // 3` dangle of the previous child

        if (begin > 0) {
            curr_dang5 = stem.dangle5;
            curr_dang5 = std::min(curr_dang5, 0);  // don't apply dangle bonus if it's positive
                                                   // (dangles should never be a penalty)
        }

        if (prev_end_idx + 1 < sequence.size()) {
            prev_dang3 = prev_stem.dangle3;
            prev_dang3 = std::min(prev_dang3, 0);  // don't apply dangle bonus if it's positive
                                                   // (dangles should never be a penalty)
        }

        switch (unpaired_between) {
            case 0: {
                // adjacent helices: possible flush coaxial stacking
                if (!prev_stem.is_pseudoknot && !stem.is_pseudoknot) {
                    const int stack_energy =
                        functions.coaxial_stack(prev_stem.begin, prev_stem.end, stem.begin,
                                                stem.end, sequence, mod_sequence);
                    // Removes the 5' dangle of the previous stem (dangles don't apply in coaxial
                    // stacking)
                    new_cx = add_or_inf(energy, stack_energy) - ld5;
                }
                ld5 = 0;
                energy = std::min(energy, cx_energy);
                break;
            }

            case 1: {
                // one unpaired base between helices: ordinary odd-dangle treatment
                const int dang = std::min(prev_dang3, curr_dang5);

                energy = add_or_inf(energy, dang);
                ld5 = dang - prev_dang3;

                // Since each nucleotide or helix end can participate in only one favorable
                // interaction if the previous stem was coaxially stacked, only the 5' dangle of the
                // current stem can be used
                // https://rna.urmc.rochester.edu/NNDB/rna_2004/rna_2004_multibranch_loops.html
                if (add_or_inf(cx_energy, curr_dang5) < energy) {
                    energy = add_or_inf(cx_energy, curr_dang5);
                    ld5 = curr_dang5;
                }

                new_cx = INF;
                break;
            }

            default: {
                // many unpaired bases between helices
                energy = add_or_inf(energy, curr_dang5 + prev_dang3);
                energy = std::min(energy, add_or_inf(cx_energy, curr_dang5));

                new_cx = INF;
                ld5 = curr_dang5;
                break;
            }
        }

        cx_energy = new_cx;
        prev_end_idx = end;
        current = (current + 1) % stem_count;
    }

    // Match ViennaRNA: don't use cx_energy here, because that would allow
    // the final helix to stack with the first helix in this walk.
    return energy;
}

}  // namespace

// I disagree with ViennaRNA's implementation of coaxial stacking. I'll likely re-write this
// entire file. Pseudoknots aren't properly handled, but this is a good start.
// Will fix in the re-write of the coaxial stacking code.
// For now, this is a direct translation of ViennaRNA's d3 multiloop walk.
int RNAevalDangle3::multibranch(const LoopNode& node, const ProcessedRNAEntry& pRNA,
                                const EnergyFunctions& functions) {
    const std::vector<MultiloopStem> stems = populate_multiloop_stems(node, pRNA, functions);

    // First walk:
    // start from the multiloop closing pair. This disallows stacking of the
    // last child back into the closing pair at the final edge of this walk.
    int best = walk_multiloop_d3_from_start(pRNA, stems.size() - 1, stems, functions);

    // Second walk:
    // start from the first child. This disallows stacking of the closing pair
    // back into the first child at the final edge of this walk.
    //
    // ViennaRNA does the same "walk around the loop twice" trick for d3.
    best = std::min(best, walk_multiloop_d3_from_start(pRNA, 0, stems, functions));

    return best;
}

}  // namespace knotergy
