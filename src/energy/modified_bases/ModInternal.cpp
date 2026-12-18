#include "ModInternal.hpp"

#include "energy/modified_bases/ModStack.hpp"
#include "utils/common.hpp"

// Modified-base corrections of internal loops, as in ViennaRNA (sc_PAIR_IL in
// constraints/sc_cb_mod.c):
//   - a stack or a bulge of one nucleotide gets the stacking correction;
//   - any other loop except a 1x1 internal loop gets the helix-end (AU/GU penalty) corrections of
//     both pairs;
//   - a loop with unpaired nucleotides on both sides gets the terminal-mismatch corrections of
//     both pairs.

namespace knotergy {

int ModInternal::find_mod_internal_energy(std::size_t i, std::size_t j, std::size_t ci,
                                          std::size_t cj,
                                          const std::vector<std::string_view>& mod_sequence,
                                          const std::string& sequence, const vrna_md_param& vp,
                                          const all_mod_params& mp) {
    int energy = ViennaFunctions::internal_loop_energy(i, j, ci, cj, sequence, vp);
    int n1 = static_cast<int>(ci - i - 1);  // unpaired bases 5' side
    int n2 = static_cast<int>(j - cj - 1);  // unpaired bases 3' side
    int nl = std::max(n1, n2);
    int ns = std::min(n1, n2);

    // A stack or a bulge of size 1: the two pairs stack on each other
    if (nl <= 1 && ns == 0) {
        energy += ModStack::find_mod_stack_energy(i, j, ci, cj, sequence, mod_sequence, vp, mp);
        energy -= ViennaFunctions::stack_energy(i, j, ci, cj, sequence, vp);
        return energy;
    }

    // Helix ends of both pairs, except in 1x1 internal loops
    if (nl >= 2) {
        energy += ModBaseUtils::loop_terminal_diff(i, j, sequence, mod_sequence, vp, mp);
        energy += ModBaseUtils::loop_terminal_diff(ci, cj, sequence, mod_sequence, vp, mp);
    }

    // Terminal mismatches of both pairs, if there are unpaired bases on both sides
    if (ns >= 1) {
        energy += ModBaseUtils::loop_mismatch_diff(i, j, sequence, mod_sequence, vp, mp, true);
        energy += ModBaseUtils::loop_mismatch_diff(ci, cj, sequence, mod_sequence, vp, mp, false);
    }

    return energy;
}

int ModInternal::find_mod_internal_energy(const PKBasePair& bp, const PKBasePair& next_bp,
                                          const ProcessedRNAEntry& pRNA, const vrna_md_param& vp,
                                          const all_mod_params& mp) {
    return find_mod_internal_energy(bp.i, bp.j, next_bp.i, next_bp.j, pRNA.get_modified_sequence(),
                                    pRNA.get_sequence(), vp, mp);
}

int ModInternal::find_mod_internal_energy(const LoopNode& node, const ProcessedRNAEntry& pRNA,
                                          const vrna_md_param& vp, const all_mod_params& mp) {
    return find_mod_internal_energy(node.begin, node.end, node.children[0]->begin,
                                    node.children[0]->end, pRNA.get_modified_sequence(),
                                    pRNA.get_sequence(), vp, mp);
}
}  // namespace knotergy
