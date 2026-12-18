#pragma once

#include "energy/modified_bases/ModBaseUtils.hpp"
#include "energy/vienna/ViennaFunctions.hpp"

namespace knotergy {
class ModStack {
   public:
    /**
     * @brief Calculate stacking energy for base pairs with modified bases.
     *
     * @param i 5' position of outer base pair.
     * @param j 3' position of outer base pair.
     * @param ci 5' position of inner base pair.
     * @param cj 3' position of inner base pair.
     * @param sequence The unmodified RNA nucleotide sequence.
     * @param mod_sequence The modified RNA sequence (grapheme views).
     * @param mp Vector of modified base parameters.
     * @return Stacking energy in centicalories, accounting for modified bases.
     */
    // Gets the modified energy of a stack
    static int find_mod_stack_energy(std::size_t i, std::size_t j, std::size_t ci, std::size_t cj,
                                     const std::string& sequence,
                                     const std::vector<std::string_view>& mod_sequence,
                                     const vrna_md_param& vp, const all_mod_params& mp) {
        // The JSON files do not include the salt correction
        int salt_stack_correction = vp.p->SaltStack;
        int energy =
            ViennaFunctions::stack_energy(i, j, ci, cj, sequence, vp) - salt_stack_correction;

        // Due to the symmetrical nature of stacks, the key can also be in the reverse order
        // (cj, j, ci, i). If the files have both, (i, ci, j, cj) is used.
        energy = ModBaseUtils::get_mod_energy({cj, j, ci, i}, ModLookup::Stacking, energy,
                                              mod_sequence, mp, vp.md.temperature);
        energy = ModBaseUtils::get_mod_energy({i, ci, j, cj}, ModLookup::Stacking, energy,
                                              mod_sequence, mp, vp.md.temperature);
        return energy + salt_stack_correction;
    }

    /**
     * @brief Overload of find_mod_stack_energy that takes PKBasePair objects and a
     * ProcessedRNAEntry.
     *
     * This is a convenience function that extracts the necessary information from the
     * PKBasePair objects and ProcessedRNAEntry to call the main find_mod_stack_energy function.
     *
     * @param bp The outer base pair.
     * @param next_bp The inner base pair that stacks with the outer base pair.
     * @param processed_rna The processed RNA entry containing sequence and modifications.
     * @param vp ViennaRNA model and parameters.
     * @param mp Vector of modified base parameters.
     * @return Stacking energy in centicalories, accounting for modified bases.
     *
     */
    [[nodiscard]] static int find_mod_stack_energy(const PKBasePair& bp, const PKBasePair& next_bp,
                                                   const ProcessedRNAEntry& pRNA,
                                                   const vrna_md_param& vp,
                                                   const all_mod_params& mp) {
        const std::string& sequence = pRNA.get_sequence();
        const std::vector<std::string_view>& mod_sequence = pRNA.get_modified_sequence();
        return find_mod_stack_energy(bp.i, bp.j, next_bp.i, next_bp.j, sequence, mod_sequence, vp,
                                     mp);
    }

    [[nodiscard]] static int find_mod_stack_energy(const LoopNode& node,
                                                   const ProcessedRNAEntry& pRNA,
                                                   const vrna_md_param& vp,
                                                   const all_mod_params& mp) {
        const std::string& sequence = pRNA.get_sequence();
        const std::vector<std::string_view>& mod_sequence = pRNA.get_modified_sequence();
        return find_mod_stack_energy(node.begin, node.end, node.children[0]->begin,
                                     node.children[0]->end, sequence, mod_sequence, vp, mp);
    }
};
}  // namespace knotergy