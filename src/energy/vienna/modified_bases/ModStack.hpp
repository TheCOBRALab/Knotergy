#pragma once

#include "energy/vienna/ViennaFunctions.hpp"
#include "energy/vienna/modified_bases/ModBaseUtils.hpp"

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
};
}  // namespace knotergy