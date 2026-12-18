#pragma once

#include "energy/modified_bases/ModBaseUtils.hpp"
#include "energy/vienna/ViennaFunctions.hpp"
#include "loop_tree/LoopNode.hpp"
#include "utils/common.hpp"

namespace knotergy {

class ModHairpin {
   public:
    // Corrects the AU penalty and terminal mismatch of hairpin
    static int find_mod_hairpin_energy(std::size_t i, std::size_t j, const std::string& sequence,
                                       const std::vector<std::string_view>& mod_sequence,
                                       const vrna_md_param& vp, const all_mod_params& mp,
                                       bool& is_inf) {
        int energy = ViennaFunctions::hairpin_energy(i, j, sequence, is_inf, vp);

        // If the hairpin energy is infinite, return it directly
        if (is_inf) {
            return energy;
        }

        energy += ModBaseUtils::loop_terminal_diff(i, j, sequence, mod_sequence, vp, mp);
        energy += ModBaseUtils::loop_mismatch_diff(i, j, sequence, mod_sequence, vp, mp, true);
        return energy;
    }

    static int find_mod_hairpin_energy(const LoopNode& node, const ProcessedRNAEntry& pRNA,
                                       const std::vector<std::string_view>& mod_sequence,
                                       const vrna_md_param& vp, const all_mod_params& mp,
                                       bool& is_inf) {
        return find_mod_hairpin_energy(node.begin, node.end, pRNA.get_sequence(), mod_sequence, vp,
                                       mp, is_inf);
    }
};
}  // namespace knotergy