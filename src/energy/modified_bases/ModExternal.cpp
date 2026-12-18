#include "ModExternal.hpp"

#include "energy/dangles/Dangle1.hpp"

namespace knotergy {

int ModExternal::find_mod_external_energy(const std::vector<LoopNode*>& children,
                                          const ProcessedRNAEntry& pRNA, const vrna_md_param& vp,
                                          const all_mod_params& mp) {
    if (vp.md.dangles == 1 || vp.md.dangles == 3) {
        return Dangle1::get_external_dangle_1(children, pRNA, vp, mp);
    }
    if (vp.md.dangles != 0 && vp.md.dangles != 2) {
        THROW_ERROR("Invalid dangle setting: " + std::to_string(vp.md.dangles));
    }

    const std::string& sequence = pRNA.get_sequence();
    const bool is_external = true;
    int energy = 0;
    for (const LoopNode* child : children) {
        if (child->loop_type == LoopType::Pseudoknot) continue;

        auto [n5d, n3d] = ViennaUtils::encode_outer_dangles(child->begin, child->end, pRNA, vp.md);
        unsigned int type =
            ViennaUtils::get_pair_type(sequence[child->begin], sequence[child->end], vp.md);
        energy += ModBaseUtils::get_stem_energy(child->begin, child->end, type, n5d, n3d,
                                                pRNA.get_modified_sequence(), vp, mp, is_external);
    }
    return energy;
}
}  // namespace knotergy
