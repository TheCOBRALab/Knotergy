#include "ModMultiloop.hpp"

#include "energy/dangles/CoaxialStacking.hpp"
#include "energy/dangles/Dangle1.hpp"

namespace knotergy {

int ModMultiloop::find_mod_multiloop_energy(const LoopNode& node, const ProcessedRNAEntry& pRNA,
                                            const vrna_md_param& vp, const all_mod_params& mp) {
    int energy = vp.p->MLclosing + node.exclusive_unpaired_bases_count * vp.p->MLbase;

    if (vp.md.dangles == 1) {
        return energy + Dangle1::get_multibranch_dangle_1(node, pRNA, vp, mp);
    }
    if (vp.md.dangles == 3) {
        return energy + CoaxialStacking::get_multibranch_dangle_3(node, pRNA, vp, mp);
    }
    if (vp.md.dangles != 0 && vp.md.dangles != 2) {
        THROW_ERROR("Invalid dangle setting: " + std::to_string(vp.md.dangles));
    }

    const std::string& sequence = pRNA.get_sequence();
    const std::vector<std::string_view>& mod_sequence = pRNA.get_modified_sequence();
    const bool is_external = false;
    const bool is_closing = true;

    auto [n3d, n5d] = ViennaUtils::encode_inner_dangles(node.begin, node.end, pRNA, vp.md);
    unsigned int type =
        ViennaUtils::reverse_pair_type(sequence[node.begin], sequence[node.end], vp.md);
    energy += ModBaseUtils::get_stem_energy(node.begin, node.end, type, n5d, n3d, mod_sequence, vp,
                                            mp, is_external, is_closing);

    for (const LoopNode* child : node.children) {
        if (child->loop_type == LoopType::Pseudoknot) {
            energy += vp.p->MLintern[1];
            continue;
        }

        auto [n5d_outer, n3d_outer] =
            ViennaUtils::encode_outer_dangles(child->begin, child->end, pRNA, vp.md);
        unsigned int child_type =
            ViennaUtils::get_pair_type(sequence[child->begin], sequence[child->end], vp.md);
        energy += ModBaseUtils::get_stem_energy(child->begin, child->end, child_type, n5d_outer,
                                                n3d_outer, mod_sequence, vp, mp, is_external);
    }
    return energy;
}

}  // namespace knotergy
