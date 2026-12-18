#include "ComputeEnergy.hpp"

#include "energy/rna_structure/efn2.hpp"
#include "io/output/EnergyBreakdown.hpp"

namespace knotergy {

// A stack is used instead of recursion to avoid stack overflows on deeply nested structures.
void ComputeEnergy::process_tree(LoopNode& root, VerbosityLevel verbosity) {
    std::vector<LoopNode*> stack;
    stack.push_back(&root);

    while (!stack.empty()) {
        LoopNode* node = stack.back();
        stack.pop_back();

        energy_ += process_node(*node);
        if (verbosity != VerbosityLevel::Quiet) {
            std::cout << EnergyBreakdown::node_energy_breakdown(node, pRNA_, verbosity);
        }

        for (auto it = node->children.rbegin(); it != node->children.rend(); ++it) {
            stack.push_back(*it);
        }
    }
}

double ComputeEnergy::process_node(LoopNode& node) {
    double node_energy = 0.0;
    bool is_inf = false;

    switch (node.loop_type) {
        case LoopType::Stack:
            node_energy = functions_.stack(node.begin, node.end, node.children[0]->begin,
                                           node.children[0]->end, sequence_, mod_sequence_);
            break;

        case LoopType::Hairpin:
            node_energy =
                functions_.hairpin(node.begin, node.end, sequence_, mod_sequence_, is_inf);
            break;

        case LoopType::Internal:
            node_energy = functions_.internal(node.begin, node.end, node.children[0]->begin,
                                              node.children[0]->end, sequence_, mod_sequence_);
            if (efn2_correction_) {
                node_energy += efn2_single_bulge_correction(node, sequence_, params_.vp_);
            }
            break;

        case LoopType::Multibranch: node_energy = functions_.multibranch(node, pRNA_); break;

        case LoopType::Pseudoknot:
            node_energy =
                DirksPierce2009::pseudoknot_energy(node, pRNA_, params_, is_inf, pk_dangles_);
            break;

        case LoopType::External: node_energy = functions_.external(node.children, pRNA_); break;

        default:
            THROW_ERROR("Unknown loop type encountered during energy computation: " +
                        std::to_string(static_cast<int>(node.loop_type)));
    }

    // RNAstructure forbids loops with a pair that cannot form
    is_inf |= node_energy >= INF;

    node.energy = node_energy;
    node.is_inf = is_inf;
    infinite_energy_flag_ |= is_inf;
    return node_energy / 100.0;
}

}  // namespace knotergy