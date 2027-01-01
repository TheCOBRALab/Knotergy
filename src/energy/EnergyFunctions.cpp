#include "energy/EnergyFunctions.hpp"

#include "energy/dangles/DangleEnergy.hpp"
#include "energy/rnastructure/RNAstructureFunctions.hpp"
#include "energy/vienna/ViennaFunctions.hpp"
#include "energy/vienna/modified_bases/ModBaseUtils.hpp"
#include "energy/vienna/modified_bases/ModHairpin.hpp"
#include "energy/vienna/modified_bases/ModInternal.hpp"
#include "energy/vienna/modified_bases/ModStack.hpp"
#include "utils/common.hpp"

namespace knotergy {
bool EnergyFunctions::uses_rnastructure() const {
    return em_ == PKFreeEnergyModel::efn2 || em_ == PKFreeEnergyModel::enf2Simple;
}

int EnergyFunctions::stack(const std::size_t i, const std::size_t j, const std::size_t ci,
                           const std::size_t cj, const std::string& sequence,
                           const std::vector<std::string_view>& mod_sequence) const {
    if (uses_rnastructure()) {
        return RNAstructureFunctions::stack_energy(i, j, ci, cj, sequence, mod_sequence, rsp_);
    }

    if (!mod_sequence.empty()) {
        return ModStack::find_mod_stack_energy(i, j, ci, cj, sequence, mod_sequence, vp_, mp_);
    }

    if (em_ == PKFreeEnergyModel::ViennaRNA2) {
        return ViennaFunctions::stack_energy(i, j, ci, cj, sequence, vp_);
    }

    return NULL_ENERGY;
}

int EnergyFunctions::d5(const std::size_t i, const std::size_t j, const std::string& sequence,
                        const std::vector<std::string_view>& mod_sequence,
                        const bool is_closing) const {
    if (uses_rnastructure()) {
        return RNAstructureFunctions::dangle5_energy(i, j, sequence, mod_sequence, rsp_,
                                                     is_closing);
    }

    if (!mp_.empty()) {
        const int energy = ViennaFunctions::dangle5_energy(i, j, sequence, vp_, is_closing);
        return ModBaseUtils::get_mod_energy(i, j, ModLookup::Dangle5, energy, mod_sequence, mp_,
                                            vp_.md.temperature, is_closing);
    }

    if (em_ == PKFreeEnergyModel::ViennaRNA2) {
        return ViennaFunctions::dangle5_energy(i, j, sequence, vp_, is_closing);
    }

    return NULL_ENERGY;
}

int EnergyFunctions::d3(const std::size_t i, const std::size_t j, const std::string& sequence,
                        const std::vector<std::string_view>& mod_sequence,
                        const bool is_closing) const {
    if (uses_rnastructure()) {
        return RNAstructureFunctions::dangle3_energy(i, j, sequence, mod_sequence, rsp_,
                                                     is_closing);
    }

    if (!mp_.empty()) {
        const int energy = ViennaFunctions::dangle3_energy(i, j, sequence, vp_, is_closing);
        return ModBaseUtils::get_mod_energy(i, j, ModLookup::Dangle3, energy, mod_sequence, mp_,
                                            vp_.md.temperature, is_closing);
    }

    if (em_ == PKFreeEnergyModel::ViennaRNA2) {
        return ViennaFunctions::dangle3_energy(i, j, sequence, vp_, is_closing);
    }

    return NULL_ENERGY;
}

int EnergyFunctions::mismatch(const std::size_t i, const std::size_t j, const std::string& sequence,
                              const std::vector<std::string_view>& mod_sequence,
                              const bool is_external, const bool is_closing) const {
    if (uses_rnastructure()) {
        return RNAstructureFunctions::mismatch_energy(i, j, sequence, mod_sequence, rsp_,
                                                      is_external, is_closing);
    }

    if (!mp_.empty()) {
        const int energy =
            ViennaFunctions::mismatch_energy(i, j, sequence, vp_, is_external, is_closing);
        return ModBaseUtils::get_mod_energy(i, j, ModLookup::Mismatch, energy, mod_sequence, mp_,
                                            vp_.md.temperature, is_closing);
    }

    if (em_ == PKFreeEnergyModel::ViennaRNA2) {
        return ViennaFunctions::mismatch_energy(i, j, sequence, vp_, is_external, is_closing);
    }

    return NULL_ENERGY;
}

int EnergyFunctions::terminal(const std::size_t i, const std::size_t j, const std::string& sequence,
                              const std::vector<std::string_view>& mod_sequence,
                              const bool is_closing) const {
    if (uses_rnastructure()) {
        // The end of the helix as the loop sees it: from inside the pair when it closes the loop.
        return is_closing ? RNAstructureFunctions::helix_end(j, i, sequence, mod_sequence, rsp_)
                          : RNAstructureFunctions::helix_end(i, j, sequence, mod_sequence, rsp_);
    }

    if (!mp_.empty()) {
        const int energy = ViennaFunctions::terminal_energy(i, j, sequence, vp_);
        return ModBaseUtils::get_mod_energy(i, j, ModLookup::TerminalAU, energy, mod_sequence, mp_,
                                            vp_.md.temperature, is_closing);
    }

    if (em_ == PKFreeEnergyModel::ViennaRNA2) {
        return ViennaFunctions::terminal_energy(i, j, sequence, vp_);
    }

    return NULL_ENERGY;
}

int EnergyFunctions::hairpin(const std::size_t i, const std::size_t j, const std::string& sequence,
                             const std::vector<std::string_view>& mod_sequence,
                             bool& is_inf) const {
    if (uses_rnastructure()) {
        return RNAstructureFunctions::hairpin_energy(i, j, sequence, mod_sequence, rsp_, is_inf);
    }

    if (!mod_sequence.empty()) {
        return ModHairpin::find_mod_hairpin_energy(i, j, sequence, mod_sequence, vp_, mp_, is_inf);
    }

    if (em_ == PKFreeEnergyModel::ViennaRNA2) {
        return ViennaFunctions::hairpin_energy(i, j, sequence, is_inf, vp_);
    }

    return NULL_ENERGY;
}

int EnergyFunctions::internal(const std::size_t i, const std::size_t j, const std::size_t ci,
                              const std::size_t cj, const std::string& sequence,
                              const std::vector<std::string_view>& mod_sequence) const {
    if (uses_rnastructure()) {
        return RNAstructureFunctions::internal_loop_energy(i, j, ci, cj, sequence, mod_sequence,
                                                           rsp_);
    }

    if (!mod_sequence.empty()) {
        return ModInternal::find_mod_internal_energy(i, j, ci, cj, mod_sequence, sequence, vp_,
                                                     mp_);
    }

    if (em_ == PKFreeEnergyModel::ViennaRNA2) {
        return ViennaFunctions::internal_loop_energy(i, j, ci, cj, sequence, vp_);
    }

    return NULL_ENERGY;
}

int EnergyFunctions::coaxial_stack(const std::size_t i, const std::size_t j,
                                   const std::size_t next_i, const std::size_t next_j,
                                   const std::string& sequence,
                                   const std::vector<std::string_view>& mod_sequence) const {
    if (uses_rnastructure()) {
        return RNAstructureFunctions::coaxial_stack_energy(i, j, next_i, next_j, sequence,
                                                           mod_sequence, rsp_);
    }

    // The two pairs stack like in a helix, but ViennaRNA has no salt correction for this stack
    const int stack_energy = stack(j, i, next_i, next_j, sequence, mod_sequence);
    return stack_energy - vp_.p->SaltStack;
}

int EnergyFunctions::coaxial_mismatch(const std::size_t i, const std::size_t j,
                                      const std::size_t other_i, const std::size_t other_j,
                                      const std::string& sequence,
                                      const std::vector<std::string_view>& mod_sequence,
                                      const bool is_external) const {
    if (uses_rnastructure()) {
        return RNAstructureFunctions::coaxial_mismatch_energy(i, j, other_i, other_j, sequence,
                                                              mod_sequence, rsp_);
    }

    const bool is_closing = i > j;
    const int mismatch_energy =
        is_closing ? mismatch(j, i, sequence, mod_sequence, is_external, is_closing)
                   : mismatch(i, j, sequence, mod_sequence, is_external);
    return mismatch_energy +
           ViennaFunctions::mismatch_on_other_helix_energy(sequence[i - 1], sequence[j + 1], vp_);
}

int EnergyFunctions::multibranch_penalty(const LoopNode& node) const {
    if (uses_rnastructure()) {
        const bool simple_multibranch_rule = em_ == PKFreeEnergyModel::enf2Simple;
        return RNAstructureFunctions::multibranch_penalty(
            node, rsp_,
            simple_multibranch_rule ? rnastructure::MultibranchRule::Simple
                                    : rnastructure::MultibranchRule::Efn2);
    }
    return ViennaFunctions::multibranch_penalty(node, vp_);
}

DangleModel EnergyFunctions::dangle_model() const {
    return uses_rnastructure() ? DangleModel::D4 : static_cast<DangleModel>(vp_.md.dangles);
}

int EnergyFunctions::multibranch(const LoopNode& node, const ProcessedRNAEntry& pRNA) const {
    return multibranch(node, pRNA, dangle_model());
}

int EnergyFunctions::multibranch(const LoopNode& node, const ProcessedRNAEntry& pRNA,
                                 const DangleModel dangles) const {
    const std::string& sequence = pRNA.get_sequence();
    if (node.loop_type != LoopType::Multibranch || node.children.empty() ||
        node.end <= node.begin || node.end >= sequence.size()) {
        THROW_ERROR("Not a multibranch loop: begin = " + std::to_string(node.begin) +
                    ", end = " + std::to_string(node.end));
    }

    const int stacking = DangleEnergy::multibranch(node, pRNA, dangles, *this);
    const int energy = add_or_inf(multibranch_penalty(node), stacking);
    // RNAeval has no terminal penalties in multibranch loops with -d 3
    if (dangles == DangleModel::D3) return energy;

    const bool is_closing = true;
    const int closing_terminal =
        terminal(node.begin, node.end, sequence, pRNA.get_modified_sequence(), is_closing);
    return add_or_inf(energy, add_or_inf(closing_terminal, branch_terminals(node.children, pRNA)));
}

int EnergyFunctions::external(const std::vector<LoopNode*>& children,
                              const ProcessedRNAEntry& pRNA) const {
    return external(children, pRNA, dangle_model());
}

int EnergyFunctions::external(const std::vector<LoopNode*>& children, const ProcessedRNAEntry& pRNA,
                              const DangleModel dangles) const {
    const int stacking = DangleEnergy::external(children, pRNA, dangles, *this);
    return add_or_inf(branch_terminals(children, pRNA), stacking);
}

int EnergyFunctions::branch_terminals(const std::vector<LoopNode*>& children,
                                      const ProcessedRNAEntry& pRNA) const {
    int energy = 0;
    for (const LoopNode* child : children) {
        if (child->loop_type == LoopType::Pseudoknot) continue;
        energy = add_or_inf(energy, terminal(child->begin, child->end, pRNA.get_sequence(),
                                             pRNA.get_modified_sequence()));
    }
    return energy;
}
}  // namespace knotergy
