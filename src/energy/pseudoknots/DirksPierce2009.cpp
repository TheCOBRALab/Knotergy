#include "DirksPierce2009.hpp"

#include "energy/EnergyFunctions.hpp"
#include "loop_tree/LoopFactory.hpp"
#include "utils/common.hpp"

#include <cmath>

namespace knotergy {

double DirksPierce2009::pseudoknot_energy(LoopNode& node, const ProcessedRNAEntry& processed_rna,
                                          const AllParams& params, bool& is_inf) {
    // Where most of the energy calculations are done
    // Populate the breakdown with all the energies and information for reporting
    return get_pk_energy(node, processed_rna, params, is_inf);
}

double DirksPierce2009::get_pk_energy(LoopNode& node, const ProcessedRNAEntry& processed_rna,
                                      const AllParams& params, bool& is_inf) {
    const pk_param& pkp = params.pkp_;

    // Calculate the number of unpaired bases outside of bands

    // Store breakdown information (excluding energies)
    node.unpaired_outside_bands_count = get_unpaired_outside_of_bands(node, processed_rna);
    int number_of_bands = static_cast<int>(node.bands.size());

    // Calculate the total energy of the pseudoknot
    double init_penalty = get_init_penalty(node, pkp);
    int band_penalty = pkp.band_penalty * number_of_bands;
    int unpaired_penalty = pkp.unpaired_in_pk * node.unpaired_outside_bands_count;
    int cr_penalty = pkp.cr_in_pk * node.number_of_outsideband_children;

    node.pk_level_energy = init_penalty + band_penalty + unpaired_penalty + cr_penalty;

    // Compute loop-specific energies for each band in the pseudoknot
    double loop_energies = compute_loop_energies(node, processed_rna, params, is_inf);

    return round_energy(node.pk_level_energy + loop_energies, pkp.round);
}

int DirksPierce2009::get_unpaired_outside_of_bands(const LoopNode& node,
                                                   const ProcessedRNAEntry& processed_rna) {
    int unpaired = node.exclusive_unpaired_bases_count;

    // remove unpaired bases within bands since they're already included in ViennaRNA's energy
    // calculations for internal loops
    for (const Band& band : node.bands) {
        unpaired -= processed_rna.get_unpaired_count(band.left_border(), band.left_inner());
        unpaired -= processed_rna.get_unpaired_count(band.right_inner(), band.right_border());
    }

    // Previous loop removed ALL unpaired bases within bands, this includes base pairs of children
    // that are within the band. Since the base pairs of all children were already removed in
    // exclusive_unpaired_bases_count, we need to add them back due to double counting. We can
    // identify these base pairs as the children that are within bands (pseudo_type == WithinBand)
    for (const LoopNode* child : node.children) {
        if (child->pseudo_type == PseudoNestedType::WithinBand) {
            unpaired += child->total_unpaired_bases_count;
        }
    }

    return unpaired;
}

double DirksPierce2009::get_init_penalty(const LoopNode& node, const knotergy::pk_param& pkp) {
    // initialization penalties
    switch (node.parent->loop_type) {
        case (LoopType::External):    return pkp.pk_in_ext;
        case (LoopType::Multibranch): return pkp.pk_in_mloop;
        case (LoopType::Pseudoknot):
            return node.pseudo_type == PseudoNestedType::WithinBand ? pkp.pk_in_mloop
                                                                    : pkp.pk_in_pk;
        default:
            THROW_ERROR("Invalid parent loop type for pseudoknot initialization penalty: " +
                        std::to_string(static_cast<int>(node.parent->loop_type)));
    }
}

double DirksPierce2009::compute_loop_energies(LoopNode& node,
                                              const ProcessedRNAEntry& processed_rna,
                                              const AllParams& params, bool& is_inf) {
    double energy = 0;

    for (Band& band : node.bands) {
        std::vector<PKBasePair>& bps = band.base_pairs();

        // loops through each base pair in band (except last one)
        for (std::size_t idx = 0; idx + 1 < bps.size(); ++idx) {
            PKBasePair& bp = bps[idx];
            PKBasePair& next_bp = bps[idx + 1];
            switch (bp.loop_type) {
                case LoopType::Stack:
                    bp.energy = pk_stack_energy(bp, next_bp, processed_rna, params);
                    break;
                case LoopType::Internal:
                    bp.energy = pk_internal_energy(bp, next_bp, processed_rna, params);
                    break;
                case LoopType::Multibranch:
                    bp.energy = pk_multiloop_energy(bp, next_bp, processed_rna, params.pkp_);
                    break;
                default:
                    THROW_ERROR("Invalid loop type for base pair (" + std::to_string(bp.i) + ", " +
                                std::to_string(bp.j) + ") in pseudoknot (" +
                                std::to_string(node.begin) + ", " + std::to_string(node.end) +
                                "). Loop type must be Stack, Internal, or Multibranch.");
            }
            bp.is_inf = bp.energy >= INF;
            is_inf |= bp.is_inf;
            energy += bp.energy;
        }

        // Handle the innermost base pair of the band (last base pair)
        PKBasePair& innermost_bp = bps.back();
        innermost_bp.energy = pk_innermost_energy(innermost_bp);
        is_inf = is_inf | innermost_bp.is_inf;
        energy += innermost_bp.energy;

        // Sanity check: the innermost base pair must have loop type InnermostBP
        if (innermost_bp.loop_type != LoopType::InnermostBP) {
            THROW_ERROR("Invalid loop type for innermost base pair (" +
                        std::to_string(innermost_bp.i) + ", " + std::to_string(innermost_bp.j) +
                        ") in pseudoknot (" + std::to_string(node.begin) + ", " +
                        std::to_string(node.end) + "). Loop type must be InnermostBP.");
        }
    }

    return energy;
}

// Checks if innermost base pair is infinite energy or not
double DirksPierce2009::pk_innermost_energy(PKBasePair& bp) {
    // check if the band is valid (has at least 3 base pairs to avoid infinite energy)
    std::size_t size = bp.j - bp.i - 1;

    if (size < 3) {
        PRINT_WARNING("Band with borders (" + std::to_string(bp.i + 1) + ", " +
                      std::to_string(bp.j + 1) +
                      ") are too close (usually < 3 base pairs), resulting in infinite energy.");
        bp.is_inf = true;
        return INF;
    }
    return 0;
}

double DirksPierce2009::pk_stack_energy(const PKBasePair& bp, const PKBasePair& next_bp,
                                        const ProcessedRNAEntry& processed_rna,
                                        const AllParams& params) {
    int stack_energy = EnergyFunctions(params).stack(bp.i, bp.j, next_bp.i, next_bp.j,
                                                     processed_rna.get_sequence(),
                                                     processed_rna.get_modified_sequence());
    if (stack_energy >= INF) return INF;

    double stack_pk_energy = stack_energy * params.pkp_.pk_stack_x;
    return round_energy(stack_pk_energy, params.pkp_.round);
}

double DirksPierce2009::pk_internal_energy(const PKBasePair& bp, const PKBasePair& next_bp,
                                           const ProcessedRNAEntry& processed_rna,
                                           const AllParams& params) {
    int internal_energy = EnergyFunctions(params).internal(bp.i, bp.j, next_bp.i, next_bp.j,
                                                           processed_rna.get_sequence(),
                                                           processed_rna.get_modified_sequence());
    if (internal_energy >= INF) return INF;

    double internal_pk_energy = internal_energy * params.pkp_.pk_internal_x;
    return round_energy(internal_pk_energy, params.pkp_.round);
}

double DirksPierce2009::pk_multiloop_energy(const PKBasePair& bp, const PKBasePair& next_bp,
                                            const ProcessedRNAEntry& processed_rna,
                                            const knotergy::pk_param& pkp) {
    double multiloop_penalty = pkp.pk_mloop_init;

    // Since a multiloop is nested between two base pairs, we add 2 * bp_penalty
    // plus the number of children * bp_penalty for each child nested within the multiloop

    // Personal note: I find it weird that the number of children is what used
    // for base pair penalty. If a child is a pseudoknot, it can have multiple base pairs.
    // Like an H-type pseudoknot has 2 bands. Why does it only get 1 base pair penalty?
    // But this is how the original HotKnotsV2 implementation did it. HFold and other programs
    // also use the same convention, so we have to do it too for consistency.
    // But if you're reading this, maybe this could be a paper? idk.
    multiloop_penalty +=
        pkp.pk_mloop_bp * 2 + static_cast<int>(bp.children.size()) * pkp.pk_mloop_bp;

    // Get unpaired bases between the two base pairs of the multiloop
    // then subtract any unpaired bases that are part of children
    int unpaired = processed_rna.get_unpaired_count(bp.i, next_bp.i);
    unpaired += processed_rna.get_unpaired_count(next_bp.j, bp.j);
    for (ClosedRegion nested_cr : bp.children) {
        unpaired -= processed_rna.get_unpaired_count(nested_cr.begin, nested_cr.end);
    }

    // get unpaired penalty
    multiloop_penalty += unpaired * pkp.pk_mloop_unpaired;

    return multiloop_penalty;
}

double DirksPierce2009::round_energy(double energy, RoundMethod round) {
    switch (round) {
        case RoundMethod::None:           return energy;              // no rounding
        case RoundMethod::Bankers:        return std::rint(energy);   // banker's rounding
        case RoundMethod::RoundToNearest: return std::round(energy);  // round to nearest integer
        case RoundMethod::RoundDown:      return std::floor(energy);  // round down
        case RoundMethod::RoundUp:        return std::ceil(energy);   // round up
        case RoundMethod::Truncate:       return std::trunc(energy);        // truncate
        default:
            THROW_ERROR("Invalid round value: " + std::to_string(static_cast<int>(round)) +
                        ". Valid values are 0 (None), 1 (Bankers), 2 (RoundToNearest), 3 "
                        "(RoundDown), 4 (RoundUp), 5 (Truncate).");
    }
}
}  // namespace knotergy