#pragma once

#include "energy/EnergyFunctions.hpp"
#include "loop_tree/LoopNode.hpp"
#include "preprocessing/ProcessedRNAEntry.hpp"

namespace knotergy {

/**
 * @brief Dangle model 3 in multibranch loops, exactly as ViennaRNA's RNAeval calculates it.
 *
 * Only for matching RNAeval -d 3. The coaxial stacking of the other dangle models is in
 * DangleEnergy.
 */
class RNAevalDangle3 {
   public:
    /**
     * @brief Calculate multibranch loop dangle/coaxial contribution for dangle model 3.
     *
     * This uses a direct ViennaRNA-style fixed-structure d3 multiloop walk.
     * It is intentionally not implemented as dangle-1 plus a coaxial stacking bonus,
     * because ViennaRNA d3 uses separate state bookkeeping for odd dangles and
     * possible flush coaxial stacking.
     *
     * @param node The loop node representing the multibranch loop.
     * @param pRNA Processed RNA entry.
     * @param functions The energy functions.
     * @return Optimal dangle/coaxial contribution in centicalories.
     */
    [[nodiscard]] static int multibranch(const LoopNode& node, const ProcessedRNAEntry& pRNA,
                                         const EnergyFunctions& functions);
};

}  // namespace knotergy
