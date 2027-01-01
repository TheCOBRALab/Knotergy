#pragma once

#include "energy/EnergyFunctions.hpp"
#include "energy/dangles/DangleModel.hpp"
#include "loop_tree/LoopNode.hpp"
#include "preprocessing/ProcessedRNAEntry.hpp"

#include <vector>

namespace knotergy {

/**
 * @brief Energy of what stacks on the helix ends of a loop: dangles, terminal mismatches and
 * coaxial stacks.
 *
 * Only the stacking. EnergyFunctions::external() and multibranch() return the energy of the whole
 * loop, with its penalties.
 *
 * There is one algorithm for all parameters. Every energy comes from `functions`, which knows
 * whether they are ViennaRNA's, with or without modified bases, or RNAstructure's. The exception is
 * RNAeval's -d 3 in multibranch loops, see RNAevalDangle3.
 *
 * Both return centicalories, and INF if the parameters do not allow something that always stacks
 * (D2). A pseudoknot in the loop has no helix end, and nothing stacks on it.
 */
class DangleEnergy {
   public:
    /**
     * @param children The children of the external loop, from 5' to 3'.
     * @param pRNA Processed RNA entry.
     * @param dangles The dangle model.
     * @param functions The energy functions.
     */
    [[nodiscard]] static int external(const std::vector<LoopNode*>& children,
                                      const ProcessedRNAEntry& pRNA, DangleModel dangles,
                                      const EnergyFunctions& functions);

    /**
     * @param node The multibranch loop.
     * @param pRNA Processed RNA entry.
     * @param dangles The dangle model.
     * @param functions The energy functions.
     */
    [[nodiscard]] static int multibranch(const LoopNode& node, const ProcessedRNAEntry& pRNA,
                                         DangleModel dangles, const EnergyFunctions& functions);
};

}  // namespace knotergy
