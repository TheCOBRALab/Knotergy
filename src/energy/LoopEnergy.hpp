#pragma once

#include "energy/EnergyFunctions.hpp"
#include "loop_tree/LoopNode.hpp"
#include "preprocessing/ProcessedRNAEntry.hpp"

#include <vector>

namespace knotergy {

/// What stacks on the ends of the helices of a loop (-d)
enum class DangleModel {
    D0 = 0,  // Nothing
    D1 = 1,  // Unpaired nucleotides, each one used once
    D2 = 2,  // The nucleotides on both sides of every helix, always
    D3 = 3,  // RNAeval's -d 3: D1, and flush coaxial stacking in multibranch loops
    D4 = 4,  // Full coaxial stacking: flush and mismatch-mediated, as in RNAstructure
};

/**
 * @brief Energies of the loops whose helices can stack: external and multibranch loops.
 *
 * There is one algorithm for all parameters. Every energy comes from `functions`, which knows
 * whether they are ViennaRNA's, with or without modified bases, or RNAstructure's.
 *
 * Both return centicalories, and INF if the parameters do not allow one of the helices. A
 * pseudoknot in the loop has no helix end, and nothing stacks on it.
 */
class LoopEnergy {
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
